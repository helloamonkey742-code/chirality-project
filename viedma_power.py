"""Bench power for the home Viedma experiment: which run plan can tell the sqrt(N) rule from its rivals?

WHY.  journals/viedma_plan.md sets the same Delta = eps*sqrt(N) at very different starting crystal counts N and asks
whether the chance that the initial majority wins depends on Delta alone.  The mechanism simulation (viedma_sim.py,
viedma_big.py) gives P = Phi(a*Delta), a = 0.565, for N = 250 to 1,024,000.  The one real-flask ladder (Choi et al. 2024,
blind_lab.py C1) behaves as if chance matters 3-12x more: a about 0.17-0.33 per starting crystal.  Before anyone
supervises 80-170 runs of an oxidizer at home, this checks which run plans give a clear answer whatever a turns out to be.

WHAT IT DOES.  No crystals are simulated.  Each simulated experiment draws every bench run of a design: its true excess
(mixing error), its true crystal count (counting error, one per sieve fraction), win or lose under a stated truth, whether
it finished, and the 100-crystal polarizer count that decides whether it is scored.  Each experiment is then analysed as
the bench data will be, and the answers are tallied over R experiments per scenario.

  truth:     P(initial majority wins) = Phi(a * eps * sqrt(N0) * (N/N0)^beta + hand * delta)
             beta = 0.5 is the sqrt(N) rule; beta = 0 is a fixed number of deciders (win rate set by eps alone);
             drift is P = (1 + eps)/2.  Every non-drift truth gives the same win rate at the pivot N0.
  analysis:  fit (a, beta) on a grid; 95% profile-likelihood interval on beta; a at beta = 0.5; drift likelihood ratio;
             Delta = 0 runs give the L/D check.

PREDICTIONS: viedma_power_predictions.txt, hashed with this file into viedma_power_predictions.sha256 before any run.

LIMITS.  The truths are curves, not chemistry.  Runs are independent: no batch-to-batch drift in a, no temperature
seasons, no agglomeration, N is the starting count.  A hidden steering bias (for example a size mismatch between hands) is
a constant delta.  The misread rate is the same for every sieve fraction, though 0.12 mm crystals may be harder to read.

Run: /opt/anaconda3/bin/python viedma_power.py > viedma_power.log   (about a minute)
"""
import time

import numpy as np
from scipy.special import log_ndtr, ndtr
from scipy.stats import binom

T0 = time.time()
SEED = 20261025
R = 2000              # simulated experiments per scenario
N0 = 25000.0          # pivot: 1 g of 0.25 mm crystals
U = 0.05              # ASSUMPTION: share of runs not single-handed by the time cap
EPS_SD = 0.05         # ASSUMPTION: relative error of a mixed excess (stock dilution)
NERR_SD = 0.20        # ASSUMPTION: log error of crystals per mg, one draw per sieve fraction per experiment
COUNT, CUT = 100, 91  # crystals counted per run; scored only if one hand has >= 91 of 100 (above 90%)
MASS = [6000.0, 25000.0, 100000.0]   # 0.25, 1, 4 g of 0.25 mm crystals (one sieve fraction)
SIZE = [3200.0, 230000.0]            # 1 g of 0.5 mm and of 0.12 mm crystals (two more fractions)


def design(mass_d, size_d, reps):
    """Cells (N, Delta, runs, fraction); fraction 0 = 0.25 mm, 1 = 0.5 mm, 2 = 0.12 mm."""
    return ([(N, d, reps, 0) for N in MASS for d in mass_d]
            + [(N, d, reps, i + 1) for i, N in enumerate(SIZE) for d in size_d])


DESIGNS = {"PLAN_MIN": design([0, 1, 2], [1, 2], 6),
           "PLAN_FULL": design([0, 0.5, 1, 2], [0.5, 1, 2], 8),
           "WIDE_MIN": design([0, 2, 4], [2, 4], 6),
           "WIDE_FULL": design([0, 1.5, 3, 6], [1.5, 3, 6], 8)}
TRUTHS = {"T1_sqrtN_sim": (0.565, 0.5), "T2_sqrtN_choi": (0.25, 0.5), "T3_sqrtN_worst": (0.17, 0.5),
          "T4_sqrtN_paper": (1.0, 0.5), "T5_frac_sim": (0.565, 0.0), "T6_frac_choi": (0.25, 0.0),
          "T7_half": (0.565, 0.25), "T8_drift": None}
MIS = [0.02, 0.05, 0.08]

A = np.geomspace(0.02, 4.0, 160)
B = np.round(np.arange(-0.76, 1.7601, 0.02), 2)   # holds 0 and 0.5 exactly
IB0, IB5 = int(np.argmin(abs(B))), int(np.argmin(abs(B - 0.5)))
HALF = 1.920729          # chi2(1) 95% point / 2
DRIFT_LR = 4.6           # ln(100)


def simulate(cells, truth, m, delta, rng):
    """Per cell: (scored runs, wins) over R experiments.  In Delta = 0 cells, wins = runs won by L."""
    F = np.exp(NERR_SD * rng.standard_normal((R, 3)))
    p_read = binom.cdf(COUNT - CUT, COUNT, m)          # at most 9 of 100 crystals misread
    out = []
    for N, d, n, f in cells:
        hand = np.where(np.arange(n) % 2 == 0, 1.0, -1.0)   # +1: the excess is L, the hand a hidden bias favours
        eps = d / np.sqrt(N) * (1 + EPS_SD * rng.standard_normal((R, n)))
        if d == 0:
            p = np.full((R, n), ndtr(delta))
        elif truth is None:
            p = (1 + eps) / 2
        else:
            a, b = truth
            p = ndtr(a * eps * np.sqrt(N0) * (N * F[:, [f]] / N0) ** b + hand * delta)
        win = rng.random((R, n)) < p
        ok = (rng.random((R, n)) >= U) & (rng.random((R, n)) < p_read)
        out.append((ok.sum(1), (win & ok).sum(1)))
    return out


def tables(cells):
    fc = [(N, d) for N, d, n, f in cells if d > 0]
    eps = np.array([d / np.sqrt(N) for N, d in fc])
    x = A[:, None, None] * (eps * np.sqrt(N0)) * (np.array([N for N, d in fc]) / N0) ** B[:, None]
    return log_ndtr(x).reshape(-1, len(fc)), log_ndtr(-x).reshape(-1, len(fc)), eps


def first_last(mask, grid):
    i = mask.argmax(0)
    j = len(grid) - 1 - mask[::-1].argmax(0)
    return grid[i], grid[j]


def analyze(cells, sim, tab):
    LP, LQ, eps = tab
    pos = [i for i, c in enumerate(cells) if c[1] > 0]
    n = np.stack([sim[i][0] for i in pos], 1).astype(float)
    k = np.stack([sim[i][1] for i in pos], 1).astype(float)
    o = {key: [] for key in ("bhat", "blo", "bhi", "x0", "in5", "edge", "ahat", "alo", "ahi", "best")}
    for s in range(0, R, 250):
        ks, ns = k[s:s + 250], n[s:s + 250]
        ll = (LP @ ks.T + LQ @ (ns - ks).T).reshape(len(A), len(B), -1)
        prof = ll.max(0)
        best = prof.max(0)
        inb = prof >= best - HALF
        lo, hi = first_last(inb, B)
        sl = ll[:, IB5, :]
        ina = sl >= sl.max(0) - HALF
        alo, ahi = first_last(ina, A)
        for key, v in (("bhat", B[prof.argmax(0)]), ("blo", lo), ("bhi", hi), ("x0", ~inb[IB0]), ("in5", inb[IB5]),
                       ("edge", inb[0] | inb[-1]), ("ahat", A[sl.argmax(0)]), ("alo", alo), ("ahi", ahi),
                       ("best", best)):
            o[key].append(v)
    o = {key: np.concatenate(v) for key, v in o.items()}
    lld = k @ np.log((1 + eps) / 2) + (n - k) @ np.log((1 - eps) / 2)
    z = [i for i, c in enumerate(cells) if c[1] == 0]
    n0 = sum(sim[i][0] for i in z)
    k0 = sum(sim[i][1] for i in z)
    p0 = np.minimum(1, 2 * np.minimum(binom.cdf(k0, n0, 0.5), binom.sf(k0 - 1, n0, 0.5)))
    runs = sum(c[2] for c in cells)
    scored = sum(s_[0] for s_ in sim)
    return {"und": 1 - scored.mean() / runs,
            "sqrtN": np.mean(o["x0"] & o["in5"]), "frac": np.mean(~o["x0"] & ~o["in5"]),
            "drift": np.mean(o["best"] - lld >= DRIFT_LR),
            "bhat": np.median(o["bhat"]), "bwid": np.median(o["bhi"] - o["blo"]), "edge": np.mean(o["edge"]),
            "ahat": np.median(o["ahat"]), "excl1": np.mean((o["alo"] > 1) | (o["ahi"] < 1)), "d0": np.mean(p0 < 0.05)}


def row(tn, m, dl, r):
    return (f"{tn:<15} {m:4.2f} {dl:4.1f}  {100 * r['und']:5.1f}  {r['sqrtN']:6.3f}  {r['frac']:6.3f}  {r['drift']:6.3f}"
            f"  {r['bhat']:6.2f}  {r['bwid']:5.2f}  {r['edge']:5.3f}  {r['ahat']:5.2f}  {r['excl1']:6.3f}  {r['d0']:5.3f}")


def main():
    print(f"viedma_power.py  seed {SEED}  R = {R} experiments per scenario  pivot N0 = {N0:.0f}")
    print(f"noise: unfinished {U}, excess error {EPS_SD} (relative), crystals-per-mg error {NERR_SD} (log, per fraction),"
          f" scored if >= {CUT} of {COUNT} counted crystals agree")
    res, works = {}, {}
    for di, (dn, cells) in enumerate(DESIGNS.items()):
        tab = tables(cells)
        runs = sum(c[2] for c in cells)
        print(f"\n=== {dn}: {runs} runs, {runs / 4:.0f} run-days on 4 stirrers (1 run per stirrer-day) ===")
        print("cells (N, Delta, runs, excess %): " + "; ".join(f"{N:.0f} {d:g} x{n} {100 * d / np.sqrt(N):.2f}%"
                                                             for N, d, n, f in cells))
        print("truth           m    delta unsc%  sqrtN   frac    driftX  med_b   b_wid  edge   med_a  a_ex1   D0al")
        for ti, (tn, tr) in enumerate(TRUTHS.items()):
            for mi, m in enumerate(MIS):
                rng = np.random.default_rng(np.random.SeedSequence([SEED, di, ti, mi, 0]))
                res[dn, tn, m, 0.0] = r = analyze(cells, simulate(cells, tr, m, 0.0, rng), tab)
                print(row(tn, m, 0.0, r))
        for ti, tn in ((0, "T1_sqrtN_sim"), (1, "T2_sqrtN_choi")):
            rng = np.random.default_rng(np.random.SeedSequence([SEED, di, ti, 1, 1]))
            res[dn, tn, 0.05, 0.3] = r = analyze(cells, simulate(cells, TRUTHS[tn], 0.05, 0.3, rng), tab)
            print(row(tn, 0.05, 0.3, r))
        g = lambda t: res[dn, t, 0.05, 0.0]
        w = {"W1": g("T1_sqrtN_sim")["sqrtN"] >= 0.80 and g("T2_sqrtN_choi")["sqrtN"] >= 0.80,
             "W2": g("T5_frac_sim")["frac"] >= 0.80 and g("T5_frac_sim")["sqrtN"] <= 0.05,
             "W3": g("T1_sqrtN_sim")["drift"] >= 0.90 and g("T2_sqrtN_choi")["drift"] >= 0.90,
             "W4": g("T1_sqrtN_sim")["und"] <= 0.15}
        works[dn] = all(w.values())
        print(f"verdict {dn}: {'WORKS' if works[dn] else 'DOES NOT WORK'}  "
              + "  ".join(f"{key} {'pass' if v else 'FAIL'}" for key, v in w.items()))
    print("\ncolumns: unsc% = runs not scored; sqrtN = P(beta CI excludes 0 and includes 0.5); frac = P(includes 0,"
          " excludes 0.5); driftX = P(drift rejected at 100:1); med_b, b_wid = median beta and CI width; edge = P(CI hits"
          " the grid edge); med_a = median a at beta 0.5; a_ex1 = P(a CI excludes 1); D0al = P(Delta = 0 L/D test p < .05)")

    g = lambda d, t, m=0.05, dl=0.0: res[d, t, m, dl]
    T1, T2, T4, T5 = "T1_sqrtN_sim", "T2_sqrtN_choi", "T4_sqrtN_paper", "T5_frac_sim"
    und = [g("PLAN_MIN", T1, m)["und"] for m in MIS]
    checks = [
        ("P1", 0.45 <= g("PLAN_FULL", T1, 0.02)["bhat"] <= 0.55 and 0.52 <= g("PLAN_FULL", T1, 0.02)["ahat"] <= 0.61,
         f"PLAN_FULL T1 m.02 median beta {g('PLAN_FULL', T1, 0.02)['bhat']:.2f}, a {g('PLAN_FULL', T1, 0.02)['ahat']:.3f}"),
        ("P2", 0.75 <= g("PLAN_MIN", T1)["sqrtN"] <= 0.95, f"PLAN_MIN T1 sqrtN {g('PLAN_MIN', T1)['sqrtN']:.3f}"),
        ("P3", g("PLAN_MIN", T2)["sqrtN"] < 0.60, f"PLAN_MIN T2 sqrtN {g('PLAN_MIN', T2)['sqrtN']:.3f}"),
        ("P4", g("WIDE_MIN", T2)["sqrtN"] >= 0.70, f"WIDE_MIN T2 sqrtN {g('WIDE_MIN', T2)['sqrtN']:.3f}"),
        ("P5", all(g(d, T5)["sqrtN"] <= 0.06 for d in DESIGNS) and g("PLAN_MIN", T5)["frac"] >= 0.70,
         "T5 sqrtN " + ", ".join(f"{d} {g(d, T5)['sqrtN']:.3f}" for d in DESIGNS)
         + f"; PLAN_MIN frac {g('PLAN_MIN', T5)['frac']:.3f}"),
        ("P6", all(g(d, T1)["drift"] >= 0.90 for d in DESIGNS) and g("PLAN_MIN", T2)["drift"] < 0.50
         and g("WIDE_MIN", T2)["drift"] >= 0.80,
         "T1 driftX " + ", ".join(f"{d} {g(d, T1)['drift']:.3f}" for d in DESIGNS)
         + f"; T2 PLAN_MIN {g('PLAN_MIN', T2)['drift']:.3f}, WIDE_MIN {g('WIDE_MIN', T2)['drift']:.3f}"),
        ("P7", 0.045 <= und[0] <= 0.085 and 0.045 <= und[1] <= 0.085 and 0.28 <= und[2] <= 0.38,
         "PLAN_MIN T1 unscored " + ", ".join(f"m {m}: {u:.3f}" for m, u in zip(MIS, und))),
        ("P8", g("PLAN_FULL", T1)["excl1"] >= 0.90 and g("PLAN_FULL", T4)["excl1"] <= 0.10,
         f"PLAN_FULL a-CI excludes 1: T1 {g('PLAN_FULL', T1)['excl1']:.3f}, T4 {g('PLAN_FULL', T4)['excl1']:.3f}"),
        ("P9", 0.01 <= g("PLAN_MIN", T1)["d0"] <= 0.09 and g("PLAN_MIN", T1, 0.05, 0.3)["d0"] < 0.40,
         f"PLAN_MIN Delta=0 alarm: delta 0 {g('PLAN_MIN', T1)['d0']:.3f}, delta 0.3 {g('PLAN_MIN', T1, 0.05, 0.3)['d0']:.3f}"),
        ("P10", not works["PLAN_MIN"] and not works["PLAN_FULL"] and works["WIDE_FULL"],
         "WORKS: " + ", ".join(f"{d} {v}" for d, v in works.items())),
        ("P11", not works["WIDE_MIN"], f"WIDE_MIN WORKS {works['WIDE_MIN']}"),
        ("P12", time.time() - T0 < 600, f"wall {time.time() - T0:.0f} s"),
    ]
    print("\nPREDICTIONS (viedma_power_predictions.txt)")
    for name, ok, text in checks:
        print(f"  {name} {'HELD' if ok else 'FAILED'}: {text}")
    print(f"{sum(ok for _, ok, _ in checks)} of {len(checks)} held")


if __name__ == "__main__":
    main()
