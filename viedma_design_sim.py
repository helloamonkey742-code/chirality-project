"""viedma_design_sim.py: the planned bench design (osf.io/3xpq2) run inside the viedma_sim.py model.

POST-HOC (2026-12-29), written after referee checks found that changing N by crystal size at fixed mass
need not follow the sqrt(N) law. Predictions: viedma_design_predictions.txt (written before this ran).

Same mechanism as viedma_sim.run, with two added knobs: a starting radius scale for each form (rho_maj,
rho_min) and R_MIN. Excess is set by count (arms A-C) or zero by mass (arm D).
Run:  python viedma_design_sim.py  ->  viedma_design.log, viedma_design_rows.jsonl
"""
import sys, json, time
import numpy as np
from multiprocessing import Pool
from scipy.stats import norm, beta as beta_dist
from scipy.optimize import minimize

sys.dont_write_bytecode = True
MASTER = 20261229
SIGMA_LN, DT, TMAX, DONE, LAM, S = 0.25, 0.01, 60.0, 0.99, 4.0, 2.0
REPS = 200
M_REF = 1000  # total mass = that of 1000 crystals of rho = 1


def run(arm, N_maj, N_min, rho_maj, rho_min, rmin, rep):
    seed = np.random.SeedSequence([MASTER, sum(map(ord, arm)), N_maj, N_min, int(rho_maj * 100), int(rho_min * 100), int(rmin * 100), rep])
    rng = np.random.default_rng(seed)
    maj = int(rng.integers(2))
    h = np.concatenate([np.full(N_maj, maj, np.int8), np.full(N_min, 1 - maj, np.int8)])
    rho = np.concatenate([np.full(N_maj, rho_maj), np.full(N_min, rho_min)])
    r = rho * rng.lognormal(-SIGMA_LN**2 / 2, SIGMA_LN, h.size)
    M0 = np.sum(r**3)
    mass_frac0 = np.sum(r[h == maj] ** 3) / M0
    t, step = 0.0, 0
    while True:
        u = r.sum() / (r * r).sum()
        r = np.maximum(r + DT * (u - 1.0 / r), 0.0)
        keep = r > 1e-3
        if not keep.all():
            r, h = r[keep], h[keep]
        r *= (M0 / np.sum(r**3)) ** (1 / 3)
        t += DT
        step += 1
        r2 = r * r
        p = np.where(r > rmin, 1 - np.exp(-LAM * r2 * DT), 0.0)
        ev = np.flatnonzero(rng.random(r.size) < p)
        if ev.size:
            mp = r[ev] ** 3
            chip = rng.uniform(0.05, 0.5, ev.size) * mp
            r[ev] = (mp - chip) ** (1 / 3)
            hc = h[ev]
            att = np.zeros(ev.size, dtype=bool)
            A = r2.sum()
            for hand in (0, 1):
                xa = r2[h == hand].sum() / A
                att |= (hc == hand) & (rng.random(ev.size) < S * xa / (1 + S * xa))
            m3 = r**3
            for hand in (0, 1):
                sel = att & (hc == hand)
                if sel.any():
                    idx = np.flatnonzero(h == hand)
                    cum = np.cumsum(r2[idx])
                    tg = idx[np.minimum(np.searchsorted(cum, rng.random(sel.sum()) * cum[-1]), idx.size - 1)]
                    np.add.at(m3, tg, chip[sel])
            r = m3 ** (1 / 3)
            new = ~att
            r = np.concatenate([r, chip[new] ** (1 / 3)])
            h = np.concatenate([h, hc[new]])
        if step % 25 == 0 or t >= TMAX:
            fm = np.sum(r[h == maj] ** 3) / np.sum(r**3)
            if fm > DONE or fm < 1 - DONE or t >= TMAX:
                dec = fm > DONE or fm < 1 - DONE
                return dict(arm=arm, N_maj=N_maj, N_min=N_min, rho_maj=rho_maj, rho_min=rho_min, rmin=rmin, rep=rep,
                            mass_frac0=float(mass_frac0), win=int(fm > 0.5), dec=int(dec), t=round(t, 2), ncr=int(r.size))


def _job(a):
    return run(*a)


def count_cell(arm, N0, rho, delta, rmin):
    n_maj = int(round(N0 * (1 + delta / np.sqrt(N0)) / 2))
    return [(arm, n_maj, N0 - n_maj, rho, rho, rmin, i) for i in range(REPS)]


def cells():
    jobs = []
    for d, arm in ((2.0, "A1"), (1.0, "A2")):
        for rho, N0 in ((2.0, 125), (1.0, 1000), (0.5, 8000)):
            jobs += count_cell(arm, N0, rho, d, 0.6)
    for rho, N0 in ((2.0, 125), (1.0, 1000), (0.5, 8000)):
        jobs += count_cell("B", N0, rho, 2.0, 0.3)
    for N0 in (2000, 8000):
        jobs += count_cell("C", N0, 0.5, 2.0, 0.6)
    # D: equal masses. coarse rho=2: 62 crystals ~ mass of 500 rho=1; fine rho=0.5: 4000 crystals ~ same.
    # "maj" label = coarse form here (win = coarse wins).
    jobs += [("D", 62, 4000, 2.0, 0.5, 0.6, i) for i in range(REPS)]
    return jobs


def cp(k, n, al=0.05):
    lo = beta_dist.ppf(al / 2, k, n - k + 1) if k > 0 else 0.0
    hi = beta_dist.ppf(1 - al / 2, k + 1, n - k) if k < n else 1.0
    return lo, hi


def summarize(rows, out):
    from collections import defaultdict
    g = defaultdict(list)
    for x in rows:
        g[(x["arm"], x["N_maj"] + x["N_min"], x["rho_maj"], x["rmin"], x["N_maj"])].append(x)
    res = {}
    out(f"{'arm':3} {'N0':>6} {'rho':>4} {'Rmin':>4} {'Delta':>6} {'dec':>4} {'wins':>5} {'P':>6} {'P95':>13} {'a':>6} {'a95':>13} {'med_t':>6} {'ncr_end':>7}")
    for k in sorted(g, key=lambda k: (k[0], k[1])):
        arm, N0, rho, rmin, nm = k
        xs = g[k]
        dec = [x for x in xs if x["dec"]]
        n, w = len(dec), sum(x["win"] for x in dec)
        eps = 2 * nm / N0 - 1
        D = eps * np.sqrt(N0)
        lo, hi = cp(w, n)
        P = w / n if n else float("nan")
        f = lambda p: norm.ppf(min(max(p, 1e-9), 1 - 1e-9)) / D if D > 0 else float("nan")
        out(f"{arm:3} {N0:>6} {rho:>4} {rmin:>4} {D:>6.3f} {n:>4} {w:>5} {P:>6.3f} {lo:>6.3f}-{hi:<6.3f} {f(P):>6.3f} {f(lo):>6.3f}-{f(hi):<6.3f} "
            f"{np.median([x['t'] for x in xs]):>6.1f} {int(np.median([x['ncr'] for x in xs])):>7}")
        res[k] = dict(arm=arm, N0=N0, D=D, n=n, w=w, a=f(P), alo=f(lo), ahi=f(hi), P=P)
    return res


def fit_beta(cs):
    def nll(th):
        a1, b = th
        ll = 0.0
        for c in cs:
            p = norm.cdf(a1 * c["D"] * (c["N0"] / 1000) ** (b - 0.5))
            p = min(max(p, 1e-12), 1 - 1e-12)
            ll += c["w"] * np.log(p) + (c["n"] - c["w"]) * np.log(1 - p)
        return -ll
    best = min((minimize(nll, x0, method="Nelder-Mead") for x0 in ([0.6, 0.25], [0.6, 0.5], [0.6, 0.0])), key=lambda r: r.fun)
    a1, b = best.x
    bs = np.linspace(-0.5, 1.0, 301)
    prof = np.array([min(minimize(lambda a: nll([a[0], bb]), [a1], method="Nelder-Mead").fun for _ in [0]) for bb in bs])
    inside = bs[prof - best.fun <= 1.920729]
    return a1, b, inside.min(), inside.max()


def main():
    T0 = time.time()
    lines = []
    out = lambda s: (print(s, flush=True), lines.append(s))
    jobs = cells()
    out(f"viedma_design_sim.py  POST-HOC 2026-12-29  runs={len(jobs)}  master seed {MASTER}  started {time.strftime('%Y-%m-%d %H:%M:%S')}")
    with Pool(8) as pool:
        rows = pool.map(_job, jobs, chunksize=1)
    with open("viedma_design_rows.jsonl", "w") as f:
        for x in rows:
            f.write(json.dumps(x) + "\n")
    res = summarize(rows, out)
    def arm(a): return [v for v in res.values() if v["arm"] == a]
    A1, A2, B, C, D = arm("A1"), arm("A2"), arm("B"), arm("C"), arm("D")[0]
    byN = lambda cs: {c["N0"]: c for c in cs}
    a1, a2 = byN(A1), byN(A2)
    out("")
    p1 = a1[125]["a"] > a1[1000]["a"] > a1[8000]["a"] and a1[125]["alo"] > a1[8000]["ahi"]
    p2 = a2[125]["alo"] > a2[8000]["ahi"]
    ab, bb, blo, bhi = fit_beta(A1 + A2)
    p3 = 0.05 <= bb <= 0.40
    ab_B, bb_B, blo_B, bhi_B = fit_beta(B)
    p4 = bb_B < 0.45
    c = byN(C)
    p5 = not (c[2000]["alo"] > c[8000]["ahi"] or c[8000]["alo"] > c[2000]["ahi"])
    p6 = D["n"] > 0 and D["w"] / D["n"] >= 0.90
    out(f"beta fit A1+A2: a1={ab:.3f} beta={bb:.3f} (95% {blo:.2f}-{bhi:.2f})")
    out(f"beta fit B (R_MIN 0.3): a1={ab_B:.3f} beta={bb_B:.3f} (95% {blo_B:.2f}-{bhi_B:.2f})")
    out(f"D equal mass, coarse vs fine: coarse won {D['w']} of {D['n']} decided")
    for name, ok in (("P1", p1), ("P2", p2), ("P3", p3), ("P4", p4), ("P5", p5), ("P6", p6)):
        out(f"{name} {'HELD' if ok else 'FAILED'}")
    out(f"wall {time.time() - T0:.0f} s")
    with open("viedma_design.log", "w") as f:
        f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
