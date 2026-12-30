"""viedma_power3.py: power of the UPDATED bench design (16 runs in every Delta > 0 cell of both series), with the
pilot rule, the joint verdict of both series, and drift rejection.

POST-HOC (2026-12-29), written after viedma_power2.log and viedma_power2_all16.log and after an outside check of the
paper asked for these rates. No predictions. Uses the noise model of viedma_power2.py / viedma_power.py unchanged.

Design: fixed-size series N = 6,000 / 25,000 / 100,000 (0.25 mm); fixed-mass series N = 3,200 / 25,000 / 230,000 (1 g);
the 1 g 0.25 mm cells are shared; Delta = 1.5, 3, 6; 16 runs per (N, Delta) -> 240 runs with Delta > 0.
Pilot: 8 runs at Delta = 1.5 on 1 g of 0.25 mm crystals; if every scored pilot run is won by the majority, the main
runs use Delta = 0.5, 1, 2 instead.
Verdicts (95% profile-likelihood interval on beta, each series fitted alone):
  fixed size: back 0.5 = excludes 0 and includes 0.5; back 0 = includes 0 and excludes 0.5
  fixed mass: below = interval wholly below 0.5; includes 0.5; above = wholly above 0.5
  drift rejected = likelihood ratio of the best (a, beta) fit over drift >= 100, both series together
Right joint verdict: COUNT -> fixed size backs 0.5 and fixed mass includes 0.5; MODEL -> backs 0.5 and below;
FIXED -> fixed size backs 0; DRIFT -> drift not rejected.
Run: /opt/anaconda3/bin/python viedma_power3.py > viedma_power3.log
"""
import numpy as np
from scipy.special import log_ndtr, ndtr
from scipy.stats import binom
import viedma_power as vp
import viedma_power2 as p2

SEED = 20261231
R, N0 = vp.R, vp.N0
FS, FM = p2.FS, p2.FM
D_HI, D_LO = [1.5, 3.0, 6.0], [0.5, 1.0, 2.0]
REPS = 16
P_READ = binom.cdf(vp.COUNT - vp.CUT, vp.COUNT, 0.05)


def cells(D):
    c = {}
    for N, f in FS + FM:
        for d in D:
            c[(N, d)] = (N, d, REPS, f)
    return list(c.values())


def simulate(cs, F, beta_fs, beta_fm, a, rng, drift):
    out = {}
    for N, d, n, f in cs:
        eps = d / np.sqrt(N) * (1 + vp.EPS_SD * rng.standard_normal((R, n)))
        b = beta_fm if f in (1, 2) else beta_fs
        p = (1 + eps) / 2 if drift else ndtr(a * eps * np.sqrt(N0) * (N * F[:, [f]] / N0) ** b)
        win = rng.random((R, n)) < p
        ok = (rng.random((R, n)) >= vp.U) & (rng.random((R, n)) < P_READ)
        out[(N, d)] = (ok.sum(1), (win & ok).sum(1))
    return out


def fit(series, sim, D):
    keys = [(N, d) for N, f in series for d in D]
    eps = np.array([d / np.sqrt(N) for N, d in keys])
    Ns = np.array([N for N, d in keys])
    x = vp.A[:, None, None] * (eps * np.sqrt(N0)) * (Ns / N0) ** vp.B[:, None]
    LP, LQ = log_ndtr(x).reshape(-1, len(keys)), log_ndtr(-x).reshape(-1, len(keys))
    n = np.stack([sim[k][0] for k in keys], 1).astype(float)
    k = np.stack([sim[k][1] for k in keys], 1).astype(float)
    pd = (1 + eps) / 2
    lld = k @ np.log(pd) + (n - k) @ np.log(1 - pd)
    lo_all, hi_all, best = [], [], []
    for s in range(0, R, 250):
        ks, ns = k[s:s + 250], n[s:s + 250]
        ll = (LP @ ks.T + LQ @ (ns - ks).T).reshape(len(vp.A), len(vp.B), -1)
        prof = ll.max(0)
        lo, hi = vp.first_last(prof >= prof.max(0) - vp.HALF, vp.B)
        lo_all.append(lo); hi_all.append(hi); best.append(prof.max(0))
    return np.concatenate(lo_all), np.concatenate(hi_all), np.concatenate(best), lld


def verdicts(sim, D):
    l1, h1, b1, d1 = fit(FS, sim, D)
    l2, h2, b2, d2 = fit(FM, sim, D)
    inc = lambda l, h, v: (l <= v + 1e-9) & (h >= v - 1e-9)
    return dict(fs5=~inc(l1, h1, 0) & inc(l1, h1, 0.5), fs0=inc(l1, h1, 0) & ~inc(l1, h1, 0.5),
                below=h2 < 0.5 - 1e-9, incl=inc(l2, h2, 0.5), above=l2 > 0.5 + 1e-9,
                drift=(b1 + b2) - (d1 + d2) >= vp.DRIFT_LR)


def main():
    print(f"viedma_power3.py  seed {SEED}  R = {R}  N0 = {N0:.0f}  16 runs per (N, Delta), 240 runs with Delta > 0;"
          f" misread 0.05, unfinished {vp.U}")
    truths = {"COUNT_a565": (0.5, 0.5, 0.565), "COUNT_a25": (0.5, 0.5, 0.25), "MODEL_a565": (0.5, 0.13, 0.565),
              "MODEL_a25": (0.5, 0.13, 0.25), "FIXED_a565": (0.0, 0.0, 0.565), "DRIFT": None}
    print("truth        pilot | fs:back0.5 back0 | fm:below incl0.5 above | driftX | RIGHT_joint")
    for ti, (tn, tr) in enumerate(truths.items()):
        rng = np.random.default_rng(np.random.SeedSequence([SEED, ti]))
        bfs, bfm, a = tr if tr else (0, 0, 0)
        F = np.exp(vp.NERR_SD * rng.standard_normal((R, 3)))
        # pilot: 8 runs at Delta = 1.5, N = N0, fraction 0
        eps = 1.5 / np.sqrt(N0) * (1 + vp.EPS_SD * rng.standard_normal((R, 8)))
        p = (1 + eps) / 2 if tr is None else ndtr(a * eps * np.sqrt(N0) * (N0 * F[:, [0]] / N0) ** bfs)
        win = rng.random((R, 8)) < p
        ok = (rng.random((R, 8)) >= vp.U) & (rng.random((R, 8)) < P_READ)
        trig = (ok.sum(1) > 0) & ((win & ok).sum(1) == ok.sum(1))
        vh = verdicts(simulate(cells(D_HI), F, bfs, bfm, a, rng, tr is None), D_HI)
        vl = verdicts(simulate(cells(D_LO), F, bfs, bfm, a, rng, tr is None), D_LO)
        v = {k: np.where(trig, vl[k], vh[k]) for k in vh}
        right = {"COUNT": v["fs5"] & v["incl"], "MODEL": v["fs5"] & v["below"], "FIXED": v["fs0"],
                 "DRIFT": ~v["drift"]}[tn.split("_")[0]]
        print(f"{tn:<12} {trig.mean():5.3f} | {v['fs5'].mean():10.3f} {v['fs0'].mean():5.3f} |"
              f" {v['below'].mean():8.3f} {v['incl'].mean():7.3f} {v['above'].mean():5.3f} | {v['drift'].mean():6.3f} |"
              f" {right.mean():8.3f}")
    print("pilot = share of experiments in which the pilot rule switched to Delta = 0.5, 1, 2;"
          " driftX = share rejecting drift at 100:1; RIGHT_joint = share giving the right joint verdict (see docstring)")


if __name__ == "__main__":
    main()
