"""viedma_power2.py: power of the registered bench design when the fixed-size and fixed-mass series are fitted apart.

POST-HOC (2026-12-29). viedma_design_sim.py showed that, in the model, changing N by crystal size at fixed mass does
not follow sqrt(N) (beta = 0.13), while changing N by mass does. Predictions: viedma_power2_predictions.txt.
Reuses the noise model and fitting grid of viedma_power.py (imported unchanged).
Run: /opt/anaconda3/bin/python viedma_power2.py > viedma_power2.log
"""
import numpy as np
from scipy.special import log_ndtr
import viedma_power as vp

SEED = 20261230
R = vp.R
N0 = vp.N0
FS = [(6000.0, 0), (25000.0, 0), (100000.0, 0)]          # fixed size (0.25 mm), fraction index as in viedma_power
FM = [(3200.0, 1), (25000.0, 0), (230000.0, 2)]          # fixed mass (1 g)
D = [1.5, 3.0, 6.0]


def cells(reps_size):
    c = {}
    for N, f in FS + FM:
        reps = reps_size if f in (1, 2) else 8
        for d in D:
            c[(N, d)] = (N, d, reps, f)
    return list(c.values())


def simulate(cs, beta_fs, beta_fm, a, rng, drift=False):
    F = np.exp(vp.NERR_SD * rng.standard_normal((R, 3)))
    from scipy.stats import binom
    from scipy.special import ndtr
    p_read = binom.cdf(vp.COUNT - vp.CUT, vp.COUNT, 0.05)
    out = {}
    for N, d, n, f in cs:
        eps = d / np.sqrt(N) * (1 + vp.EPS_SD * rng.standard_normal((R, n)))
        b = beta_fm if f in (1, 2) else beta_fs
        if drift:
            p = (1 + eps) / 2
        else:
            p = ndtr(a * eps * np.sqrt(N0) * (N * F[:, [f]] / N0) ** b)
        win = rng.random((R, n)) < p
        ok = (rng.random((R, n)) >= vp.U) & (rng.random((R, n)) < p_read)
        out[(N, d)] = (ok.sum(1), (win & ok).sum(1))
    return out


def beta_ci(series, sim):
    keys = [(N, d) for N, f in series for d in D]
    eps = np.array([d / np.sqrt(N) for N, d in keys])
    Ns = np.array([N for N, d in keys])
    x = vp.A[:, None, None] * (eps * np.sqrt(N0)) * (Ns / N0) ** vp.B[:, None]
    LP, LQ = log_ndtr(x).reshape(-1, len(keys)), log_ndtr(-x).reshape(-1, len(keys))
    n = np.stack([sim[k][0] for k in keys], 1).astype(float)
    k = np.stack([sim[k][1] for k in keys], 1).astype(float)
    lo_all, hi_all, bh = [], [], []
    for s in range(0, R, 250):
        ks, ns = k[s:s + 250], n[s:s + 250]
        ll = (LP @ ks.T + LQ @ (ns - ks).T).reshape(len(vp.A), len(vp.B), -1)
        prof = ll.max(0)
        inb = prof >= prof.max(0) - vp.HALF
        lo, hi = vp.first_last(inb, vp.B)
        lo_all.append(lo); hi_all.append(hi); bh.append(vp.B[prof.argmax(0)])
    return np.concatenate(lo_all), np.concatenate(hi_all), np.concatenate(bh)


def main():
    print(f"viedma_power2.py  seed {SEED}  R = {R}  N0 = {N0:.0f}  misread 0.05, unfinished {vp.U}")
    truths = {"COUNT_a565": (0.5, 0.5, 0.565), "MODEL_a565": (0.5, 0.13, 0.565), "FIXED_a565": (0.0, 0.0, 0.565),
              "COUNT_a25": (0.5, 0.5, 0.25), "MODEL_a25": (0.5, 0.13, 0.25), "FIXED_a25": (0.0, 0.0, 0.25),
              "DRIFT": None}
    res = {}
    for di, (dn, reps) in enumerate((("REG", 8), ("SIZE16", 16))):
        cs = cells(reps)
        print(f"\n=== {dn}: {sum(c[2] for c in cs)} runs with Delta > 0 (fixed-size and fixed-mass series) ===")
        print("truth        | fixed-size: back0.5 back0  med_b | fixed-mass: excl0.5 incl0.5 med_b  ci_width")
        for ti, (tn, tr) in enumerate(truths.items()):
            rng = np.random.default_rng(np.random.SeedSequence([SEED, di, ti]))
            sim = simulate(cs, *(tr if tr else (0, 0, 0)), rng, drift=tr is None)
            l1, h1, b1 = beta_ci(FS, sim)
            l2, h2, b2 = beta_ci(FM, sim)
            inc = lambda l, h, v: (l <= v + 1e-9) & (h >= v - 1e-9)
            r = dict(fs5=np.mean(~inc(l1, h1, 0) & inc(l1, h1, 0.5)), fs0=np.mean(inc(l1, h1, 0) & ~inc(l1, h1, 0.5)),
                     fm_ex=np.mean(~inc(l2, h2, 0.5)), fm_in=np.mean(inc(l2, h2, 0.5)),
                     b1=np.median(b1), b2=np.median(b2), w2=np.median(h2 - l2))
            res[dn, tn] = r
            print(f"{tn:<12} | {r['fs5']:10.3f} {r['fs0']:6.3f} {r['b1']:6.2f} | {r['fm_ex']:12.3f} {r['fm_in']:7.3f}"
                  f" {r['b2']:6.2f} {r['w2']:7.2f}")
    g = lambda d, t, k: res[d, t][k]
    checks = [("Q1", min(g("REG", "COUNT_a565", "fs5"), g("REG", "MODEL_a565", "fs5")) >= 0.80),
              ("Q2", g("REG", "MODEL_a565", "fm_ex") >= 0.60),
              ("Q3", g("REG", "COUNT_a565", "fm_ex") <= 0.07),
              ("Q4", g("SIZE16", "MODEL_a565", "fm_ex") - g("REG", "MODEL_a565", "fm_ex") >= 0.10),
              ("Q5", g("REG", "FIXED_a565", "fs0") >= 0.80)]
    print("\nPREDICTIONS (viedma_power2_predictions.txt)")
    for name, ok in checks:
        print(f"  {name} {'HELD' if ok else 'FAILED'}")
    print("columns: back0.5 = interval excludes 0 and includes 0.5; back0 = includes 0, excludes 0.5;"
          " excl0.5 / incl0.5 = fixed-mass interval excludes / includes 0.5; med_b = median fitted beta")


if __name__ == "__main__":
    main()
