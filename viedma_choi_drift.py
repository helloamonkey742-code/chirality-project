"""viedma_choi_drift.py: likelihood ratio of Equation (1) over neutral drift for Choi et al. (2024) Figure 4A.

POST-HOC (2026-12-29), written after an outside check of the paper asked for the source of the "65 to 1" figure.
Data: Table 4 of the paper (runs and runs that followed the starting majority, by starting excess).
Equation (1): P = Phi(a * eps * sqrt(N)), a = 0.565. Drift: P = (1 + eps) / 2.
Run: /opt/anaconda3/bin/python viedma_choi_drift.py > viedma_choi_drift.log
"""
import numpy as np
from scipy.stats import norm

eps = np.array([0.1, 0.2, 0.3, 0.4, 0.5])
n = np.array([17, 10, 10, 10, 10])
k = np.array([10, 7, 8, 9, 10])
ll = lambda p: float(np.sum(k * np.log(p) + (n - k) * np.log(1 - p)))
lld = ll((1 + eps) / 2)
for N, label in ((34, "fitted effective N (one adjustable number)"), (100, "base prediction, 100 crystals"),
                 (400, "base prediction, 400 crystals")):
    p = np.clip(norm.cdf(0.565 * eps * np.sqrt(N)), 1e-12, 1 - 1e-12)
    print(f"N = {N:3d} ({label}): likelihood ratio Eq.(1) / drift = {np.exp(ll(p) - lld):.3g}")
