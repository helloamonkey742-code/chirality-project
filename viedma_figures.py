"""Figures for journals/viedma_paper_draft.md (paper 2, Viedma grinding).

viedma_fig_collapse.png  win rate against Delta for every simulated N (viedma_sim.log base table, viedma_big.log),
                         with Phi(a Delta) at the shared fit, Phi(Delta) and neutral drift at N = 250.
viedma_fig_choi.png      Choi et al. 2024 Fig. 4A outcomes (blind_lab.log) against Phi(0.565 eps sqrt(N)) at
                         N = 100, 400 and the fitted N_eff = 34.
viedma_fig_predict.png   what Equation (2) predicts on the planned grid (Delta 0, 1.5, 3, 6; N 6,000, 25,000,
                         100,000) if beta = 0.5 (counting noise) or beta = 0 (fixed deciders), at a = 0.565.
Error bars are Clopper-Pearson 95% intervals. Self-check: every count below is re-read from its log and must match.
Run: /opt/anaconda3/bin/python viedma_figures.py
"""
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import binomtest, norm

OUT = "journals/"
INK, INK2, MUTED, GRID, AXIS = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7"
BLUE, ORANGE = "#2a78d6", "#eb6834"
RAMP7 = ["#86b6ef", "#5598e7", "#2a78d6", "#256abf", "#1c5cab", "#104281", "#0d366b"]  # blue 250..700, small N light
plt.rcParams.update({"font.size": 8, "axes.edgecolor": AXIS, "axes.labelcolor": INK, "xtick.color": INK2,
                     "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5, "axes.axisbelow": True,
                     "legend.frameon": False})

# N -> {Delta: (wins, runs)}; viedma_sim.log lines 6-25, viedma_big.log
SIM = {
    250: {0: (57, 100), 0.5: (59, 100), 1: (75, 100), 2: (87, 100)},
    1000: {0: (54, 100), 0.5: (73, 100), 1: (73, 100), 2: (87, 100)},
    4000: {0: (60, 100), 0.5: (65, 100), 1: (69, 100), 2: (86, 100)},
    16000: {0: (43, 80), 0.5: (55, 80), 1: (54, 80), 2: (67, 80)},
    64000: {0: (17, 30), 0.5: (19, 30), 1: (21, 30), 2: (27, 30)},
    256000: {1: (20, 30), 2: (25, 30), 3: (29, 30)},
    1024000: {3: (9, 10)},
}
A_FIT, A_LO, A_HI = 0.565, 0.505, 0.619  # one a over N = 250-256,000 (viedma_big.log)
# CEE_i -> (followed the initial majority, runs); blind_lab.log, Choi et al. 2024 Fig. 4A
CHOI = {0.1: (10, 17), 0.2: (7, 10), 0.3: (8, 10), 0.4: (9, 10), 0.5: (10, 10)}
NEFF, NEFF_LO, NEFF_HI = 34, 12, 76


def check():
    sim = [ln for ln in open("viedma_sim.log").read().splitlines()[5:25]]
    for ln in sim:
        n, d, wins, runs = re.match(r"(\d+)\s+([\d.]+)\s+[\d.]+\s+(\d+)\s+\d+\s+\d+\s+(\d+)", ln).group(1, 2, 4, 3)
        assert SIM[int(n)][float(d)] == (int(wins), int(runs)), ln
    big = open("viedma_big.log").read()
    rows = re.findall(r"^(256000|1024000)\s+([\d.]+)\s+(\d+)\s+(\d+)", big, re.M)
    assert len(rows) == 4 and all(SIM[int(n)][float(d)] == (int(w), int(r)) for n, d, r, w in rows), rows
    assert f"one a over N = 250-256,000: {A_FIT} [{A_LO}, {A_HI}]" in big
    lab = open("blind_lab.log").read()
    rows = re.findall(r"CEE_i ([\d.]+): follow (\d+), against (\d+)", lab)
    assert len(rows) == 5 and all(CHOI[float(c)] == (int(f), int(f) + int(a)) for c, f, a in rows), rows
    assert f"N_eff = {NEFF}, 95% CI {NEFF_LO}-{NEFF_HI}," in lab


def points(ax, x, k, n, color, marker, label=None):
    lo, hi = binomtest(k, n).proportion_ci()
    ax.errorbar(x, k / n, yerr=[[k / n - lo], [hi - k / n]], fmt=marker, ms=5, color=color, mec="white", mew=0.6,
                elinewidth=1, capsize=0, label=label)


def fig_collapse():
    fig, ax = plt.subplots(figsize=(6.5, 4.2))
    d = np.linspace(0, 3.2, 200)
    ax.fill_between(d, norm.cdf(A_LO * d), norm.cdf(A_HI * d), color=ORANGE, alpha=0.15, lw=0)
    ax.plot(d, norm.cdf(A_FIT * d), color=ORANGE, lw=1.5)
    ax.plot(d, norm.cdf(d), color=INK2, lw=1.2, ls="--")
    ax.plot(d, (1 + d / np.sqrt(250)) / 2, color=MUTED, lw=1.2, ls=":")
    for (n, cells), color, marker, off in zip(SIM.items(), RAMP7, "osD^vph", np.linspace(-0.12, 0.12, 7)):
        for i, (dd, (k, r)) in enumerate(cells.items()):
            points(ax, dd + off, k, r, color, marker, f"N = {n:,}" if i == 0 else None)
    ax.text(3.22, norm.cdf(A_FIT * 3.2), f"Φ({A_FIT}Δ), fitted", color=INK, va="center", fontsize=7)
    ax.text(3.22, norm.cdf(3.2), "Φ(Δ)", color=INK, va="center", fontsize=7)
    ax.text(3.22, (1 + 3.2 / np.sqrt(250)) / 2, "drift, N = 250", color=INK, va="center", fontsize=7)
    ax.set(xlim=(-0.2, 3.9), ylim=(0.3, 1.02), xticks=[0, 0.5, 1, 2, 3],
           xlabel="Δ = ε√N", ylabel="Share of runs won by the initial majority")
    ax.legend(loc="upper left", ncol=2, fontsize=7, handletextpad=0.3)
    fig.tight_layout()
    fig.savefig(OUT + "viedma_fig_collapse.png", dpi=300)


def fig_choi():
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    e = np.linspace(0, 0.55, 200)
    ax.fill_between(e, norm.cdf(A_FIT * e * np.sqrt(NEFF_LO)), norm.cdf(A_FIT * e * np.sqrt(NEFF_HI)),
                    color=ORANGE, alpha=0.15, lw=0)
    for n, color, ls, lw, label in [(NEFF, ORANGE, "-", 1.5, f"Φ(0.565 ε√N), fitted N = {NEFF}"),
                                    (100, INK2, "--", 1.2, "N = 100"), (400, MUTED, ":", 1.2, "N = 400")]:
        ax.plot(e, norm.cdf(A_FIT * e * np.sqrt(n)), color=color, ls=ls, lw=lw, label=label)
    for i, (c, (k, r)) in enumerate(CHOI.items()):
        points(ax, c, k, r, BLUE, "o", "Choi et al. (2024), Fig. 4A" if i == 0 else None)
    ax.set(xlim=(0, 0.55), ylim=(0.3, 1.04), xticks=list(CHOI),
           xlabel=r"Initial crystal enantiomeric excess, CEE$_\mathrm{i}$ (ε)",
           ylabel="Share of runs that followed the initial majority")
    ax.legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT + "viedma_fig_choi.png", dpi=300)


def fig_predict():
    n0, grid, ns = 25000, [0, 1.5, 3, 6], [6000, 25000, 100000]
    d = np.linspace(0, 6.3, 200)
    fig, axes = plt.subplots(1, 2, figsize=(6.5, 3.0), sharey=True)
    for ax, beta, title in zip(axes, [0.5, 0], ["β = 0.5: counting noise", "β = 0: fixed deciders"]):
        for n, color, marker, off in zip(ns, [RAMP7[0], RAMP7[3], RAMP7[6]], "osD", [-0.25, 0, 0.25]):
            p = lambda x: norm.cdf(A_FIT * x * (n / n0) ** (beta - 0.5))  # Equation (2) written in Delta
            ax.plot(d, p(d), color=color, lw=1.5)
            ax.plot(np.array(grid) + off * (beta == 0.5), p(np.array(grid)), marker, color=color, ms=5, mec="white",
                    mew=0.6, ls="none",
                    label=f"N = {n:,}")
        ax.set(title=title, xticks=grid, xlabel="Δ = ε√N")
        ax.title.set(color=INK, fontsize=8)
    axes[0].text(2.4, 0.62, "all three N fall on one curve\n(markers offset)", color=INK2, fontsize=7)
    axes[0].set_ylabel("Predicted share won by the initial majority")
    axes[1].legend(loc="lower right", fontsize=7)
    fig.tight_layout()
    fig.savefig(OUT + "viedma_fig_predict.png", dpi=300)


check()
fig_collapse()
fig_choi()
fig_predict()
print("self-check passed (viedma_sim.log, viedma_big.log, blind_lab.log); wrote viedma_fig_collapse.png, "
      "viedma_fig_choi.png, viedma_fig_predict.png in journals/ (300 dpi)")
