"""POST-HOC add-on to viedma_power2.py (2026-12-29, written after seeing viedma_power2.log): the same analysis with
16 runs in every Delta > 0 cell of both series (ALL16), to see what the fixed-size series needs. No predictions."""
import numpy as np
import viedma_power2 as p2
cs = [(N, d, 16, f) for N, d, n, f in p2.cells(16)]
print(f"ALL16: {sum(c[2] for c in cs)} runs with Delta > 0")
print("truth        | fixed-size: back0.5 back0 | fixed-mass: excl0.5")
for ti, (tn, tr) in enumerate({"COUNT_a565": (0.5, 0.5, 0.565), "MODEL_a565": (0.5, 0.13, 0.565), "FIXED_a565": (0, 0, 0.565),
                                "COUNT_a25": (0.5, 0.5, 0.25), "MODEL_a25": (0.5, 0.13, 0.25)}.items()):
    sim = p2.simulate(cs, *tr, np.random.default_rng(np.random.SeedSequence([p2.SEED, 9, ti])))
    l1, h1, _ = p2.beta_ci(p2.FS, sim); l2, h2, _ = p2.beta_ci(p2.FM, sim)
    inc = lambda l, h, v: (l <= v + 1e-9) & (h >= v - 1e-9)
    print(f"{tn:<12} | {np.mean(~inc(l1,h1,0)&inc(l1,h1,.5)):10.3f} {np.mean(inc(l1,h1,0)&~inc(l1,h1,.5)):6.3f} | {np.mean(~inc(l2,h2,.5)):10.3f}")
