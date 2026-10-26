# viedma_power.py: can a home bench tell the √N rule from its rivals?

Run 2026-10-25 (seed 20261025, 2000 simulated experiments per scenario, 10 s). Predictions in
`viedma_power_predictions.txt`, hashed with the script in `viedma_power_predictions.sha256` before the
first run; one edit before hashing (the β grid now holds 0 and 0.5 exactly). Output: `viedma_power.log`.

**What it is.** Outcome-level Monte Carlo of the planned NaClO3 grinding design: per run, a true excess
(5% mixing error), a true crystal count (20% error per sieve fraction), win or lose under a stated truth,
5% unfinished, and a 100-crystal polarizer count scored only at ≥ 91 of 100. Each simulated experiment is
fitted for β in P = Φ(a·ε·√N0·(N/N0)^β), N0 = 25,000.

**Result: 10 of 12 predictions held.**
- Failed, both narrowly: P2 (78-run original grid at a = 0.565 decides 74%, predicted 75–95%) and P4
  (78-run raised grid at a = 0.25 decides 65%, predicted ≥ 70%). The hand arithmetic was a little
  optimistic about the smaller designs.
- P11 held for a reason other than the one predicted: the 78-run raised grid fails W1 (a = 0.25), not W2.
- Only WIDE_FULL (Δ 0, 1.5, 3, 6; 144 runs) passes all four "works" tests. It decides β in 93% of
  experiments at a = 0.565 and at a = 0.25, 79% at a = 0.17; median β interval width 0.40; drift rejected
  in ≥ 98% (≥ 91% at a = 0.17 with 8% misreads); at 5% misreads, if β = 0 it says so 92% of the time and
  wrongly backs √N 0.6% of the time.
- The original 144-run grid (Δ 0, 0.5, 1, 2) decides only 30% at a = 0.25, but 93% at a = 1, where
  WIDE_FULL saturates (71%).
- A hidden L/D bias worth 0.3 in Φ leaves the β answer unchanged (mirror arm); the Δ = 0 runs alone flag it
  only 13% of the time.
- The 91-of-100 scoring rule is a cliff: 5% of runs unscored at 2% misreads, 8% at 5%, 31% at 8%.

**Limits.** The truths are curves, not chemistry. Runs are independent (no batch drift in a, no
temperature seasons, no agglomeration); N is the starting count; misread rate is the same for all sieve
fractions.
