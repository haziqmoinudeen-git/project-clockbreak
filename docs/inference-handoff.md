# Direct likelihood inference handoff

The original archived trace does not contain complete branch rates. The regenerated states provided here permit exact score comparisons but are insufficient for corrected posterior distributions. Earlier direct 50,000-step chains remained nonstationary with strong joint log density drift and LUCA bulk ESS about 9–10. Direct importance weighting collapsed. These diagnostics are retained in [direct chains](../evidence/model-sensitivity/direct_chain_diagnostics.tsv).

The optional gradient-assisted sampler uses model-matched exact pruning, cached single-rate updates, compensated age updates, global scaling with 124 log c Jacobian, Gibbs updates of completely unobserved terminal log rates and three-step HMC proposals for locus rates. Run in a private compute directory with restricted inputs and a separate checkpoint path. Independent starts from supplied regenerated states are diagnostic. The initial metric is derived from each starting state and stays fixed on replay. It is not the original historical target's random state.

A common broad (4.54 Ga) root reference may be useful for the corrected boundary calculation. Preserve the direct LUCA and descendant calibrations and rate hierarchy. Only condition on narrower bounds if four independent chains demonstrate rank R-hat below 1.01, sufficient bulk and tail ESS (target 1000), stationarity of joint and per-partition scores, and conditional support. If support is inadequate, fit separate targets. No production convergence or corrected chronological estimate is claimed.

```bash
# Diagnostic only; the fourth argument is the total transition count.
BOUNDARY_GA=4.54 python src/direct_sampler.py 2 0 1 2000
```

Use clock 2 or 3 and start ID 0–3. Model ID 1 retains the historical temporal and rate hierarchy. Each state and RNG checkpoint is atomically replaced every 200 transitions, in build/direct/. Resume with the same clock, start, boundary and an increased total. Use the eight-task array template locally or on a suitable authorized cluster. The first two-transition smoke check is a code-path check, not evidence of convergence. No cluster submission is included.
