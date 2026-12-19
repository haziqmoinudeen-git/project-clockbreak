![Project Clockbreak — molecular chronology, mathematical audit, reproducible evidence](assets/clockbreak-banner.png)

# Project Clockbreak

**A mathematical and computational audit of the molecular chronology of the last universal common ancestor**

Haziq Moinudeen and Alp Duygu

UCL Elizabeth Garrett Anderson Institute for Women's Health and UCL Department of Chemistry, respectively.

An independent audit of the dating analyses in Moody et al. (2024), *The nature of the last universal common ancestor and its impact on the early Earth system*. [Nature Ecology & Evolution 8, 1654–1666](https://doi.org/10.1038/s41559-024-02461-1).

[Evidence matrix](evidence/claim-evidence-matrix.tsv) · [Mathematical methods](docs/methods.md) · [Reproduce the results](docs/reproduction.md) · [Companion study](docs/molecular-feasibility.md)

## The chronology moves when the ceiling moves

**Reducing the historical maximum age of the ancestral duplication from 4.52 to 4.47 Ga shifts the inferred mean LUCA age 39.9–42.8 Myr younger across all four principal dating configurations.** None of the 713,762 recovered LUCA ages exceeds 4.47 Ga. The change operates through the joint duplication-root and LUCA distribution.

![Four historical posterior means and 95% intervals at root ceilings 4.52 and 4.47 Ga](figures/paired-boundary-displacement.png)

| Historical model | 4.52 Ga ceiling | 4.47 Ga ceiling | Change |
|---|---:|---:|---:|
| Partitioned ILN | 4.213607 | 4.171792 | −41.82 Myr |
| Partitioned GBM | 4.260018 | 4.218201 | −41.82 Myr |
| Concatenated ILN | 4.180639 | 4.140768 | −39.87 Myr |
| Concatenated GBM | 4.274561 | 4.231780 | −42.78 Myr |

[Paired posterior table](evidence/boundary-dependence/paired_ceiling_comparison.tsv) · [Derivation and uncertainty](docs/boundary-dependence.md)

The historical approximate posterior retains 82–88% of effective-prior boundary sensitivity over 4.45–4.52 Ga. The ratio compares derivatives of mean age with respect to the ceiling. Absolute age estimates remain conditional on the calibration and relaxed-clock model.

## Four findings

### I. Chronology-derived rate priors

The historical mean rate was informed by dividing the fitted molecular tree height, 3.665453 substitutions per site, by the assumed 4.52 Ga root age. The resulting 0.810941 substitutions/site/Ga was rounded through the Gamma hyperprior to a mean of 0.8. This is an empirical-Bayes dependency. Under a transferred EF benchmark the approximate partitioned ILN mean changed by only +2.01 Myr, while GBM importance sampling failed.

[Rate-prior derivation](docs/rate-prior.md) · [Numerical construction](evidence/rate-prior/rate_derivation.tsv) · [Reproduce](docs/reproduction.md#level-2-historical-posterior-audit)

### II. Effective temporal prior concentration

The calibrated effective prior has mean 4.426136 Ga and 99.988125% of 160,000 simulated draws above 4 Ga. Independent targeted integration estimates 99.990883%, with Monte Carlo SE 0.000194 percentage points. The historical molecular update shifts the four means younger by 151–245 Myr. Replacing the LUCA marginal with a uniform reference shifts approximate posterior means 35–151 Myr younger.

![Effective calibrated prior and four archived approximate posterior distributions](figures/effective-prior.png)

The 77-dimensional asymptotic volume mechanism applies after removing direct LUCA calibration. The fully calibrated model retains finite-range concentration but has asymptotic exponent zero.

[Temporal-volume derivation](docs/temporal-prior.md) · [Prior summaries and rare-event experiments](evidence/temporal-prior/rare_event_estimates.tsv) · [Reproduce](docs/reproduction.md#level-1-immediate-verification)

### III. Posterior boundary dependence

Analytical nested conditioning and independent-chain bootstrap reproduce the slope across the supported range. The effective prior slope is 0.970 Ga/Ga, and the historical posterior slopes are 0.794–0.856. Both credible limits shift younger at 4.47 Ga. Fresh approximate fits at 4.40 and 4.54 Ga yield provisional slopes near 0.85, with incomplete convergence of the full target.

![Prior and posterior mean ages across supported root ceilings](figures/ceiling-response.png)

[Boundary mathematics](docs/boundary-dependence.md) · [Slope estimates](evidence/boundary-dependence/boundary_slopes.tsv) · [Reproduce](docs/reproduction.md#level-2-historical-posterior-audit)

### IV. Numerical likelihood approximation

A completely unobserved tip has a stochastic transition matrix acting on an all-ones vector. Its exact likelihood is invariant to its own pendant molecular length. The deposited quadratic approximation assigns artificial penalties of order 10¹² log units to two such directions. Direct pruning and fixed-branch CODEML agree within 0.000061 log units over 45 validation comparisons.

![Exact invariance and artificial approximate penalties for unobserved terminal sequences](figures/unobserved-branch.png)

The archived partitioned ILN scores imply large minimum missing-tip molecular lengths **conditional on the verified scoring reconstruction**. Under the corresponding exact lognormal model the selected joint diagnostic has probability at most 6.3 × 10⁻⁶. The diagnostic does not supply the missing historical branch-rate vectors. Regenerated joint states exhibit errors of thousands of nats. At 24 regenerated GBM backgrounds the approximate likelihood exaggerates the younger-versus-older endpoint penalty by a mean 35.23 nats. The direct conditional likelihood also favours the older endpoint. Removing only the two artificial quadratic directions produced negligible age shifts in available approximate pilots.

[Likelihood theorem and certificate](docs/likelihood-approximation.md) · [Controlled perturbations](evidence/likelihood/missing_tip_length_sweep.tsv) · [Reproduce](docs/reproduction.md#level-3-likelihood-and-inference-audit)

## Evidence ledger

| Finding | Primary result | Evidence | Reproduction |
|---|---|---|---|
| RATE-01 | 3.665453 / 4.52 = 0.810941 | [Rate provenance](evidence/rate-prior/rate_derivation.tsv) | [Tree-height calculation](scripts/reproduce/rate.py) |
| PRIOR-01 | Effective Hadean probability ≈99.99% | [Simulation and integration](evidence/temporal-prior/) | [Integration](src/prior_tail.py) |
| BOUNDARY-01 | 40–43 Myr shift | [64-chain aggregate checks](evidence/boundary-dependence/chain_moments.tsv) | [Historical reconstruction](scripts/reproduce/historical.py) |
| LIKELIHOOD-01 | Exact invariance; spurious curvature | [Likelihood tests](evidence/likelihood/) | [Integer certificate](src/integer_certificate.py) |

Each claim has a stable identifier, methods link and interpretive scope in the [claim-evidence matrix](evidence/claim-evidence-matrix.tsv).

## Verify on a research laptop

With Python 3.12 and the recorded dependencies:

```bash
python -m pip install -r requirements.txt
python scripts/verify/verify.py
```

The immediate verification checks mathematical invariance, the temporal graph, prior simulation summary, paired historical moments, likelihood-certificate arithmetic and numerical outputs. [Full reproduction](docs/reproduction.md) obtains the original historical records through selective ZIP-member retrieval, avoiding the complete 78.8 GB archive. Source files with unclear or non-commercial reuse restrictions remain at the authoritative archive.

## Companion investigation

[**HADEAN CLOCK — Ancient protein divergence challenges a Hadean origin of life**](https://doi.org/10.6084/m9.figshare.35355685) independently examines molecular divergence and conditional evolutionary feasibility. Clockbreak focuses on the inferential framework of the published dating analysis.

[HADEAN CLOCK repository](https://github.com/haziqmoinudeen-git/HADEAN-CLOCK) · [Software archive](https://doi.org/10.5281/zenodo.25213333) · [Companion calculations](docs/molecular-feasibility.md)

## Scientific scope

The archived chronology reproduces under its historical approximate framework. The experiments establish temporal-prior concentration, sensitivity to the root ceiling, empirical-Bayes rate provenance and a numerical likelihood defect. Hadean placement retains considerable support across several approximate sensitivity models. Nearby ceiling uncertainty contributes modest additional variance under the tested scenario weights. A fully converged direct-likelihood posterior and corrected absolute chronology remain unresolved. See [scope and limitations](docs/scope-and-limitations.md).

## Citation and provenance

Moody, E. R. R. et al. (2024). The nature of the last universal common ancestor and its impact on the early Earth system. *Nature Ecology & Evolution* **8**, 1654–1666. [DOI](https://doi.org/10.1038/s41559-024-02461-1).

Original sources: [analysis repository](https://github.com/sabifo4/LUCA-divtimes), [supplementary data](https://doi.org/10.6084/m9.figshare.24428659), [Bristol computational archive](https://doi.org/10.5523/bris.405xnm7ei36d2cj65nrirg3ip), [PAML](https://github.com/abacus-gene/paml). [Data provenance and rights](data/README.md).

Cite Moinudeen and Duygu, *Project Clockbreak*, with the release version or commit identifier used. See [CITATION.cff](CITATION.cff). Clockbreak has no assigned DOI.
