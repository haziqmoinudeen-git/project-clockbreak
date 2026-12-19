# Chronology-derived rate hierarchy

The deposited script `01_PAML/00_CODEML/scripts/calculate_rateprior.R` in the [original analysis repository](https://github.com/sabifo4/LUCA-divtimes) calculates the maximum root-to-tip molecular distance from `LUCAdup_topo_bl_rooted.tree`. It divides 3.6654530849 substitutions per site by 4.52 Ga, giving 0.810940948. The resulting historical Gamma shape/rate (2, 2.5) on the mean across loci has mean 0.8. Uniform Dirichlet proportions distribute that mean across loci. The PAML parameter is a rate in the Gamma density, consistent with the controls and not the scale wording in the article. Dispersion uses Gamma(1,10) on its mean.

Data-derived molecular distances and the assumed geological age enter the hyperprior. This empirical-Bayes construction means the rate hierarchy is not independent chronological evidence. It does not establish formal circularity.

The transferred EF benchmark proxy has Gamma(1.811887, rate 27.53203), mean 0.065810 substitutions/site/Ga. The approximate ILN mean rises 2.01 Myr under the proxy, with good raw weight overlap. GBM raw ESS near 10–11 is insufficient. Independent held-out temporal prediction for the underlying benchmarks is weak. Transfer across all five families is a sensitivity experiment, not a validated primordial rate distribution. Prior predictive EF connecting-edge exceedances were 49/50000 and 51/50000 under the historical ILN and GBM models, respectively, and zero observed under the proxy.

[Rate calculation](../evidence/rate-prior/rate_derivation.tsv) · [Benchmark distributions](../evidence/rate-prior/empirical_benchmarks.tsv) · [Prior predictive tests](../evidence/rate-prior/prior_predictive.tsv) · [Reweighting](../evidence/model-sensitivity/temporal_and_rate_reweighting.tsv)
