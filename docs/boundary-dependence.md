# Boundary dependence

Let R denote duplication-root age, T LUCA age and Z remaining parameters. The historical root U calibration has upper-tail probability ε=10⁻³⁰⁰, with density (1−ε)/B below the bound and an exponential tail of rate (1−ε)/(εB) above. At geological time resolution it is effectively hard. Every other factor stays fixed, including the separate direct LUCA bounded calibration (B{3.347,4.520,1e-300,1e-300}). Under the cross-braced duplication path the joint time-density factors and ordering are preserved. For B≤B0, the factor 1/B cancels in normalization and

`p_B(T,R,Z | D) = p_B0(T,R,Z | D,R≤B)`.

For root marginal CDF F_R and density f_R at the reference B0,

`d E_B[T]/dB = [f_R(B)/F_R(B)] [E(T | R=B,D) − E_B(T)]`.

This follows by differentiating the truncated first moment divided by F_R(B). It applies equally to an exact posterior if the latter is available, converged and has adequate support.

The 64 historical traces contain 713,762 complete draws. Each model has 16 distinct seeds. At 4.47 Ga the retained counts are 4250,3652,54820,40758 (partitioned ILN, GBM, concatenated ILN, GBM). All archived LUCA ages lie below 4.47. The 50 Myr displacement shifts both distribution endpoints. Conditional effective mean sample sizes (conservative combination of chain and batch estimates) are 4109,3375,44303,40758. The 4000 chain-resampled quantile and mean contrasts are in the paired table. The 70 Myr cumulative mean regression uses 4.45–4.52; lower supported limits by model are 4.444,4.448,4.365,4.388 Ga under the preselected support screen. Dense local derivatives use bandwidths of 1–50 Myr and a chain-aware regression at the boundary. No extrapolation outside support.

The posterior slopes are 0.840,0.827,0.794,0.856 versus prior 0.970. Their ratios are 0.866,0.853,0.819,0.882. Full-chain prior uncertainty 0.962–0.977 agrees with split-block 0.961–0.978. The molecular update attenuates the slope modestly. It also increases conditional preference for older roots, with relative marginal evidence F_post/F_prior between .187 and .514 for 4.47 versus 4.52.

Fresh approximate fits at 4.40 and 4.54 Ga have continued-segment mean ages of 4.11187/4.23107 (ILN) and 4.15905/4.27782 (GBM), yielding broad slopes .851/.848. Full joint convergence fails, so these are corroborating pilots. Their conditioned 4.52 means agree with historical means within 0.26 and 1.17 Myr. Normalizing LUCA's marginal at each ceiling reduces the 20 Myr response to 14.66,15.32,10.78,16.17 Myr. Reweighting beyond its support is excluded. No converged direct posterior is available.

Within-boundary uncertainty and between-boundary uncertainty are computed separately. Equal 4.50–4.52 weights over a 1 Myr grid add about 5 Myr between-ceiling SD, with less than 1% total SD change. A 4.45–4.52 grid adds 16–18 Myr and increases total SD by 0.6–5.8%. Hypothetical uniform-B hyperprior models use normalized evidence ratios rather than equal posterior weights. The calibration uncertainty distribution is unknown. [Independent lunar chronology](https://www.nature.com/articles/s41586-024-08231-0) and [lunar solidification](https://doi.org/10.1073/pnas.2413802121) motivate sensitivity scenarios but do not establish a probability distribution over encoded-protein evolution.

[Primary paired contrasts](../evidence/boundary-dependence/paired_ceiling_comparison.tsv) · [Dense sweep](../evidence/boundary-dependence/ceiling_sweep.tsv) · [Local derivatives](../evidence/boundary-dependence/local_derivatives.tsv) · [Conditional ESS](../evidence/boundary-dependence/mean_uncertainty_batches.tsv) · [Coupling](../evidence/boundary-dependence/root_luca_coupling.tsv) · [Fresh runs](../evidence/boundary-dependence/fresh_fit_convergence.tsv) · [Variance decomposition](../evidence/boundary-dependence/boundary_uncertainty.tsv).
