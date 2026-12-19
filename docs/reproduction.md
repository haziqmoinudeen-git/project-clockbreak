# Independent reproduction

Use Python 3.12, the pinned requirements and 1 thread for numerical linear algebra. On Linux, Level 2 and Level 3 can retrieve only the required members of the official data archive. GCC/G++ and Info-ZIP unzip are needed for compiled prior draws and Deflate64 retrieval respectively. Fixed-branch CODEML validation requires an external PAML executable (build the pinned official 4.10.7 reference source, or provide an equivalent compatible version). The full original ZIP is unnecessary.

## Level 1: Immediate verification

From repository root:

```bash
python -m pip install -r requirements.txt
python scripts/verify/verify.py
python scripts/figures/render.py
```

The synthetic reversible 20-state missing-leaf test independently verifies P(b)1=1. The graph and pure-power calculation use the actual calibration graph. The four simulated prior chains are included; archive summaries are reconstructed from per-chain cumulative counts and sums rather than recycling the headline numbers. The aggregate integer certificate check recalculates the conservative Q ceilings from the recorded bounds. A full-coefficient check follows in Level 3. The small fixture is a synthetic mathematical model. The public historical aggregates are calculated from the complete archival dataset and contain no individual historical records.

## Level 2: Historical posterior audit

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python scripts/reproduce/fetch_inputs.py --group historical
python scripts/reproduce/historical.py
python scripts/reproduce/boundary_bootstrap.py
python scripts/reproduce/alternative_priors.py
python scripts/reproduce/rate.py
python src/prior_tail.py
python scripts/reproduce/prior_draws.py
```

The reader obtains members of the Bristol ZIP by validated byte ranges, approximately 500 MB compressed for the listed historical inputs. It validates original SHA256 when recovered, CRC32, byte count and compact trace hashes, plus the archive size and ETag. Use `--local-zip /path/to/LUCAdivtimes.zip` if you already have the complete archive, or `--inputs /path/to/extracted-cache` for the historical script if you have verified compact gzip members. Include the `tree.gz` input for independent mirror mapping validation. The source tree's 121 mirror relations are also represented in the released mapping table.

The historical script recomputes all 713,762 records, mean, conditional sweep, 4.47 comparison and full-chain regression, plus the rounded ILN conditional pair bound. It asserts equality to archived means within 1e−10 Ga. Dense uncertainty is estimated from whole-chain bootstrap; independent saved batches and more detailed intervals are in the evidence directory. for paired endpoint and slope bootstrap use python scripts/reproduce/boundary_bootstrap.py. The rare-event integration reuses the original sequential particle algorithm with independent graph construction; stochastic estimates should agree within their Monte Carlo errors. The Gibbs replication uses four independent seeds, and the included saved prior is verified directly in Level 1.

## Level 3: Likelihood and inference audit

```bash
python scripts/reproduce/fetch_inputs.py --group likelihood
python src/integer_certificate.py
python scripts/reproduce/likelihood.py --check-regenerated
python scripts/reproduce/likelihood.py --codeml /path/to/codeml
python src/root_integrated.py 3 --endpoints
```

The certificate is recomputed from original BV coordinates. Missing-tip experiments and regenerated-state scores use the real alignment, substitution matrix and fitted site-shape parameters. The regenerated states and twelve fixed-branch validation vectors are included. The portable calculation reproduces numerical score distortions directly and checks recorded regenerated Q scores within 0.001. CODEML tests include centres, random perturbations, observed and fully missing branches, and two regenerated fixed vectors per fit. Full conditional age grids can be evaluated by omitting `--endpoints`. The root quadrature holds all other nuisance variables fixed, compares 16 and 32 point integration, and does not yield a marginal age posterior.

The optional production sampler is a diagnostic continuation kernel, requiring CPU PyTorch in addition to the main requirements. It retains complete state and RNG checkpoints. The unresolved mixing problem is documented in [scope](scope-and-limitations.md). Successful repetition of the witness calculations requires no production MCMC. [Inference handoff](inference-handoff.md) describes its usage and convergence gates.
