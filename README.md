# Fused multilayer Gaussian graphical models: three examples

Research code for joint estimation of regression coefficients and residual precision networks across ordered groups, with inference for adjacent-group regression changes. Each saved result describes **one dataset or one data split**, not a Monte Carlo estimate or a reproduction of a manuscript aggregate table.

| Example | Purpose | Entry point |
| --- | --- | --- |
| [Small K=10 estimation](examples/estimation_simulation/README.md) | Manuscript Simulation 1 activity-block DGP at reduced dimensions; recovery of `B` and `Omega` | `examples/estimation_simulation/run_example.R` |
| [K=5 testing](examples/testing_simulation/README.md) | BIC and StARS tuning, global row tests, and entrywise tests | `examples/testing_simulation/run_example.R` |
| [MOMS-PI real data](examples/momspi_real_data/README.md) | Four-visit Fused fit and held-out scoring on one processed split | `examples/momspi_real_data/run_example.R` |

To fit your own grouped data, use [run_custom_data.R](run_custom_data.R). The three example runners above keep their saved study settings; the custom runner reads matrices you supply and never calls a DGP.

## Requirements and installation

R 4.3 and `Matrix`, `foreach`, `grpreg`, `glmnet`, `glasso`, `huge`, and `MASS` are required for fitting. The K=5 run's exact versions are in [package_versions.csv](examples/testing_simulation/example_results/package_versions.csv). Install these packages into your R library, then run:

```bash
Rscript -e 'install.packages(c("Matrix","foreach","grpreg","glmnet","glasso","huge","MASS"))'
```

## Usage

To display the saved examples:

```bash
Rscript examples/estimation_simulation/run_example.R
Rscript examples/testing_simulation/run_example.R
Rscript examples/momspi_real_data/run_example.R
```

These commands display saved CSVs without fitting. Scripts resolve paths relative to their own location.

## Recompute the examples

Run these from the repository root. Full fits can take hours; submit them as separate `sbatch` jobs on a cluster.

```bash
Rscript examples/estimation_simulation/run_example.R --recompute
Rscript examples/testing_simulation/run_example.R --recompute
Rscript examples/momspi_real_data/run_example.R --recompute
```

The estimation command refits with committed tuning; its README explains independent recalibration. The testing command regenerates all stages, and the MOMS-PI command refits the fixed-settings split. Fixed seeds control data and subsamples, but package binaries are not pinned, so numerical results may vary slightly by environment.

## Fit your own data

Save an RDS list containing `X_list` and `Y_list`. Each list has one numeric matrix per ordered group. Within a group, rows of `X` and `Y` must represent the same observations in the same order. All groups must have the same predictor count `p` and response count `q`; group sample sizes may differ. Use finite values without missing entries, preprocess predictors and responses as appropriate for your study, and do not include an intercept column. If you know the generating parameters, also provide `B_true[p,q,K]` and `Omega_true[q,q,K]`. If there is no truth, supply matching `X_test_list` and `Y_test_list`, or the runner will hold out 20% of rows per group before fitting. For example, if your matrices are already in R:

```r
saveRDS(list(X_list = list(X1, X2, X3, X4),
             Y_list = list(Y1, Y2, Y3, Y4)), "my_data.rds")
```

Run a fit with chosen positive penalty multipliers. The optional contrast tests the change from one group to the next:

```bash
Rscript run_custom_data.R my_data.rds my_results 3 0.3 --contrast 3 4
```

If fitting finished but a later reporting step failed, rerun the same command with `--resume` at the end. This reuses `fit.rds` only when its training-data checksum, dimensions, and tuning multipliers match the input.

The runner writes `fit.rds` containing `B[p,q,K]` and `Omega[q,q,K]`, plus `fit_summary.csv` with coefficient and network sparsity. With known truth, it writes `recovery_metrics.csv` with group-specific TPR, TNR, FDP, MCC, F1, and relative Frobenius error for `B` and `Omega`. With held-out observations, it writes `heldout_metrics.csv` with RMSSPE and RMSE. The pooled RMSSPE follows the MOMS-PI score: the square root of the sum of each group's precision-weighted mean squared prediction error. With `--contrast`, it also writes `row_tests.csv`, `entry_tests.csv`, and `test_summary.csv`. Row tests use nominal level 0.05 and entrywise tests target FDR 0.20. The output directory must be empty. The multipliers scale penalties by `sqrt(log(p)/n_k)` and `sqrt(log(q)/mean(n_k))`; choose them for your dataset rather than treating the saved example choices as universal.

## Repository layout and provenance

Each example has a README, runner, committed `example_results/`, and an ignored `results/` directory for generated files. Shared estimation and inference code is in `method.R` and `vendor/`.

Saved tuning selected lambda **3**, gamma **0.3** for K=10 and lambda **2.5**, gamma **0.4** for K=5. MOMS-PI uses fixed lambda **8**, gamma **0.8**. The example READMEs document protocols, saved metrics, and differences from the manuscript analyses.

The MOMS-PI example starts from processed matrices derived from the publicly available [HMP2Data Bioconductor package](https://bioconductor.org/packages/HMP2Data/), which lists an Artistic-2.0 license. It does not redo OTU selection or variance-stabilizing transformation. Its [README](examples/momspi_real_data/README.md) documents the archived JMMLE comparison and source checksums. No subject identifiers are present in the saved processed matrices.
