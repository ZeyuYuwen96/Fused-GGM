# Fused multilayer Gaussian graphical models: three examples

Research code for joint estimation of regression coefficients and residual precision networks across ordered groups, with inference for adjacent-group regression changes. Each saved result describes **one dataset or one data split**, not a Monte Carlo estimate or a reproduction of a manuscript aggregate table.

| Example | Purpose | Entry point |
| --- | --- | --- |
| [Small K=10 estimation](estimation_example/README.md) | Manuscript Simulation 1 activity-block DGP at reduced dimensions; recovery of `B` and `Omega` | `estimation_example/run_example.R` |
| [K=5 testing](#k5-adjacent-change-testing) | BIC and StARS tuning, global row tests, and entrywise tests | `run_example.R` |
| [MOMS-PI real data](real_data/momspi/README.md) | Four-visit Fused fit and held-out scoring on one processed split | `real_data/momspi/run_example.R` |

To fit your own grouped data, use [run_custom_data.R](run_custom_data.R). The three example runners above keep their saved study settings; the custom runner reads matrices you supply and never calls a DGP.

The K=10 tuning selected lambda **3** and gamma **0.3**, the same values used in the earlier fixed-settings pilot. The manuscript uses 20 StARS subsamples, so the 10-subsample result does not establish what 20 subsamples would select. The [K=10 example README](estimation_example/README.md) states the design and protocol differences from the manuscript's 30-replicate study.

## Requirements and installation

R 4.3 and `Matrix`, `foreach`, `grpreg`, `glmnet`, `glasso`, `huge`, and `MASS` are required for fitting. The K=5 run's exact versions are in [package_versions.csv](example_results/package_versions.csv). Install these packages into your R library, then run:

```bash
Rscript -e 'install.packages(c("Matrix","foreach","grpreg","glmnet","glasso","huge","MASS"))'
```

## Usage

To display the saved examples:

```bash
Rscript estimation_example/run_example.R
Rscript run_example.R
Rscript real_data/momspi/run_example.R
```

These commands display saved CSVs without fitting. Full fitting can take hours. Scripts resolve paths relative to their own location. Fixed seeds control data and subsamples; package binaries are not pinned, so numerical results may vary slightly by environment.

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

## K=5 adjacent-change testing

The testing example generates an alternative and a null dataset with `K=5`, `p=30`, `q=60`, and `n=100` per group. Groups 1–3 share baseline regression matrix `B`; groups 4–5 use `B+D`. The tested contrast is group 4 minus group 3. The residual precision matrix is shared across all groups, so this example does not test network-change detection. The alternative and null seeds are `2027101101` and `2027101201`.

The baseline has 144 nonzero coefficients of magnitude 0.6. Each entry of `D` independently takes `−0.6`, `0`, or `0.6` with probabilities `0.025`, `0.95`, and `0.025`; the null has `D=0`. The common precision matrix has 45 signed edges of magnitude 0.18 and maximum degree two. Standard normal predictors and Gaussian residuals with covariance `Omega^-1` generate responses.

```bash
Rscript run_example.R                 # display committed tables
Rscript run_example.R --run           # resume missing local stages
Rscript run_example.R --recompute     # regenerate all stages
Rscript check_reproduction.R         # compare regenerated and committed CSVs
Rscript tests/test_fdr_threshold.R   # focused threshold checks
```

BIC compares lambda multipliers `{2.5,3,4,5}`. StARS compares gamma multipliers `{0.3,0.4,0.5}` using 10 paired subsamples of 80 observations per group. The same row indices are used for every gamma candidate in a subsample. StARS uses final Stage 2 union precision support and a running-maximum instability cutoff of 0.05. The selected multipliers are lambda **2.5** and gamma **0.4**; see [selected tuning](example_results/selected_tuning.csv) and [fit diagnostics](example_results/stars_fit_detail.csv). Multipliers scale penalties by `sqrt(log(p)/n)` and `sqrt(log(q)/n)`. Full recomputation runs 30 StARS fits and can take over an hour on one CPU.

The global row test uses nominal level 0.05. The simultaneous entrywise test targets FDR 0.20; its formal fallback makes no rejections when the estimated-FDP condition is never met below the cap.

| Saved dataset | Row-test result | Formal entrywise result | Observed entrywise FDP |
| --- | ---: | ---: | ---: |
| Alternative | 23/30 changed rows rejected (0.767) | 86/104 changed entries found (0.827); 103 total rejections | 17/103 (0.165) |
| Null | 2/30 rows rejected (0.067) | 0 rejections | 0 |

These are encouraging results for a worked example: the alternative has substantial detection and its observed FDP is below 0.20. The null has two row rejections and no formal entrywise discoveries. Its two statistics above the testing cap are recorded as **exploratory cap hits**, not FDR-controlled discoveries. One dataset per condition cannot establish average power, row-test size, or FDR control. The [summary](example_results/full_testing_summary.csv), [alternative metrics](example_results/test_alternative_rep_001_metrics.csv), [null metrics](example_results/test_null_rep_001_metrics.csv), and tuning traces are saved in `example_results/`. Generated RDS checkpoints are ignored under `results/`.

The estimator components are in `vendor/`; `method.R` and `pipeline.R` assemble tuning, estimation, and inference. This wrapper uses 10 StARS subsamples; the archived simulation used 20. Selected lambda 2.5 lies outside the manuscript's `{3,4,5}` grid. This is an executable method example, not an aggregate manuscript reproduction.

## Repository layout and provenance

| Path | Contents |
| --- | --- |
| `estimation_example/` | K=10 generator, independent calibration, final fit, metrics |
| `real_data/momspi/` | Processed split, source scripts, fixed-settings fit, held-out scoring |
| `dgp.R`, `method.R`, `pipeline.R` | K=5 generator and shared method code |
| `run_custom_data.R` | Fit and optional adjacent-change tests on user-supplied matrices |
| `vendor/` | Estimation and inference components from the research archive |
| `example_results/` | Committed K=5 tuning and result CSVs |
| `results/` | Generated checkpoints, ignored by Git |

The K=10 calibration completed with lambda **3** and gamma **0.3**. Its [tuning diagnostics](estimation_example/example_results/stars_comparison.csv) and [recovery metrics](estimation_example/example_results/recovery_metrics.csv) are saved with the example. The K=5 saved tables matched a local recomputation, the K=10 Slurm job completed successfully, and the MOMS-PI fixed-settings refit matched the archived split-1 metrics. All three saved-result commands and the FDR threshold check ran successfully from a clean copy containing only the files Git would include.

The MOMS-PI example starts from processed matrices derived from the publicly available [HMP2Data Bioconductor package](https://bioconductor.org/packages/HMP2Data/), which lists an Artistic-2.0 license. It does not redo OTU selection or variance-stabilizing transformation. Its [README](real_data/momspi/README.md) documents the archived JMMLE comparison and source checksums. No subject identifiers are present in the saved processed matrices.
