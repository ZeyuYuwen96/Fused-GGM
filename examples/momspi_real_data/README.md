# MOMS-PI: one fixed split

This is an illustrative real-data run using split 1 from the November 29 MOMS-PI analysis. It uses four visits, 30 predictors, 90 VST-transformed OTU responses, and the saved subject-level split seed `20271013`. It reproduces the Fused fit and held-out score for this split with fixed settings. The JMMLE score is evaluated from the archived split-1 fit included in `data/`.

## Run

From the repository root, with the R packages listed in the root README installed:

```bash
Rscript examples/momspi_real_data/run_example.R
Rscript examples/momspi_real_data/run_example.R --recompute
```

The first command prints the archived split-1 metric table. The second refits Fused Stage 1 and Stage 2, scores both methods on the same held-out observations, checks the metrics against the archived split-1 row, and prints the recomputed table. It writes its fit and CSV to the ignored `examples/momspi_real_data/results/` folder. The recomputation can take substantial time on one CPU.

## Data

`data/processed_split_01.rds` contains the four visit-specific training and test predictor matrices, VST response matrices, graphical grouping information, and feature names. It contains no subject identifiers. Training sizes are 178, 162, 146, and 136; test sizes are 47, 38, 36, and 29. The response transformation was fitted on training observations and then applied to the test observations. `data/archived_jmmle_split_01.rds` contains only the archived JMMLE coefficient and precision estimates and its convergence diagnostics.

The underlying MOMS-PI data are publicly available through [HMP2Data on Bioconductor](https://bioconductor.org/packages/HMP2Data/) (package license: Artistic-2.0). The matrices were extracted from the November archive's saved split-1 input and DESeq2 VST objects by `make_processed_data.R`; the archived JMMLE file contains estimates produced by the analysis. `data/source_checksums.csv` records the input checksums. The source scripts in `src/` are copies of the executed November model and scoring code. The example starts from processed matrices and does not repeat OTU selection or VST fitting.

## Fixed settings and result

Fused uses lambda multiplier 8, gamma multiplier 0.8, `rho1=2`, `rho2=1`, and fusion multiplier 0.01 in Stage 1. Stage 2 uses a union Theta support threshold 0.005, `rho_omega=0.36`, and `xi_n=0.15`. Coefficient and precision densities use absolute threshold 0.001. These are fixed settings for this demonstration; no BIC or StARS search runs here. Lambda 8 came from the archived split-1 BIC. Gamma 0.8 was held fixed after an incomplete StARS grid, so it is not a completed StARS selection.

| Split 1 held-out metric | Fused | JMMLE |
| --- | ---: | ---: |
| RMSSPE | 19.017 | 20.808 |
| B density (%) | 1.18 | 5.63 |
| Omega density (%) | 9.98 | 9.75 |

These values are similar in direction to the manuscript's 30-split comparison but are **one split**, not the reported means or SDs. The exact archived row is in `example_results/archived_split_01.csv`.

The archived JMMLE estimate is scored here but not refitted. The original 30-split MOMS-PI analysis and its code are documented in the November reproducibility archive; this example is a compact walkthrough of the Fused run.
