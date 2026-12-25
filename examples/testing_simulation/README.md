# K=5 adjacent-change testing simulation

The testing example generates an alternative and a null dataset with `K=5`, `p=30`, `q=60`, and `n=100` per group. Groups 1–3 share baseline regression matrix `B`; groups 4–5 use `B+D`. The tested contrast is group 4 minus group 3. The residual precision matrix is shared across all groups, so this example does not test network-change detection. The alternative and null seeds are `2027101101` and `2027101201`.

The baseline has 144 nonzero coefficients of magnitude 0.6. Each entry of `D` independently takes `−0.6`, `0`, or `0.6` with probabilities `0.025`, `0.95`, and `0.025`; the null has `D=0`. The common precision matrix has 45 signed edges of magnitude 0.18 and maximum degree two. Standard normal predictors and Gaussian residuals with covariance `Omega^-1` generate responses.

```bash
Rscript examples/testing_simulation/run_example.R                 # display committed tables
Rscript examples/testing_simulation/run_example.R --run           # resume missing local stages
Rscript examples/testing_simulation/run_example.R --recompute     # regenerate all stages
Rscript examples/testing_simulation/check_reproduction.R         # compare regenerated and committed CSVs
Rscript tests/test_fdr_threshold.R   # focused threshold checks
```

BIC compares lambda multipliers `{2.5,3,4,5}`. StARS compares gamma multipliers `{0.3,0.4,0.5}` using 10 paired subsamples of 80 observations per group. The same row indices are used for every gamma candidate in a subsample. StARS uses final Stage 2 union precision support and a running-maximum instability cutoff of 0.05. The selected multipliers are lambda **2.5** and gamma **0.4**; see [selected tuning](example_results/selected_tuning.csv) and [fit diagnostics](example_results/stars_fit_detail.csv). Multipliers scale penalties by `sqrt(log(p)/n)` and `sqrt(log(q)/n)`. Full recomputation runs 30 StARS fits and can take over an hour on one CPU.

The global row test uses nominal level 0.05. The simultaneous entrywise test targets FDR 0.20; its formal fallback makes no rejections when the estimated-FDP condition is never met below the cap.

| Saved dataset | Row-test result | Formal entrywise result | Observed entrywise FDP |
| --- | ---: | ---: | ---: |
| Alternative | 23/30 changed rows rejected (0.767) | 86/104 changed entries found (0.827); 103 total rejections | 17/103 (0.165) |
| Null | 2/30 rows rejected (0.067) | 0 rejections | 0 |

These are encouraging results for a worked example: the alternative has substantial detection and its observed FDP is below 0.20. The null has two row rejections and no formal entrywise discoveries. Its two statistics above the testing cap are recorded as **exploratory cap hits**, not FDR-controlled discoveries. One dataset per condition cannot establish average power, row-test size, or FDR control. The [summary](example_results/full_testing_summary.csv), [alternative metrics](example_results/test_alternative_rep_001_metrics.csv), [null metrics](example_results/test_null_rep_001_metrics.csv), and tuning traces are saved in `example_results/`. Generated RDS checkpoints are ignored under `examples/testing_simulation/results/`.

The shared estimator components are in [vendor](../../vendor/) and [method.R](../../method.R); this example's [pipeline.R](pipeline.R) assembles tuning, estimation, and inference. This wrapper uses 10 StARS subsamples; the archived simulation used 20. Selected lambda 2.5 lies outside the manuscript's `{3,4,5}` grid. This is an executable method example, not an aggregate manuscript reproduction.

