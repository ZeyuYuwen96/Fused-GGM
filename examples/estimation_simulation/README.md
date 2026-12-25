# Small K=10 estimation example

This example uses the manuscript's **Simulation 1 activity-block DGP** with ten ordered groups, reduced dimensions `p=20`, `q=30`, and `n=100` observations per group. It estimates group-specific regression matrices `B` and residual precision matrices `Omega`, then compares them with their known simulated values. The manuscript evaluates `(p,q,n)=(30,60,100)` and `(60,30,100)` over 30 Monte Carlo replicates. The saved metrics here describe **one evaluation dataset**, not a manuscript setting or a replicate average.

## Data generation

The [generator](dgp.R) follows the manuscript's support and signal construction. It selects `floor(0.08*p*q)=48` regression positions uniformly without replacement and `floor(0.75*q)=22` undirected precision edges with maximum degree two. Among the selected positions and edges, approximately 40% are active in all ten groups, 30% in one randomly placed contiguous 6–8 group interval, and 30% in one randomly placed contiguous 3–5 group interval. The interval length is sampled uniformly from its range, and the starting group is sampled uniformly from valid starts. Active regression coefficients have magnitude 0.6 with random fixed signs; active symmetric precision edges have magnitude 0.18 with random fixed signs and unit diagonal. The generator checks positive definiteness and the E3 margin. Predictor rows are independent `N_p(0,I_p)` draws; Gaussian residuals have covariance `Omega_k^-1`; responses are `Y_k=X_k B_k+E_k`.

Calibration uses seed `2027103201`; evaluation uses the **independent** seed `2027103101`. Both use the same generator and dimensions. The manuscript regenerates support, graph, predictors, and errors in each of 30 replicates and tunes within each replicate. This compact example uses one separate calibration dataset and one evaluation dataset, so it does not reproduce that Monte Carlo protocol.

## Tune and fit

BIC compares lambda multipliers **3, 4, 5** on the calibration dataset, with ordinary least squares refitting on selected supports. With the selected lambda, StARS compares gamma multipliers **0.3, 0.4, 0.5** on 10 paired subsamples of 80 observations per group. Every gamma candidate sees the same rows for a given subsample. Instability is calculated from the final Stage 2 union precision support. A running maximum of instability must be at most 0.05; the smallest qualifying gamma is selected. The full-data fit then uses those choices on the independent evaluation dataset. The multipliers scale penalties by `sqrt(log(p)/n)` and `sqrt(log(q)/n)`. The manuscript uses 20 StARS subsamples; the 10-subsample choice here keeps the example manageable and is not evidence that 20 subsamples would select the same gamma.

Run BIC, the 30 StARS fits, the StARS summary, and the final fit from the repository root with the commands below. Calibration checkpoints are written under `examples/estimation_simulation/results/calibration/`. The local `results/` directory is ignored by Git. The saved CSVs can be displayed with:

```bash
Rscript examples/estimation_simulation/run_example.R
```

To recalibrate, use `Rscript examples/estimation_simulation/calibrate.R lambda`, then `Rscript examples/estimation_simulation/calibrate.R stars-fit ID` for each ID from 1 to 10, then `Rscript examples/estimation_simulation/calibrate.R stars-summary`, and finally `Rscript examples/estimation_simulation/run_example.R --calibrated`. To refit using the committed selected tuning without recalibrating, use `Rscript examples/estimation_simulation/run_example.R --recompute`. This writes `examples/estimation_simulation/results/recomputed_recovery_metrics.csv`, checks it against the committed `example_results/recovery_metrics.csv`, and leaves the reference unchanged. A mismatch stops with the recomputed file available for inspection.

## Selected tuning and observed recovery

BIC selected lambda multiplier **3** from `{3,4,5}`; the [full trace](example_results/lambda_trace.csv) records all three fits. Every gamma candidate passed the 0.05 StARS cutoff. The selected multiplier is **0.3**, the smallest passing candidate. At gamma 0.3, instability was **0.01366** with a mean of **7.7** selected union edges across subsamples. Gamma 0.5 selected no union edges and had zero instability; that zero reflects an empty estimated network, not evidence of perfect recovery. See the [StARS comparison](example_results/stars_comparison.csv) and [per-fit diagnostics](example_results/stars_fit_detail.csv).

The output reports group-averaged TPR, TNR, false discovery proportion (FDP), Matthews correlation coefficient (MCC), F1, and relative Frobenius error (RF). A coefficient is counted as nonzero when its absolute value exceeds 0.001. Precision metrics use unique off-diagonal edges only. RF is `||estimate − truth||_F / ||truth||_F`, computed per group and then averaged. Tuning multipliers are included in the result table.

The [saved recovery metrics](example_results/recovery_metrics.csv) come from the final evaluation fit with selected lambda **3** and gamma **0.3**. B has TPR **0.9933**, FDP **0.0979**, F1 **0.9447**, and RF **0.4714**. Omega has TPR **0.6242**, FDP **0.0744**, F1 **0.7418**, and RF **0.1750**. The independently calibrated choices happen to match the earlier fixed-penalty pilot, so its recovery numbers are unchanged.

The [shared method implementation](../../method.R) requires Stage 1 and Stage 2 convergence for the final fit. The calibration diagnostics report each fit's status, iteration counts, update sizes, constraint residuals, and selected precision-edge count. One evaluation dataset cannot measure mean recovery or selection uncertainty.
