#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- dirname(normalizePath(script))
files <- c("lambda_trace.csv", "selected_lambda.csv", "stars_fit_detail.csv",
           "stars_comparison.csv", "selected_tuning.csv",
           "test_alternative_rep_001_metrics.csv", "test_null_rep_001_metrics.csv",
           "summary.csv", "full_testing_summary.csv")
for (name in files) {
  expected_path <- file.path(root, "example_results", name)
  actual_path <- file.path(root, "results", name)
  if (!file.exists(expected_path) || !file.exists(actual_path))
    stop("Missing comparison file: ", name)
  expected <- read.csv(expected_path, check.names=FALSE)
  actual <- read.csv(actual_path, check.names=FALSE)
  if (!identical(names(expected), names(actual)))
    stop("Column mismatch: ", name)
  if ("fit_seconds" %in% names(expected)) {
    expected$fit_seconds <- NULL
    actual$fit_seconds <- NULL
  }
  comparison <- all.equal(expected, actual, tolerance=1e-5,
                          check.attributes=FALSE)
  if (!isTRUE(comparison))
    stop("Mismatch in ", name, ": ", paste(comparison, collapse="; "))
  cat("Matched", name, "\n")
}
cat("All saved result tables match the recomputation.\n")
