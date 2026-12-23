#!/usr/bin/env Rscript
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- dirname(dirname(normalizePath(script)))
source(file.path(root, "vendor", "inference", "fdr_threshold.R"))

# A cap exceedance remains exploratory when the FDP inequality has no solution.
one_hit <- matrix(0, 10, 10)
one_hit[1, 1] <- 10
fit <- gaussian_fdr_threshold(one_hit, alpha=0.20)
stopifnot(!fit$qualified, is.infinite(fit$threshold),
          fit$exploratory_cap_hits == 1L, fit$n_rejected == 0L,
          fit$estimated_fdp == 0)

# When the inequality is feasible, report the formal discoveries.
many_hits <- matrix(10, 10, 10)
fit <- gaussian_fdr_threshold(many_hits, alpha=0.20)
stopifnot(fit$qualified, is.finite(fit$threshold),
          fit$n_rejected == 100L, fit$estimated_fdp <= 0.20)
cat("FDR threshold checks passed.\n")
