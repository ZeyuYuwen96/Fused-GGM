#!/usr/bin/env Rscript
# Archive preparation helper. The distributed example already includes its output.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 4L)
  stop("Usage: Rscript make_processed_data.R DATA_RDS VST_RDS JMMLE_RDS PER_SPLIT_CSV")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- dirname(normalizePath(script))
old <- readRDS(args[1L])
vst <- readRDS(args[2L])
jmmle <- readRDS(args[3L])
tab <- read.csv(args[4L])
stopifnot(old$p == 30L, old$q == 90L, old$K == 4L,
          identical(old$split_info$train_idx, vst$train_idx),
          identical(old$split_info$test_idx, vst$test_idx),
          identical(old$split_info$train_subjects, vst$train_subjects),
          identical(old$split_info$test_subjects, vst$test_subjects),
          nrow(tab[tab$split == 1L, ]) == 1L,
          jmmle$split == 1L, jmmle$method == "jmmle")
strip_ids <- function(x) lapply(x, function(m) {
  dimnames(m) <- NULL
  m
})
processed <- list(
  split=1L, split_seed=20271013L, transform="DESeq2 VST",
  X_train=strip_ids(old$Xtr), X_test=strip_ids(old$Xte),
  Y_train=strip_ids(vst$Ytr), Y_test=strip_ids(vst$Yte),
  Theta_groups=old$Theta_groups, Y_indices=old$Y_indices,
  predictor_features=old$predictor_features,
  response_features=old$response_features)
stopifnot(all(vapply(seq_len(4L), function(k)
  nrow(processed$X_train[[k]]) == nrow(processed$Y_train[[k]]) &&
  nrow(processed$X_test[[k]]) == nrow(processed$Y_test[[k]]) &&
  ncol(processed$X_train[[k]]) == 30L &&
  ncol(processed$Y_train[[k]]) == 90L, logical(1L))))
saveRDS(processed, file.path(root, "data", "processed_split_01.rds"), version=3L)
saveRDS(list(B=jmmle$B, Omega=jmmle$Omega,
             diagnostics=jmmle$diagnostics),
        file.path(root, "data", "archived_jmmle_split_01.rds"), version=3L)
write.csv(tab[tab$split == 1L, , drop=FALSE],
          file.path(root, "example_results", "archived_split_01.csv"),
          row.names=FALSE)
write.csv(data.frame(file=basename(args), md5=unname(tools::md5sum(args))),
          file.path(root, "data", "source_checksums.csv"), row.names=FALSE)
cat("Saved processed split 1 and archived JMMLE reference.\n")
