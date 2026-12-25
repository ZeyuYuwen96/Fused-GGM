#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1L || (length(args)==1L && !(args[1L] %in% c("--recompute", "--calibrated"))))
  stop("Usage: Rscript examples/estimation_simulation/run_example.R [--recompute|--calibrated]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
here <- dirname(normalizePath(script))
root <- dirname(dirname(here))
saved <- file.path(here,"example_results","recovery_metrics.csv")
if (!length(args)) {
  if (!file.exists(saved)) stop("Missing saved metrics; run --recompute")
  print(read.csv(saved),row.names=FALSE)
  quit(save="no",status=0L)
}
source(file.path(here,"dgp.R"))
source(file.path(root,"method.R"))
load_method(root)
d <- make_block_k10(2027103101L,20L,30L,100L)
check_block_k10(d)
tuning_path <- if (identical(args,"--calibrated"))
  file.path(here,"results","calibration","selected_tuning.csv") else
  file.path(here,"example_results","selected_tuning.csv")
if (!file.exists(tuning_path))
  stop("Missing K=10 selected tuning; run independent calibration first")
tuning <- read.csv(tuning_path)
stopifnot(nrow(tuning)==1L,is.finite(tuning$lambda_factor),
          is.finite(tuning$gamma_factor))
fit <- fit_fused(d,lambda_factor=tuning$lambda_factor,
                 gamma_factor=tuning$gamma_factor)

score_component <- function(est,truth,upper=FALSE) {
  K <- dim(truth)[3L]
  rows <- lapply(seq_len(K),function(k) {
    E <- est[,,k]; T <- truth[,,k]
    if (upper) {
      take <- upper.tri(E)
      e <- E[take]; t <- T[take]
    } else {
      e <- as.vector(E); t <- as.vector(T)
    }
    pred <- abs(e)>1e-3; actual <- abs(t)>1e-3
    TP <- as.double(sum(pred & actual)); TN <- as.double(sum(!pred & !actual))
    FP <- as.double(sum(pred & !actual)); FN <- as.double(sum(!pred & actual))
    denom <- (TP+FP)*(TP+FN)*(TN+FP)*(TN+FN)
    c(TPR=if(TP+FN) TP/(TP+FN) else NA_real_,
      TNR=if(TN+FP) TN/(TN+FP) else NA_real_,
      FDP=if(TP+FP) FP/(TP+FP) else 0,
      MCC=if(denom) (TP*TN-FP*FN)/sqrt(denom) else NA_real_,
      F1=if(2*TP+FP+FN) 2*TP/(2*TP+FP+FN) else 0,
      RF=norm(E-T,"F")/norm(T,"F"))
  })
  rowMeans(do.call(cbind,rows),na.rm=TRUE)
}
metrics <- rbind(score_component(fit$B,d$B_true),
                 score_component(fit$Omega,d$Omega_true,upper=TRUE))
result <- data.frame(component=c("B","Omega"),
  lambda_factor=tuning$lambda_factor,gamma_factor=tuning$gamma_factor,
  round(metrics,4),
  row.names=NULL,check.names=FALSE)
dir.create(file.path(here,"results"),showWarnings=FALSE)
output_csv <- if (identical(args,"--calibrated"))
  file.path(here,"results","calibrated_recovery_metrics.csv") else
  file.path(here,"results","recomputed_recovery_metrics.csv")
write.csv(result,output_csv,row.names=FALSE)
saveRDS(list(data=d,fit=fit,metrics=result),
  file.path(here,"results",if (identical(args,"--calibrated"))
    "calibrated_fit.rds" else "fit.rds"))
if (identical(args,"--recompute")) {
  if (!file.exists(saved)) stop("Missing committed reference metrics: ",saved)
  reference <- read.csv(saved,check.names=FALSE)
  comparison <- all.equal(result,reference,tolerance=1e-4)
  if (!isTRUE(comparison))
    stop("Recomputed K=10 metrics differ from the committed reference; inspect ",
         output_csv,". Differences: ",paste(comparison,collapse="; "))
  cat("Recomputed metrics match the committed reference.\n")
}
cat("Fused Stage 1 iterations:",fit$stage1_iter,
    "; Stage 2 iterations:",fit$stage2_iter,"\n")
print(result,row.names=FALSE)
