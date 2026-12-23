#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
resume <- length(args)>0L && tail(args,1L)=="--resume"
if (resume) args <- head(args,-1L)
usage <- paste(
  "Usage: Rscript run_custom_data.R INPUT.rds OUTPUT_DIR LAMBDA_FACTOR GAMMA_FACTOR",
  "[--contrast FROM TO] [--resume]")
if (!(length(args) %in% c(4L,7L)) ||
    (length(args)==7L && args[5L]!="--contrast")) stop(usage)

input <- normalizePath(args[1L],mustWork=TRUE)
output <- args[2L]
if (!resume && dir.exists(output) && length(list.files(output,all.files=TRUE,no..=TRUE)))
  stop("OUTPUT_DIR must be empty: ",output)
if (resume && !file.exists(file.path(output,"fit.rds")))
  stop("--resume requires OUTPUT_DIR/fit.rds")
lambda_factor <- suppressWarnings(as.numeric(args[3L]))
gamma_factor <- suppressWarnings(as.numeric(args[4L]))
if (length(lambda_factor)!=1L || !is.finite(lambda_factor) || lambda_factor<=0 ||
    length(gamma_factor)!=1L || !is.finite(gamma_factor) || gamma_factor<=0)
  stop("LAMBDA_FACTOR and GAMMA_FACTOR must be positive finite numbers")

raw <- readRDS(input)
if (!is.list(raw) || !is.list(raw$X_list) || !is.list(raw$Y_list))
  stop("INPUT.rds must be a list with X_list and Y_list")
K <- length(raw$X_list)
if (K<2L || length(raw$Y_list)!=K) stop("Need at least two matched groups")
check_matrix <- function(x,name,k) {
  if (!is.matrix(x) || !is.numeric(x) || anyNA(x) || any(!is.finite(x)))
    stop(name,"[[",k,"]] must be a finite numeric matrix")
}
for (k in seq_len(K)) {
  check_matrix(raw$X_list[[k]],"X_list",k)
  check_matrix(raw$Y_list[[k]],"Y_list",k)
  if (nrow(raw$X_list[[k]])!=nrow(raw$Y_list[[k]]))
    stop("X and Y row counts differ in group ",k)
}
p <- ncol(raw$X_list[[1L]])
q <- ncol(raw$Y_list[[1L]])
n <- vapply(raw$X_list,nrow,integer(1L))
if (p<2L || q<2L || any(n<3L) ||
    any(vapply(raw$X_list,ncol,integer(1L))!=p) ||
    any(vapply(raw$Y_list,ncol,integer(1L))!=q))
  stop("All groups need the same p and q, with p,q >= 2 and n >= 3")

has_truth <- !is.null(raw$B_true) || !is.null(raw$Omega_true)
if (has_truth) {
  if (is.null(raw$B_true) || is.null(raw$Omega_true) ||
      !is.array(raw$B_true) || !is.array(raw$Omega_true) ||
      !identical(dim(raw$B_true),c(p,q,K)) ||
      !identical(dim(raw$Omega_true),c(q,q,K)) ||
      !is.numeric(raw$B_true) || !is.numeric(raw$Omega_true) ||
      any(!is.finite(raw$B_true)) || any(!is.finite(raw$Omega_true)))
    stop("Truth requires finite B_true[p,q,K] and Omega_true[q,q,K] arrays")
}
has_test <- !is.null(raw$X_test_list) || !is.null(raw$Y_test_list)
if (has_test) {
  if (!is.list(raw$X_test_list) || !is.list(raw$Y_test_list) ||
      length(raw$X_test_list)!=K || length(raw$Y_test_list)!=K)
    stop("Test data requires X_test_list and Y_test_list for every group")
  for (k in seq_len(K)) {
    check_matrix(raw$X_test_list[[k]],"X_test_list",k)
    check_matrix(raw$Y_test_list[[k]],"Y_test_list",k)
    if (nrow(raw$X_test_list[[k]])<1L ||
        nrow(raw$X_test_list[[k]])!=nrow(raw$Y_test_list[[k]]) ||
        ncol(raw$X_test_list[[k]])!=p || ncol(raw$Y_test_list[[k]])!=q)
      stop("Invalid held-out matrix dimensions in group ",k)
  }
} else if (!has_truth) {
  if (any(n<5L)) stop("Automatic held-out split needs at least 5 rows per group")
  set.seed(20261223L)
  raw$X_test_list <- raw$Y_test_list <- vector("list",K)
  for (k in seq_len(K)) {
    held <- sample.int(n[k],max(1L,floor(.2*n[k])))
    raw$X_test_list[[k]] <- raw$X_list[[k]][held,,drop=FALSE]
    raw$Y_test_list[[k]] <- raw$Y_list[[k]][held,,drop=FALSE]
    raw$X_list[[k]] <- raw$X_list[[k]][-held,,drop=FALSE]
    raw$Y_list[[k]] <- raw$Y_list[[k]][-held,,drop=FALSE]
  }
  n <- vapply(raw$X_list,nrow,integer(1L))
  has_test <- TRUE
  cat("No truth or test set supplied; held out 20% of rows in each group\n")
}

contrast <- NULL
if (length(args)==7L) {
  contrast <- suppressWarnings(as.integer(args[6L:7L]))
  if (anyNA(contrast) || contrast[1L]<1L || contrast[2L]!=contrast[1L]+1L ||
      contrast[2L]>K)
    stop("--contrast requires adjacent group numbers FROM TO within 1..K")
}

script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1L])
root <- dirname(normalizePath(script))
source(file.path(root,"method.R"))
load_method(root)
d <- list(K=K,p=p,q=q,n=n,X_list=raw$X_list,Y_list=raw$Y_list,
          Y_indices=lapply(seq_len(K),function(k) rep(k,n[k])))
signature_file <- tempfile(fileext=".rds")
saveRDS(list(X_list=d$X_list,Y_list=d$Y_list),signature_file,version=3L)
training_md5 <- unname(tools::md5sum(signature_file))
unlink(signature_file)
if (resume) {
  fit <- readRDS(file.path(output,"fit.rds"))
  if (!identical(dim(fit$B),c(p,q,K)) ||
      !identical(dim(fit$Omega),c(q,q,K)) ||
      !identical(fit$n,n) ||
      !identical(fit$training_md5,training_md5) ||
      !identical(fit$lambda_factor,lambda_factor) ||
      !identical(fit$gamma_factor,gamma_factor))
    stop("Saved fit does not match input dimensions, training rows, or multipliers")
} else {
  fit <- fit_fused(d,lambda_factor,gamma_factor)
}
dir.create(output,recursive=TRUE,showWarnings=FALSE)
if (!resume)
  saveRDS(list(B=fit$B,Omega=fit$Omega,lambda_factor=lambda_factor,
               gamma_factor=gamma_factor,n=n,training_md5=training_md5,
               stage1_iter=fit$stage1_iter,
               stage2_iter=fit$stage2_iter,seconds=fit$seconds),
          file.path(output,"fit.rds"))
write.csv(data.frame(group=seq_len(K),n=n,p=p,q=q,
                     B_density=vapply(seq_len(K),function(k)
                       mean(abs(fit$B[,,k])>1e-3),numeric(1L)),
                     Omega_density=vapply(seq_len(K),function(k) {
                       O <- fit$Omega[,,k]
                       mean(abs(O[upper.tri(O)])>1e-3)
                     },numeric(1L))),
          file.path(output,"fit_summary.csv"),row.names=FALSE)

if (has_truth) {
  score_component <- function(est,truth,upper=FALSE) {
    rows <- lapply(seq_len(K),function(k) {
      E <- est[,,k]; T <- truth[,,k]
      take <- if (upper) upper.tri(E) else matrix(TRUE,nrow(E),ncol(E))
      e <- E[take]; t <- T[take]
      pred <- abs(e)>1e-3; actual <- abs(t)>1e-3
      TP <- as.double(sum(pred & actual)); TN <- as.double(sum(!pred & !actual))
      FP <- as.double(sum(pred & !actual)); FN <- as.double(sum(!pred & actual))
      denom <- (TP+FP)*(TP+FN)*(TN+FP)*(TN+FN)
      data.frame(group=k,TPR=if(TP+FN) TP/(TP+FN) else NA_real_,
        TNR=if(TN+FP) TN/(TN+FP) else NA_real_,
        FDP=if(TP+FP) FP/(TP+FP) else 0,
        MCC=if(denom) (TP*TN-FP*FN)/sqrt(denom) else NA_real_,
        F1=if(2*TP+FP+FN) 2*TP/(2*TP+FP+FN) else 0,
        RF=if(norm(T,"F")>0) norm(E-T,"F")/norm(T,"F") else NA_real_)
    })
    do.call(rbind,rows)
  }
  b <- score_component(fit$B,raw$B_true)
  omega <- score_component(fit$Omega,raw$Omega_true,upper=TRUE)
  write.csv(rbind(data.frame(component="B",b),
                  data.frame(component="Omega",omega)),
            file.path(output,"recovery_metrics.csv"),row.names=FALSE)
}

if (has_test) {
  held <- do.call(rbind,lapply(seq_len(K),function(k) {
    X <- raw$X_test_list[[k]]; Y <- raw$Y_test_list[[k]]
    resid <- Y-X%*%fit$B[,,k]
    O <- fit$Omega[,,k]
    if (min(eigen((O+t(O))/2,symmetric=TRUE,only.values=TRUE)$values)<=0)
      stop("Fitted Omega is not positive definite in group ",k)
    weighted <- sum(diag((crossprod(resid)/nrow(X))%*%O))
    data.frame(group=as.character(k),n_test=nrow(X),
               rmsspe=sqrt(weighted),weighted_error=weighted,
               squared_error=sum(resid^2))
  }))
  pooled <- data.frame(group="all",n_test=sum(held$n_test),
                       rmsspe=sqrt(sum(held$weighted_error)),
                       weighted_error=sum(held$weighted_error),
                       squared_error=sum(held$squared_error))
  held <- rbind(held,pooled)
  held$rmse <- sqrt(held$squared_error/(q*held$n_test))
  held$weighted_error <- held$squared_error <- NULL
  write.csv(held,file.path(output,"heldout_metrics.csv"),row.names=FALSE)
}

if (!is.null(contrast)) {
  db <- debias_B_array(d$X_list,d$Y_list,fit$B,fit$Omega,
                       debias_method="zhang")
  from <- contrast[1L]; to <- contrast[2L]
  delta <- db$C_hat[,,to]-db$C_hat[,,from]
  G <- numeric(p)
  Z <- matrix(NA_real_,p,q)
  for (i in seq_len(p)) {
    V <- db$Sigma_y_list[[from]]*db$tau_list[[from]][i]/n[from]+
         db$Sigma_y_list[[to]]*db$tau_list[[to]][i]/n[to]
    V <- (V+t(V))/2
    if (any(!is.finite(V)) || any(diag(V)<=0))
      stop("Invalid inference covariance for predictor row ",i)
    G[i] <- as.numeric(delta[i,]%*%safe_solve(V)%*%delta[i,])
    Z[i,] <- delta[i,]/sqrt(diag(V))
  }
  if (any(!is.finite(G)) || any(!is.finite(Z)))
    stop("Non-finite inference statistic")
  fdr <- gaussian_fdr_threshold(Z,alpha=.20)
  write.csv(data.frame(predictor=seq_len(p),statistic=G,
                       p_value=pchisq(G,df=q,lower.tail=FALSE),
                       reject_005=G>=qchisq(.95,df=q)),
            file.path(output,"row_tests.csv"),row.names=FALSE)
  write.csv(data.frame(predictor=rep(seq_len(p),times=q),
                       response=rep(seq_len(q),each=p),
                       delta=as.vector(delta),z=as.vector(Z),
                       reject_fdr20=as.vector(fdr$rejected)),
            file.path(output,"entry_tests.csv"),row.names=FALSE)
  write.csv(data.frame(from=from,to=to,global_level=.05,entry_fdr=.20,
                       fdr_threshold=fdr$threshold,
                       fdr_qualified=fdr$qualified,
                       row_rejections=sum(G>=qchisq(.95,df=q)),
                       entry_rejections=sum(fdr$rejected)),
            file.path(output,"test_summary.csv"),row.names=FALSE)
}
cat("Saved fit",if (!is.null(contrast)) "and adjacent-change tests" else "",
    "to",normalizePath(output),"\n")
