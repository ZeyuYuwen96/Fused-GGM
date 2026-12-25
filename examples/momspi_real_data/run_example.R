#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)>1L || (length(args)==1L && args[1L]!="--recompute"))
  stop("Usage: Rscript examples/momspi_real_data/run_example.R [--recompute]")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
root <- dirname(normalizePath(script))
expected <- read.csv(file.path(root, "example_results", "archived_split_01.csv"))
print_metric_table <- function(fused_rmsspe,jmmle_rmsspe,
                               fused_B_density,jmmle_B_density,
                               fused_Omega_density,jmmle_Omega_density) {
  tab <- data.frame(
    Metric=c("RMSSPE", "B density (%)", "Omega density (%)"),
    Fused=c(sprintf("%.3f",fused_rmsspe),
            sprintf("%.2f",100*fused_B_density),
            sprintf("%.2f",100*fused_Omega_density)),
    JMMLE=c(sprintf("%.3f",jmmle_rmsspe),
            sprintf("%.2f",100*jmmle_B_density),
            sprintf("%.2f",100*jmmle_Omega_density)))
  print(tab,row.names=FALSE,right=TRUE)
}
if (!length(args)) {
  cat("Archived MOMS-PI split 1 held-out metrics:\n")
  print_metric_table(expected$new_rmsspe,expected$JMMLE_rmsspe,
                     expected$B_nonzero_001,expected$JMMLE_B_nonzero_001,
                     expected$new_Omega_nonzero_001,
                     expected$JMMLE_Omega_nonzero_001)
  quit(save="no", status=0L)
}

suppressPackageStartupMessages({
  library(Matrix); library(foreach); library(glasso); library(glmnet)
  library(grpreg); library(huge); library(MASS)
})
foreach::registerDoSEQ()
source(file.path(root, "src", "stage1.R"))
source(file.path(root, "src", "stage2_diffomega.R"))
source(file.path(root, "src", "score_momspi.R"))
d <- readRDS(file.path(root, "data", "processed_split_01.rds"))
jmmle <- readRDS(file.path(root, "data", "archived_jmmle_split_01.rds"))
stopifnot(d$split==1L,d$split_seed==20271013L,length(d$X_train)==4L,
          length(d$Y_train)==4L)
n <- vapply(d$X_train,nrow,integer(1L))
nmean <- mean(n)
p <- ncol(d$X_train[[1L]]); q <- ncol(d$Y_train[[1L]])
stopifnot(p==30L,q==90L,identical(n,c(178L,162L,146L,136L)))
lambda_factor <- 8
gamma_factor <- .8
cat("Fitting Fused with fixed lambda",lambda_factor,
    "and gamma",gamma_factor,"on MOMS-PI split 1\n")
s1 <- fit_stage1_beta_theta(
  X_list=d$X_train,Y_list=d$Y_train,
  Theta_groups=d$Theta_groups,Y_indices=d$Y_indices,
  l1LS_Main=l1LS_Main,JSEM=JSEM,
  lambda_init=lambda_factor*sqrt(log(p)/n),
  gamma=gamma_factor*sqrt(log(q)/nmean),
  rho1=2,rho2=1,
  lambdan=lambda_factor*sqrt(log(p)/n),
  zetan=.01*sqrt(log(p)/nmean),
  maxit_B=150L,theta_start_iter=5L,tol=1e-5,verbose=FALSE)
if (!identical(s1$stopped_for,"diff_B") || !is.finite(s1$diff_B) ||
    s1$diff_B>=1e-5)
  stop("Stage 1 did not meet its coefficient tolerance: ",s1$stopped_for)
support <- build_supports_from_theta(s1$Theta_array,eps=.005,use_union=TRUE)
s2 <- fit_stage2_omega(s1$S_list,support$Ahat_list,
  rho_omega=.36,xi_n=.15,eta1=2,eta2=2,eta3=2,
  maxit_out=1000L,tol_out=1e-4,verbose=FALSE,require_pd=TRUE)
terminal <- tail(s2$history,1L)
if (!isTRUE(s2$converged) || terminal$maxDiffOmega>=1e-4)
  stop("Stage 2 did not meet its precision tolerance")
fused_score <- score_momspi(s1$B_array,s2$Omega_list,d$X_test,d$Y_test)
jmmle_score <- score_momspi(jmmle$B,jmmle$Omega,d$X_test,d$Y_test)
omega_density <- mean(vapply(s2$Omega_list,function(O)
  mean(abs(O[upper.tri(O)])>1e-3),numeric(1L)))
jmmle_omega_density <- mean(vapply(jmmle$Omega,function(O)
  mean(abs(O[upper.tri(O)])>1e-3),numeric(1L)))
result <- data.frame(split=1L,split_seed=d$split_seed,
  fused_rmsspe=fused_score$rmsspe,jmmle_rmsspe=jmmle_score$rmsspe,
  fused_B_nonzero_001=mean(abs(s1$B_array)>1e-3),
  jmmle_B_nonzero_001=mean(abs(jmmle$B)>1e-3),
  fused_Omega_nonzero_001=omega_density,
  jmmle_Omega_nonzero_001=jmmle_omega_density,
  stage1_iterations=s1$iterations,stage1_stop=s1$stopped_for,
  stage1_diffB=s1$diff_B,stage1_diffTheta=s1$diff_Theta,
  stage1_B_a_inf=s1$B_a_inf,stage1_DB_b_inf=s1$DB_b_inf,
  stage2_iterations=terminal$iter,stage2_diffOmega=terminal$maxDiffOmega)
dir.create(file.path(root,"results"),showWarnings=FALSE)
saveRDS(list(summary=result,B=s1$B_array,Theta=s1$Theta_array,
             Omega=s2$Omega_list),file.path(root,"results","fused_fit.rds"))
write.csv(result,file.path(root,"results","split_01_summary.csv"),row.names=FALSE)
cat("Recomputed MOMS-PI split 1 held-out metrics:\n")
print_metric_table(result$fused_rmsspe,result$jmmle_rmsspe,
                   result$fused_B_nonzero_001,result$jmmle_B_nonzero_001,
                   result$fused_Omega_nonzero_001,
                   result$jmmle_Omega_nonzero_001)
for (pair in list(c("fused_rmsspe","new_rmsspe"),
                  c("jmmle_rmsspe","JMMLE_rmsspe"),
                  c("fused_B_nonzero_001","B_nonzero_001"),
                  c("jmmle_B_nonzero_001","JMMLE_B_nonzero_001"),
                  c("fused_Omega_nonzero_001","new_Omega_nonzero_001"),
                  c("jmmle_Omega_nonzero_001","JMMLE_Omega_nonzero_001"))) {
  a <- result[[pair[1L]]]; b <- expected[[pair[2L]]]
  if (!isTRUE(all.equal(a,b,tolerance=1e-4)))
    stop("Recomputed ",pair[1L]," differs from archived split 1: ",a," vs ",b)
}
cat("Split 1 metrics match the archived November results.\n")
