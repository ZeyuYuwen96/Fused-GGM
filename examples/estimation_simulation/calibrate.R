#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly=TRUE)
if (length(args)<1L || !(args[1L] %in% c("lambda","stars-fit","stars-summary")))
  stop("Usage: Rscript examples/estimation_simulation/calibrate.R lambda|stars-fit ID|stars-summary")
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE)[1L])
here <- dirname(normalizePath(script))
root <- dirname(dirname(here))
out <- file.path(here,"results","calibration")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(here,"dgp.R"))
source(file.path(root,"method.R"))
load_method(root)
d <- make_block_k10(2027103201L,20L,30L,100L)
check_block_k10(d)
gamma_grid <- c(.3,.4,.5)
nsamples <- 10L
subsample_n <- 80L

if (args[1L]=="lambda") {
  tab <- lambda_bic(d,c(3,4,5))
  write.csv(tab,file.path(out,"lambda_trace.csv"),row.names=FALSE)
  choice <- tab[which.min(tab$BIC),,drop=FALSE]
  write.csv(choice,file.path(out,"selected_lambda.csv"),row.names=FALSE)
  print(tab,row.names=FALSE)
  cat("Selected lambda multiplier",choice$lambda_factor,"\n")
} else if (args[1L]=="stars-fit") {
  if (length(args)!=2L) stop("stars-fit needs subsample ID 1..10")
  id <- as.integer(args[2L])
  if (is.na(id) || !(id %in% seq_len(nsamples))) stop("Invalid subsample ID")
  lambda <- read.csv(file.path(out,"selected_lambda.csv"))$lambda_factor
  stopifnot(length(lambda)==1L,is.finite(lambda))
  set.seed(2027103300L+id)
  rows <- lapply(seq_len(d$K),function(k) sample.int(d$n,subsample_n))
  saveRDS(rows,file.path(out,sprintf("subsample_%02d_rows.rds",id)))
  sub <- d
  sub$n <- subsample_n
  sub$X_list <- lapply(seq_len(d$K),function(k) d$X_list[[k]][rows[[k]],,drop=FALSE])
  sub$Y_list <- lapply(seq_len(d$K),function(k) d$Y_list[[k]][rows[[k]],,drop=FALSE])
  sub$Y_indices <- lapply(seq_len(d$K),function(k) rep(k,subsample_n))
  for (gamma in gamma_grid) {
    fit <- tryCatch(fit_fused(sub,lambda,gamma,require_convergence=FALSE),
                    error=function(e) list(status="error",message=conditionMessage(e)))
    saveRDS(list(id=id,lambda_factor=lambda,gamma_factor=gamma,
                 status=fit$status,stage1_iter=fit$stage1_iter,
                 stage1_stopped_for=fit$stage1_stopped_for,
                 stage1_diffB=fit$stage1_diffB,
                 stage1_diffTheta=fit$stage1_diffTheta,
                 stage1_B_a_inf=fit$stage1_B_a_inf,
                 stage1_DB_b_inf=fit$stage1_DB_b_inf,
                 stage2_iter=fit$stage2_iter,
                 union_edges=fit$union_edges,message=fit$message),
            file.path(out,sprintf("subsample_%02d_gamma_%02d.rds",id,round(100*gamma))))
    cat("Subsample",id,"gamma",gamma,fit$status,"\n")
  }
} else {
  lambda <- read.csv(file.path(out,"selected_lambda.csv"))$lambda_factor
  paths <- unlist(lapply(seq_len(nsamples),function(id)
    file.path(out,sprintf("subsample_%02d_gamma_%02d.rds",id,round(100*gamma_grid)))))
  if (!all(file.exists(paths))) stop("Missing subsample fits")
  z <- lapply(paths,readRDS)
  detail <- do.call(rbind,lapply(z,function(x) data.frame(
    subsample=x$id,gamma_factor=x$gamma_factor,status=x$status,
    stage1_iter=if(is.null(x$stage1_iter)) NA_integer_ else x$stage1_iter,
    stage1_stopped_for=if(is.null(x$stage1_stopped_for)) NA_character_ else x$stage1_stopped_for,
    stage1_diffB=if(is.null(x$stage1_diffB)) NA_real_ else x$stage1_diffB,
    stage1_diffTheta=if(is.null(x$stage1_diffTheta)) NA_real_ else x$stage1_diffTheta,
    stage1_B_a_inf=if(is.null(x$stage1_B_a_inf)) NA_real_ else x$stage1_B_a_inf,
    stage1_DB_b_inf=if(is.null(x$stage1_DB_b_inf)) NA_real_ else x$stage1_DB_b_inf,
    stage2_iter=if(is.null(x$stage2_iter)) NA_integer_ else x$stage2_iter,
    union_edges=if(is.null(x$union_edges)) NA_integer_ else sum(x$union_edges))))
  write.csv(detail,file.path(out,"stars_fit_detail.csv"),row.names=FALSE)
  tab <- do.call(rbind,lapply(gamma_grid,function(g) {
    zz <- z[vapply(z,function(x) x$gamma_factor==g,logical(1L))]
    complete <- vapply(zz,function(x) identical(x$status,"complete"),logical(1L))
    instability <- NA_real_; mean_edges <- NA_real_
    if (all(complete)) {
      edge_matrix <- do.call(cbind,lapply(zz,function(x) x$union_edges))
      pi <- rowMeans(edge_matrix)
      instability <- mean(2*pi*(1-pi))
      mean_edges <- mean(colSums(edge_matrix))
    }
    data.frame(gamma_factor=g,complete_fits=sum(complete),
               instability=instability,mean_union_edges=mean_edges)
  }))
  tab <- tab[order(tab$gamma_factor,decreasing=TRUE),]
  if (any(!is.finite(tab$instability))) stop("Incomplete StARS grid; see stars_fit_detail.csv")
  tab$running_max <- cummax(tab$instability)
  tab$acceptable <- tab$running_max<=.05
  write.csv(tab,file.path(out,"stars_comparison.csv"),row.names=FALSE)
  print(tab,row.names=FALSE)
  if (!any(tab$acceptable)) stop("No gamma passes StARS cutoff")
  choice <- min(tab$gamma_factor[tab$acceptable])
  write.csv(data.frame(lambda_factor=lambda,gamma_factor=choice,
    stars_threshold=.05,nsamples=nsamples,subsample_size=subsample_n),
    file.path(out,"selected_tuning.csv"),row.names=FALSE)
  cat("Selected gamma multiplier",choice,"\n")
}
