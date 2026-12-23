score_momspi <- function(B, Omega, X, Y) {
  K <- length(X); q <- ncol(Y[[1L]])
  stopifnot(identical(dim(B),c(ncol(X[[1L]]),q,K)),length(Omega)==K)
  residuals <- lapply(seq_len(K),function(k) Y[[k]]-X[[k]]%*%B[,,k])
  rmse <- sqrt(sum(vapply(residuals,function(e) sum(e^2),0.0)) /
               (q*sum(vapply(X,nrow,integer(1L)))))
  weighted <- 0; loss <- 0; min_eigen <- numeric(K)
  for (k in seq_len(K)) {
    Om <- as.matrix(Omega[[k]])
    stopifnot(identical(dim(Om),c(q,q)),all(is.finite(Om)))
    Om <- (Om+t(Om))/2
    min_eigen[k] <- min(eigen(Om,symmetric=TRUE,only.values=TRUE)$values)
    if (!is.finite(min_eigen[k]) || min_eigen[k]<=0) stop("Non-PD Omega")
    S <- crossprod(residuals[[k]])/nrow(X[[k]])
    term <- sum(diag(S%*%Om))
    weighted <- weighted+term
    loss <- loss+term-as.numeric(determinant(Om,logarithm=TRUE)$modulus)
  }
  list(rmse=rmse,rmsspe=sqrt(weighted),gaussian_loss=loss,
       min_eigen=min_eigen)
}

momspi_densities <- function(B,B_ridge,Omega,threshold=0.005) {
  offdiag <- function(x) {
    x <- as.matrix(x)
    x <- (x+t(x))/2
    mean(abs(x[upper.tri(x)])>threshold)
  }
  list(B=mean(abs(B)>threshold),B_ridge=mean(abs(B_ridge)>threshold),
       Omega=mean(vapply(Omega,offdiag,0.0)),threshold=threshold,
       B_by_visit=vapply(seq_len(dim(B)[3L]),function(k)
         mean(abs(B[,,k])>threshold),0.0),
       Omega_by_visit=vapply(Omega,offdiag,0.0))
}
