# Source: p30_q60_30rep/code/model and code/audit/stage1_diagnostic_helpers.R
library(glmnet)
library(huge)

l1LS_Main = function(Y,X,skeleton.hat,lambda=0.02,initializer="Lasso"){
## choose initializer between "Lasso" and "Ridge"

	n = nrow(X)
	p1 = ncol(X)
	p2 = ncol(Y)

	Existing.edges = diag(1:p1) %*% skeleton.hat

	# distribute the regression to multiple nodes
	if (initializer=="Lasso")
	{
		output.list_LS = foreach(j=1:p2)%dopar%{

			B_j = rep(0,p1)

			if (length(which(Existing.edges[,j]!=0))==0)
				B_j = rep(0,p1)
			else if (length(which(Existing.edges[,j]!=0))==1)
				B_j[which(Existing.edges[,j]!=0)] = lm(Y[,j]~X[,which(Existing.edges[,j]!=0)]+0)$coef
			else{
				temp = glmnet(X[,which(Existing.edges[,j]!=0)],Y[,j],intercept=FALSE)
				B_j[which(Existing.edges[,j]!=0)] = predict(temp,s=lambda,type="coefficients")[-1]
			}

			B_j
		}
	}
	if (initializer=="Ridge")
	{
		output.list_LS = foreach(j=1:p2)%dopar%{

			B_j = rep(0,p1)
			if (length(which(Existing.edges[,j]!=0))==0){
				B_j = rep(0,p1);
			}
			else if (length(which(Existing.edges[,j]!=0))==1){
				B_j[which(Existing.edges[,j]!=0)] = lm(Y[,j]~X[,which(Existing.edges[,j]!=0)]+0)$coef
			}
			else {
				temp = glmnet(X[,which(Existing.edges[,j]!=0)],Y[,j],intercept=FALSE,alpha=0)
				B_j[which(Existing.edges[,j]!=0)] = predict(temp,s=lambda,type="coefficients")[-1]
			}
			B_j
		}
	}

	## collect the result
	B.est = array(0,c(p1,p2))
	for (j in 1:p2){
		B.est[,j] = output.list_LS[[j]]
	}

	ResMat = Y - X %*% B.est
	Theta0 = as.matrix(huge(ResMat,sqrt(log(p2)/n),method="glasso",verbose=FALSE)$icov[[1]])

	return(list(B0=B.est,Theta0=Theta0))
}

##########################################################
#    function: JSEM
## Purpose: to use joint group lasso to estimate multiple graphical models,
##          given the known grouping structure. Thresholding corrects the group
##          misspecification
# trainX,       # a data matrix sorted by group label, n by p
# trainY,       # a n-dim vector indicating model membership of the observed data (trainX)
# index,        # a K by p matrix of node-specific grouping pattern.
# lambda,       # penalty parameter; allow one parameter for every regression
# delta1 = NULL,  #Thresholding parameter at the group level
# delta2 = NULL,  #thresholding parameter with group
## Output:
##    out: a list which contains the estimated adjacency matrices.
JSEM <- function(
    trainX,
    trainY,
    index,
    lambda,
    delta1 = NULL,
    delta2 = NULL,
    eps = 1e-06
){
  p = dim(trainX)[2]
  K = length(unique(trainY))

  lambda.grpreg = rep(lambda, p)

  # list observed data by model
  design = vector("list", K)
  Ahat = vector("list", K)
  for (k in 1:K){
    design[[k]] = trainX[which(trainY == k), ]
    Ahat[[k]] = matrix(0, p, p)
  }

  ## Start the loop for each node
  for (i in 1:p) {
    #cat("i= ", i, "\n")
    ## Create a block diagonal matrix for the variables
    list.x = vector("list", K)
    list.y = vector("list", K)
    for (k in 1:K) {
      list.x[[k]] = design[[k]][, -i]
      list.y[[k]] = design[[k]][, i]
    }
    #Duplicate columns for each k and add these extra columns to the end of the rearranged design X;
    #In the meantime, add the variable indices to the list of all variables.
    #Need to reorganize the estimate in the end.
    X = as.matrix(bdiag(list.x))
    new_X = X
    Y = unlist(list.y)

    ## To get the index label
    myindex = sort.variables(index[[i]])
    X = X[, myindex$x.index]

    fit = grpreg(X, Y, myindex$v.index, family = "gaussian", penalty = "grLasso", lambda = lambda.grpreg[i])
    coeff = fit$beta[-1, ]

    if (!is.null(delta1)){
      coeff = thr.group(coeff, myindex$v.index, delta1)
    }
    if (!is.null(delta2)){
      coeff = thr.coord(coeff, myindex$v.index, delta2)
    }

    tmp = matrix(coeff, nrow = K)
    for (j in 1:dim(tmp)[2]){
      tmp[, j] = tmp[myindex$b.index[, j], j]
    }

    for (k in 1:K){
      Ahat[[k]][i, -i] = tmp[k,]
    }
  }

  # Symmetrize the thresholded coefficients;
  # Get the symmetric adjacency matrices;
  Theta = lapply(Ahat, FUN = symmetrize)
  Ahat = lapply(Theta, function(u) {u[abs(u)>eps] = 1; return(u)})

  return(list(Ahat = Ahat, Theta=Theta, lambda = lambda.grpreg))
}

##########################################################
##  sel.lambda.jsem.R
# Purpose: to select the tuning parameter for JSEM
sel.lambda.jsem <- function(
    trainX,
    testX,
    trainY,
    testY,
    index,
    lambda
){
  p = dim(trainX)[2]
  K = length(unique(trainY))
  Info <- vector("list", K)

  # Find the sample size for each category
  n <- rep(0, K)
  for (k in 1:K){
    n[k] <- nrow(trainX[which(trainY == k), ])
  }

  N <- length(lambda)
  bic.score <- rep(0, N)
  likelihood <- rep(0, N)
  cat('Tuning JSEM model for',N,'tuning parameter values-\n')
  for (j in 1:N){
    cat("-", j)
    Ahat <- JSEM(trainX, trainY, index, lambda=lambda[j])$Ahat
    for (k in 1:K){
      Info[[k]] = zeroInd(Ahat[[k]], 1)$zeroArr
    }

    #In the second step of Joint group lasso, we use 0.1*log(p)/n as the default penalty for each graph.
    fit <- multi.glasso(trainX, trainY, lambda = 0.1*log(p)/n, zero = Info, BIC = T)
    bic.score[j] <- sum(fit$BIC)

    for (k in 1:K){
      data <- testX[which(testY == k), ]
      empcov <- cov(data)
      while (kappa(empcov) > 1e+2){
        empcov = empcov + 0.05 * diag(p)
      }
      likelihood[j] = likelihood[j] + matTr(empcov %*% fit$Omega[[k]]) - log(det(fit$Omega[[k]]))
    }
  }
  cat('\n')

  out <- list(BIC = bic.score, likelihood = likelihood)
  return(out)
}

##########################################################
## function: stabsel.jsem.R
## purpose: to perform selection of the estimated network based on stability criteria
## Refs: Meinshausen and Buhlmann - Stability selection - JRSSB - 2010
## Arguments:
##   X: a list of data matrices
##   cnt: the number of subsampling
##   lastar: the oracle lambda found in Glasso
##
## Outputs: A list of selected matrices and the actual number of replicates tried.
stabsel.jsem <- function(X, index, cnt, lastar) {
  K = 1
  p = ncol(X)
  if (is.null(dim(X))) {
    K = length(X)
    p = ncol(X[[1]])
  }
  n = lapply(X, nrow)

  X1 = vector("list",K)
  X2 = vector("list", K)
  sel.mat = vector("list", K)
  for (k in 1:K){
    sel.mat[[k]] = matrix(0, p, p)
  }
  count = 0
  for (i in 1:cnt) {
    model.1 = NULL
    model.2 = NULL
    for (k in 1:K){
      ind.1 = sample(seq(1, n[[k]]), n[[k]]/2, F)
      ind.2 = seq(1, n[[k]])[match(seq(1, n[[k]]), ind.1, 0) == 0]
      X1[[k]] = X[[k]][ind.1, ]
      X2[[k]] = X[[k]][ind.2, ]
      model.1 = c(model.1, rep(k, length(ind.1)))
      model.2 = c(model.2, rep(k, length(ind.2)))
    }
    tmp.1 = try(JSEM(trainX=do.call(rbind, X1), trainY=model.1, index, lambda=lastar))
    tmp.2 = try(JSEM(trainX=do.call(rbind, X2), trainY=model.2, index, lambda=lastar))

    if (inherits(tmp.1, "try-error") || inherits(tmp.2, "try-error")){
      warning("There might be some error!")
      next;
    }

    for (k in 1:K){
      sel.mat[[k]] = sel.mat[[k]] + tmp.1$Ahat[[k]] + tmp.2$Ahat[[k]]
    }

    count = count + 1
  }

  return(list(mat = sel.mat, count = count))
}

##--------------------------------------------\
##              sort.variables
##--------------------------------------------\
# Input: the node-sepcific group index
# e.g.
# index = cbind(do.call(cbind, rep(list(c(1,1,2,2)), 10)), do.call(cbind, rep(list(c(1,2,1,2)), 10)))
# dimension of index: K by p
# Output:
# v.index, index indicating group membership of each variables
# g.index, index for graphs
# x.index, index for columns of the design matrix X
# b.index, index for recovering the beta coefficients to the correct order
##--------------------------------------------\
sort.variables <- function(
    index # the group index matrix of p-1 X K
){
  K = nrow(index)
  p = ncol(index) + 1

  len = apply(index, 2, function(x)  length(unique(x)) )

  g.index = matrix(rep(1:K, p-1), nrow = K, ncol = p-1)
  x.index = order(c(t(do.call(rbind, rep(list(1:ncol(index)), K)))))

  #initialize the variable index
  v.index = index
  for (j in 2:ncol(index)) {
    v.index[, j] = v.index[, j] + cumsum(len)[j-1]
  }
  v.index = c(v.index)

  # re-order the variable index so that they are monotone
  new.order = order(v.index)
  v.index = v.index[new.order]
  x.index = x.index[new.order]
  g.index = g.index[new.order]
  b.index = index
  for (j in 1:ncol(index)) {
    b.index[, j] = order(order(index[, j]))
  }

  res = list(v.index = v.index, g.index = g.index, x.index = x.index, b.index = b.index)
  return(res)
}

sf.net <- function(
    p,  # number of variables
    m = NULL,
    rho=1
){
  # generate a graph
  g <- barabasi.game(n = p, power=rho, m = m, directed = F, algorithm = "psumtree")
  adjm <- as.matrix(get.adjacency(g))
  d <- graph.density(g)
  return(list(A = adjm, g = g, density = d))
}

pd <- function(A, zeta=0.1){
  if (sum(A != t(A)) > 0){
    stop("This method only works for symmetric A!")
  }

  p <- dim(A)[1]
  diag(A) <- rep(0, p)
  diag(A) <- abs(min(eigen(A)$values)) + zeta
  Ainv <- chol2inv(chol(A))
  Ainv <- cov2cor(Ainv)
  A <- chol2inv(chol(Ainv))
  return(list(A = A, Ainv = Ainv))
}

# Symmetrize a matrix
symmetrize <- function(A, eps = 1e-06){
  A <- (A + t(A))/2
  A[abs(A)<eps] <- 0
  diag(A) <- 0
  return(A)
}

##--------------------------------------------\
## function: zeroInd
##--------------------------------------------\
## purpose: Get the indices for which we have external information
## output:
##    zeroArr: the 2-column indices for which we will zero out
##    zeroMat: the known 0's as a matrix.
##    oneMat:  the known 1's
##--------------------------------------------\
zeroInd <- function(Amat, r, eps=1e-06){
  if (!isSymmetric(Amat)){
    stop("This method only works for symmetric matrix!")
  }
  p <- dim(Amat)[1]
  oneMat <- matrix(0, p, p)
  zeroMat <- matrix(0, p, p)

  one.pos <- which(abs(Amat)>=eps, arr.ind = TRUE)
  zero.pos <- which(abs(Amat)<eps, arr.ind = TRUE)

  zero.pos <- zero.pos[which(zero.pos[,1] > zero.pos[,2]) ,]
  sel.zero <- sample(seq(1, dim(zero.pos)[1]), r * dim(zero.pos)[1], replace = FALSE)
  zeroMat[zero.pos[sel.zero, ]] <- 1
  zeroMat <- zeroMat + t(zeroMat)
  zeroArr <- zero.pos[sel.zero, ]

  out <- list()
  out$zeroArr = zeroArr
  out$zeroMat = zeroMat

  if (dim(one.pos)[1] == 0){
    warning("The matrix is zero!")
    out$oneMat = matrix(0, p, p)
  } else
  {
    one.pos <- one.pos[which(one.pos[,1] > one.pos[,2]) ,]
    if (is.null(dim(one.pos))){
      one.pos = matrix(one.pos, nrow = 1)
    }

    sel.one <- sample(seq(1, dim(one.pos)[1]), r * dim(one.pos)[1], replace = FALSE)
    oneMat[one.pos[sel.one, ]] <- 1
    oneMat <- oneMat + t(oneMat)
    diag(oneMat) <- 0

    out$oneMat = oneMat
  }

  return(out)
}
#To compute the trace of a matrix
matTr <- function(z) sum(diag(z))

##--------------------------------------------\
#  multi.glasso
##--------------------------------------------\
#Purpose: to estimate multiple adjacency matrices using graphical lasso
# Input:
# trainX,      a data matrix sorted by group label, n by p
# trainY,      a n-dim vector indicating model membership of trainX
# lambda,      a scalar as the penalty parameter in each glasso problem
# zero = NULL,  entries of inverse covariance matrix to be constrained to zero. a list of matrices indicating the constraints for glasso.
#              It's mainly used for our method.
# BIC = FALSE,  whether to calculate the bic.score.
# eps = 1e-06

# Output: estimated adjacency matrices; and precision matrices
##--------------------------------------------\
multi.glasso <- function(
    trainX,
    trainY,
    lambda,
    zero = NULL,
    BIC = FALSE,
    eps = 1e-06
){
  p = dim(trainX)[2]
  K = length(unique(trainY))
  n = as.numeric(table(trainY))

  #penalty needed for glasso
  if (length(lambda)==K) {rho = lambda} else {
    rho = rep(lambda, K)}

  #Initialize the estimated precision, partial correlation and adjacency matrix
  Omega.hat = vector("list", K)
  Theta = vector("list", K)
  Ahat = vector("list", K)

  #Whether there are entries that need to be constrained to zero
  if (is.null(zero)){
    zero = rep(list(zero), K)
  }

  # if (max(sapply(zero, length)) == p*(p-1)){
  #   stop("One or more matrices are constrained to be zero")
  # }

  bic.score = rep(0, K)

  for (k in 1:K) {
    Ahat[[k]] = matrix(0, p, p)
    data <- trainX[which(trainY == k), ]
    empcov <- cov(data) #empirical cov

    if(length(zero[[k]])<p*(p-1)){

      while (kappa(empcov) > 1e+2){
        empcov = empcov + 0.05 * diag(p)
      }

      fit <- glasso(empcov, rho = rho[k], zero = zero[[k]], penalize.diagonal=FALSE, maxit = 30)

      Omega.hat[[k]] = (fit$wi + t(fit$wi))/2
      Theta[[k]] <- diag(diag(Omega.hat[[k]])^(-0.5)) %*% Omega.hat[[k]] %*% diag(diag(Omega.hat[[k]])^(-0.5))
      Ahat[[k]][abs(Omega.hat[[k]])>eps] = 1
      diag(Ahat[[k]]) = 0

      if(BIC){
        bic.score[k] = matTr(empcov %*% Omega.hat[[k]]) - log(det(Omega.hat[[k]])) + log(n[k]) * sum(Ahat[[k]])/(2*n[k])
      }
    } else{ # in case all edges are zero in k-th adjacency matrix
      Omega.hat[[k]] = diag(1/(diag(empcov)-0.05))
      Theta[[k]] = diag(1, p)
    }
  }

  out = list(Omega = Omega.hat, Theta = Theta, Adj = Ahat, BIC = bic.score, lambda = lambda)
  return(out)
}


suppressPackageStartupMessages({
  library(Matrix)
})

## ============================================================
## fused_multilayer_stage1_helpers.R  (final clean version)
##
## All Stage-1 helper functions for the fused multilayer model.
##
## Changes from original:
##   - evaluate(): as.numeric -> as.double (fixes integer overflow in MCC)
##   - build_theta_groups_same(): added (consistent with fused assumption)
##   - verbose progress prints every 5 iterations
## ============================================================

## ---- metrics -----------------------------------------------

evaluate <- function(TP, TN, FP, FN) {
  ## use as.double throughout to avoid integer overflow in MCC denominator
  TP <- as.double(TP); TN <- as.double(TN)
  FP <- as.double(FP); FN <- as.double(FN)

  TPR <- if ((TP+FN)==0) NA else TP/(TP+FN)
  TNR <- if ((TN+FP)==0) NA else TN/(TN+FP)
  FDR <- if ((TP+FP)==0) NA else FP/(TP+FP)

  denom <- (TP+FP)*(TP+FN)*(TN+FP)*(TN+FN)
  MCC   <- if (!is.finite(denom)||denom<=0) NA else
             (TP*TN - FP*FN)/sqrt(denom)
  F1    <- if ((2*TP+FP+FN)==0) NA else 2*TP/(2*TP+FP+FN)

  c(TPR=TPR, TNR=TNR, FDR=FDR, MCC=MCC, F1=F1)
}

sparsity_ <- function(B, tol = 1e-6) mean(abs(c(B)) > tol)

## ---- Theta group structures --------------------------------

## build_theta_groups_same:
## Every (j,j') edge shares ONE group id across all K layers.
## This is consistent with the fused model smoothness assumption:
## if edge (j,j') is active in group k it is very likely active in k+1.
## Replaces dgp$Theta_groups which fragments edges into size-1 groups
## (based on tiny Omega perturbations) giving JSEM no cross-layer borrowing.
build_theta_groups_same <- function(K, q) {
  group_counter <- 0L
  Theta_groups  <- vector("list", q)
  for (j in seq_len(q)) {
    G <- matrix(0L, nrow=K, ncol=q-1L)
    for (col in seq_len(q-1L)) {
      group_counter <- group_counter + 1L
      G[, col]      <- group_counter   ## same group id for all K rows
    }
    Theta_groups[[j]] <- G
  }
  Theta_groups
}

## ---- fused-penalty matrices --------------------------------

## D: (K-1)p x Kp first-difference matrix
make_D <- function(K, p) {
  coef_D <- matrix(0, nrow=K-1, ncol=K)
  for (i in seq_len(K-1)) {
    coef_D[i, i]   <- -1
    coef_D[i, i+1] <-  1
  }
  kronecker(coef_D, diag(p))
}

make_DtD <- function(K, p) {
  D <- make_D(K, p)
  crossprod(D)
}

## ---- soft thresholding -------------------------------------

soft_threshold <- function(x, lambda) sign(x) * pmax(abs(x)-lambda, 0)

## ---- penalty expansion helpers -----------------------------

expand_group_penalty <- function(value, K, name) {
  if (length(value) == 1L) {
    return(rep(as.numeric(value), K))
  }
  if (length(value) == K) {
    return(as.numeric(value))
  }
  stop(sprintf(
    "%s must have length 1 or K=%d; got length %d.",
    name, K, length(value)
  ))
}

expand_group_penalty_matrix <- function(value, K, p, q, name) {
  pen_k <- expand_group_penalty(value, K, name)
  pen_mat <- matrix(0, nrow = p * K, ncol = q)
  for (k in seq_len(K)) {
    rows <- ((k - 1L) * p + 1L):(k * p)
    pen_mat[rows, ] <- pen_k[k]
  }
  pen_mat
}

expand_jsem_penalty <- function(value, q) {
  if (length(value) == 1L) {
    return(rep(as.numeric(value), q))
  }
  if (length(value) == q) {
    return(as.numeric(value))
  }
  stop(sprintf(
    paste(
      "gamma must have length 1 or q=%d for JSEM.",
      "This JSEM implementation supports one penalty per nodewise regression,",
      "not one penalty per layer."
    ),
    q
  ))
}

## ---- B array utilities -------------------------------------

stack_B_array <- function(B_array) {
  do.call(rbind, lapply(seq_len(dim(B_array)[3]), function(k) B_array[,,k]))
}

unstack_B_matrix <- function(B_mat, p, q, K) {
  arr <- array(0, dim=c(p,q,K))
  for (j in seq_len(q)) {
    arr[,j,] <- matrix(B_mat[,j], nrow=p, ncol=K)
  }
  arr
}

## ---- residual / sample-covariance --------------------------

compute_residuals <- function(X_list, Y_list, B_array) {
  lapply(seq_along(X_list), function(k) {
    Y_list[[k]] - X_list[[k]] %*% B_array[,,k]
  })
}

compute_S_list <- function(X_list, Y_list, B_array, n_array=NULL) {
  K <- length(X_list)
  if (is.null(n_array)) n_array <- vapply(X_list, nrow, numeric(1))
  lapply(seq_len(K), function(k) {
    E <- Y_list[[k]] - X_list[[k]] %*% B_array[,,k]
    crossprod(E) / n_array[k]
  })
}

## ---- support construction ----------------------------------

## use_union=TRUE (recommended):
##   any edge present in at least one group enters all Ahat_list entries
##   conservative — avoids missed edges in downstream Omega refit
build_supports_from_theta <- function(Theta_array, eps=1e-5,
                                      use_union=TRUE) {
  K <- dim(Theta_array)[3]
  q <- dim(Theta_array)[1]

  Ehat_list <- lapply(seq_len(K), function(k) {
    A <- (abs(Theta_array[,,k]) > eps) | (abs(t(Theta_array[,,k])) > eps)
    diag(A) <- FALSE
    storage.mode(A) <- "numeric"
    A
  })

  E_union <- Reduce(pmax, Ehat_list)
  diag(E_union) <- 0

  Ahat_list <- if (use_union) {
    replicate(K, E_union, simplify=FALSE)
  } else {
    Ehat_list
  }

  list(Ehat_list=Ehat_list, E_union=E_union, Ahat_list=Ahat_list)
}

## ---- ADMM sub-problem updates ------------------------------

## B-update: solve the normal equation for stacked coefficient matrix
update_B_fixed <- function(XD_inv, Ehat_list, Theta_array,
                            X, Y, a, U, b, V,
                            n_long, D, rho1, rho2,
                            K, q, p) {
  B       <- matrix(0, nrow=p*K, ncol=q)
  B_array <- array(0, dim=c(p,q,K))

  for (j in seq_len(q)) {
    theta_term <- unlist(lapply(seq_len(K), function(k) {
      Ehat_list[[k]][,-j,drop=FALSE] %*% Theta_array[-j,j,k]
    }))
    tilde_y_j <- Y[,j] - theta_term

    rhs <- crossprod(X, (1/n_long) * tilde_y_j) +
      0.5*rho1*(a[,j] - U[,j]) +
      0.5*rho2*crossprod(D, b[,j] - V[,j])

    B[,j]        <- as.vector(XD_inv %*% rhs)
    B_array[,j,] <- matrix(B[,j], nrow=p, ncol=K)
  }

  list(B=B, B_array=B_array)
}

## a-update: elementwise soft-threshold (l1 sparsity on B)
update_a_fixed <- function(B, U, lambdan, rho1) {
  soft_threshold(B + U, lambdan/rho1)
}

## b-update: elementwise soft-threshold (fused penalty on DB)
update_b_fixed <- function(B, V, D, zetan, rho2) {
  soft_threshold(D %*% B + V, zetan/rho2)
}

## ---- Stage-1 main driver -----------------------------------

fit_stage1_beta_theta <- function(X_list, Y_list,
                                  Theta_groups, Y_indices,
                                  l1LS_Main, JSEM,
                                  lambda_init,
                                  gamma,
                                  rho1,
                                  rho2,
                                  lambdan,
                                  zetan,
                                  maxit_B          = 60L,
                                  theta_start_iter = 1L,
                                  tol              = 1e-5,
                                  div_threshold    = 15,
                                  verbose          = TRUE) {
  K       <- length(X_list)
  p       <- ncol(X_list[[1]])
  q       <- ncol(Y_list[[1]])
  n_array <- vapply(X_list, nrow, numeric(1))
  lambda_init_k <- expand_group_penalty(lambda_init, K, "lambda_init")
  lambdan_mat   <- expand_group_penalty_matrix(lambdan, K, p, q, "lambdan")
  gamma_vec     <- expand_jsem_penalty(gamma, q)

  Y      <- do.call(rbind, Y_list)
  X      <- as.matrix(bdiag(X_list))
  n_long <- rep(n_array, n_array)
  X_weighted <- X / sqrt(n_long)

  D   <- make_D(K, p)
  DtD <- make_DtD(K, p)

  ## ---- initialise B with per-group Lasso ----
  B_array   <- array(0, dim=c(p,q,K))
  Ehat_list <- vector("list", K)

  for (k in seq_len(K)) {
    fit_B <- l1LS_Main(
      Y_list[[k]], X_list[[k]],
      skeleton.hat = matrix(1, p, q),
      lambda       = lambda_init_k[k],
      initializer  = "Lasso"
    )
    B_array[,,k]  <- fit_B$B0
    Ehat_list[[k]] <- Y_list[[k]] - X_list[[k]] %*% fit_B$B0
  }

  ## ---- initialise Theta with JSEM on pooled residuals ----
  jsem_init <- JSEM(
    do.call(rbind, Ehat_list),
    unlist(Y_indices),
    Theta_groups,
    lambda = gamma_vec
  )
  Theta_array <- array(0, dim=c(q,q,K))
  for (k in seq_len(K)) Theta_array[,,k] <- jsem_init$Theta[[k]]

  ## ---- precompute (X'X/n + rho1/2 I + rho2/2 D'D)^{-1} ----
  XD_inv <- solve(
    crossprod(X_weighted) +
    0.5*rho1*diag(p*K) +
    0.5*rho2*DtD
  )

  ## ---- ADMM variables ----
  B_long <- stack_B_array(B_array)
  a      <- B_long
  b      <- D %*% B_long
  U      <- matrix(0, nrow=p*K,       ncol=q)
  V      <- matrix(0, nrow=p*(K-1),   ncol=q)
  stopped_for <- "maxit_B"

  ## ---- main loop ----
  for (iter in seq_len(maxit_B)) {
    B_old     <- B_long
    Theta_old <- Theta_array

    ## B-step
    upd <- update_B_fixed(
      XD_inv=XD_inv, Ehat_list=Ehat_list, Theta_array=Theta_old,
      X=X, Y=Y, a=a, U=U, b=b, V=V,
      n_long=n_long, D=D, rho1=rho1, rho2=rho2, K=K, q=q, p=p
    )
    B_long  <- upd$B
    B_array <- upd$B_array

    Ehat_list <- compute_residuals(X_list, Y_list, B_array)

    a <- update_a_fixed(B_long, U, lambdan_mat, rho1)
    b <- update_b_fixed(B_long, V, D, zetan, rho2)
    U <- U + B_long - a
    V <- V + D %*% B_long - b

    ## Theta-step
    if (iter >= theta_start_iter) {
      jsem_fit <- JSEM(
        do.call(rbind, Ehat_list),
        unlist(Y_indices),
        Theta_groups,
        lambda = gamma_vec
      )
      for (k in seq_len(K)) Theta_array[,,k] <- jsem_fit$Theta[[k]]
    }

    diff_B     <- sqrt(sum((B_long - B_old)^2))
    diff_Theta <- sqrt(sum((Theta_array - Theta_old)^2))

    if (verbose && (iter%%5==0 || iter==1)) {
      cat(sprintf(
        "iter=%3d | max|B|=%.4f | max|Th|=%.4f | diffB=%.5f | diffTh=%.5f\n",
        iter, max(abs(B_long)), max(abs(Theta_array)), diff_B, diff_Theta
      ))
    }

    if (max(abs(B_long))>div_threshold ||
        max(abs(Theta_array))>div_threshold) {
      warning(sprintf("Stage 1 diverged at iteration %d", iter))
      stopped_for <- "diverged"
      break
    }
    if (diff_B < tol) {
      if (verbose) cat("Stage 1 converged at iter", iter, "\n")
      stopped_for <- "diff_B"
      break
    }
  }

  list(
    B_array     = B_array,
    a_array     = unstack_B_matrix(a, p, q, K),
    B_a_inf     = max(abs(B_long-a)),
    DB_b_inf    = max(abs(D %*% B_long-b)),
    iterations  = iter,
    stopped_for = stopped_for,
    diff_B      = diff_B,
    diff_Theta  = diff_Theta,
    Theta_array = Theta_array,
    Ehat_list   = Ehat_list,
    S_list      = compute_S_list(X_list, Y_list, B_array, n_array),
    D           = D,
    DtD         = DtD
  )
}
