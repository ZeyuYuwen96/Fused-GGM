# Executable version of design.txt. All random choices are controlled by seed.
make_block_k10 <- function(seed, p, q, n, K = 10L) {
  stopifnot(K == 10L, p > 0L, q >= 4L, n > 0L)
  set.seed(seed)
  draw_patterns <- function(m) {
    types <- sample(rep(c("shared", "long", "moderate"),
                        times = c(round(.4*m), round(.3*m), m-round(.4*m)-round(.3*m))))
    out <- matrix(0, m, K)
    for (r in seq_len(m)) {
      len <- switch(types[r], shared = K, long = sample(6:8, 1L),
                    moderate = sample(3:5, 1L))
      start <- sample.int(K-len+1L, 1L)
      out[r, start:(start+len-1L)] <- 1
    }
    out
  }
  B <- array(0, c(p, q, K))
  ids <- sample.int(p*q, floor(.08*p*q))
  act <- draw_patterns(length(ids))
  signs <- sample(c(-1, 1), length(ids), replace = TRUE)
  for (k in seq_len(K)) B[, , k][ids] <- .6*signs*act[, k]

  # Uniform random ordering of possible edges, with a hard degree cap.
  pairs <- which(upper.tri(matrix(FALSE, q, q)), arr.ind = TRUE)
  target <- floor(.75*q)
  repeat {
    degree <- integer(q)
    chosen <- integer(0)
    for (r in sample.int(nrow(pairs))) {
      i <- pairs[r, 1]; j <- pairs[r, 2]
      if (degree[i] < 2L && degree[j] < 2L) {
        chosen <- c(chosen, r)
        degree[i] <- degree[i]+1L; degree[j] <- degree[j]+1L
        if (length(chosen) == target) break
      }
    }
    if (length(chosen) == target) break
  }
  act_o <- draw_patterns(target)
  signs_o <- sample(c(-1, 1), target, replace = TRUE)
  Omega <- array(0, c(q, q, K))
  for (k in seq_len(K)) {
    diag(Omega[, , k]) <- 1
    for (r in seq_len(target)) {
      i <- pairs[chosen[r], 1]; j <- pairs[chosen[r], 2]
      Omega[i, j, k] <- Omega[j, i, k] <- .18*signs_o[r]*act_o[r, k]
    }
  }
  X <- Y <- Sigma <- vector("list", K)
  for (k in seq_len(K)) {
    X[[k]] <- matrix(rnorm(n*p), n, p)
    Sigma[[k]] <- solve(Omega[, , k])
    E <- MASS::mvrnorm(n, rep(0, q), Sigma[[k]])
    Y[[k]] <- X[[k]] %*% B[, , k] + E
  }
  list(X_list = X, Y_list = Y, B_true = B, Omega_true = Omega,
       Sigma_list = Sigma, Y_indices = lapply(seq_len(K), function(k) rep(k, n)),
       seed = seed, p = p, q = q, n = n, K = K)
}

check_block_k10 <- function(d) {
  eig <- vapply(seq_len(d$K), function(k)
    min(eigen(d$Omega_true[, , k], symmetric = TRUE,
              only.values = TRUE)$values), numeric(1))
  margin <- vapply(seq_len(d$K), function(k) {
    a <- crossprod(d$Omega_true[, , k])
    min(diag(a) - (rowSums(abs(a))-abs(diag(a))))
  }, numeric(1))
  stopifnot(min(eig) > 0, min(margin) > 0)
  c(min_eigenvalue = min(eig), min_E3_margin = min(margin),
    B_density = mean(abs(d$B_true) > 0),
    Omega_edge_density = mean(vapply(seq_len(d$K), function(k)
      mean(abs(d$Omega_true[, , k][upper.tri(d$Omega_true[, , k])]) > 0),
      numeric(1))))
}
