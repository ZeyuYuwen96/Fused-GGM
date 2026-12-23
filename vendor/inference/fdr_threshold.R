# Apply the formal simultaneous rule to one adjacent-pair Z matrix.
# When the FDP inequality has no solution up to b_pq, the formal test makes
# no rejections. Exceedances of b_pq are reported only as exploratory hits.
gaussian_fdr_threshold <- function(Z, alpha = 0.1) {
  if (!is.matrix(Z) || !is.numeric(Z) || any(!is.finite(Z)))
    stop("Z must be a finite numeric p-by-q matrix")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be strictly between zero and one")
  m <- length(Z)
  if (m < 3L) stop("the b_pq formula requires pq >= 3")
  cap <- sqrt(2 * log(m) - 2 * log(log(m)))
  z <- abs(as.vector(Z))
  fdp_hat <- function(t, r) 2 * m * pnorm(t, lower.tail = FALSE) / max(r, 1L)

  # Between consecutive |Z| values, the exceedance count is constant.
  # The first feasible point in such an interval solves the Gaussian tail
  # equation; checking only observed |Z| values would miss that point.
  cuts <- sort(unique(c(0, z[z < cap], cap)))
  z_sorted <- sort(z)
  r_at <- m - findInterval(cuts, z_sorted, left.open = TRUE)
  r_right <- m - findInterval(cuts, z_sorted)
  threshold <- NA_real_
  for (a in seq_along(cuts)) {
    lo <- cuts[a]
    if (fdp_hat(lo, r_at[a]) <= alpha + 1e-12) {
      threshold <- lo
      break
    }
    if (a == length(cuts)) next
    hi <- cuts[a + 1L]
    r_open <- r_right[a]
    root <- qnorm(alpha * max(r_open, 1L) / (2 * m),
                  lower.tail = FALSE)
    if (root > lo && root <= hi + 1e-12) {
      threshold <- min(root, hi)
      break
    }
  }
  qualified <- !is.na(threshold)
  if (!qualified) threshold <- Inf
  rejected <- matrix(z >= threshold, nrow = nrow(Z), ncol = ncol(Z),
                     dimnames = dimnames(Z))
  list(threshold = threshold, cap = cap, qualified = qualified,
       exploratory_cap_hits = sum(z >= cap),
       rejected = rejected, n_rejected = sum(rejected),
       estimated_fdp = if (is.finite(threshold))
         fdp_hat(threshold, sum(rejected)) else 0)
}
