# ------------------------------------------------------------------------------
# n-out-of-n bootstrap by multinomial reweighting and matrix multiplication
# ------------------------------------------------------------------------------

# n         = integer, size of empirical distribution
# boot_reps = integer, number of bootstrap replicates to generate
draw_bootstrap_weights <- function(n, boot_reps)
  rmultinom(boot_reps, n, prob = rep(1 / n, n)) / n # [n, boot_reps]


# X       = matrix [rows, n]
# weights = matrix [n, boot_reps]
bootstrap_vars_rowwise <- function(X, weights) {
  n <- ncol(X)
  mean_b  <- X     %*% weights # [rows, boot_reps]
  mean2_b <- (X^2) %*% weights # [rows, boot_reps]
  (mean2_b - mean_b^2) * n / (n - 1) # [rows, boot_reps]
}


# taus = vector [n]
# L    = integer, time-lag
# M    = integer, prospective number of iterations
# rel_cost_Pbar = relative cost of the coupling kernel
# weights = matrix [n, boot_reps]
bootstrap_costs <- function(taus, L, M, rel_cost_Pbar, weights) {
  mean_term1_b <- drop(taus %*% weights)              # [boot_reps]
  mean_term2_b <- drop(pmax(M, taus + L) %*% weights) # [boot_reps]
  (rel_cost_Pbar - 1) * mean_term1_b + mean_term2_b   # [boot_reps]
}


# vars  = matrix [rows, boot_reps]
# costs = vector [boot_reps]
bootstrap_ineff_rowwise <- function(vars, costs)
  sweep(vars, 2, costs, "*") # [rows, boot_reps]


# ------------------------------------------------------------------------------
# Generic n-out-of-n bootstrap engine: point estimate + CI (+ optional raw
# replicates) for any statistic computable from an [n, ncol(weights)] matrix of
# resampling weights.
# ------------------------------------------------------------------------------

#' Generic n-out-of-n bootstrap: point estimate + CI for a statistic defined by
#' `stat_fn`.
#'
#' `stat_fn(w)` must map an `[n, ncol(w)]` weight matrix (columns summing to 1)
#' to a `[stat_rows, ncol(w)]` matrix. The point estimate is `stat_fn()`
#' evaluated at the single "resample" that puts weight `1/n` on every
#' observation.
#'
#' @param keep_replicates if TRUE, also returns the raw `[stat_rows, boot_reps]` replicate matrix.
#' @return `list(estimate = data.frame(point, lower, upper), replicates = NULL | matrix)`
bootstrap_stat <- function(n, stat_fn, boot_reps = 100, conf = 0.8, weights = NULL, keep_replicates = FALSE) {
  if (is.null(weights)) weights <- draw_bootstrap_weights(n, boot_reps)

  point <- stat_fn(matrix(1 / n, n, 1))[, 1] # stat_fn at the "resample" weighting everything 1/n
  reps  <- stat_fn(weights)                  # [stat_rows, boot_reps]

  alpha <- 1 - conf
  # drop = FALSE: rowQuantiles() silently returns a plain vector instead of a
  # [1, 2] matrix when `reps` has a single row (e.g. a single fixed-B stat).
  ci <- matrixStats::rowQuantiles(reps, probs = c(alpha / 2, 1 - alpha / 2), na.rm = TRUE, drop = FALSE) # NA columns can arise from failed refits

  list(estimate = data.frame(point = point, lower = ci[, 1], upper = ci[, 2]),
       replicates = if (keep_replicates) reps else NULL)
}


#' Bootstrap point estimate + CI for the inefficiency of a time-averaged
#' estimator, one row per row of `estimators` (a plain vector is treated as a
#' single row).
#'
#' @param keep_replicates if TRUE, also returns the raw [rows, boot_reps] replicate matrix.
#' @export
bootstrap_ineff_ci <- function(estimators, taus, L, M, rel_cost_Pbar = 2,
                               boot_reps = 100, conf = 0.8, keep_replicates = FALSE) {
  if (is.null(dim(estimators))) estimators <- rbind(estimators)
  n <- ncol(estimators)

  ineff <- function(w) bootstrap_ineff_rowwise(bootstrap_vars_rowwise(estimators, w),
                                               bootstrap_costs(taus, L, M, rel_cost_Pbar, w))
  res <- bootstrap_stat(n, ineff, boot_reps = boot_reps, conf = conf, keep_replicates = keep_replicates)

  list(ci_df = setNames(res$estimate, c("ineff", "ineff_lower", "ineff_upper")),
       replicates = res$replicates)
}


