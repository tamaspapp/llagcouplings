# ------------------------------------------------------------------------------
# User-facing bootstrap CIs for variance/inefficiency, built on the
# bootstrap_stat() engine (R/stats_bootstrap.R) and the reweighting machinery
# in R/stats_variance.R / R/stats_tailfit.R.
#
# Two functions:
#   get_var_Ft_ci()       Var(F_t),     t=0,...,M
#   get_ineff_FBM_ci()    inefficiency of F_{B:M}, B=0,...,M (or one B)
#
# `method = "corrected"` refits the tail model (L2 and interaction) per bootstrap
# replicate (.refit_tail()).
# ------------------------------------------------------------------------------

# ---- Var(F_t) ----

#' Bootstrap CI for Var(F_t), t=0,...,M, either raw Monte Carlo or
#' geometric-tail-corrected (refitting the tail model on every bootstrap
#' replicate).
#'
#' @param test_function Applied to the stored state to get a scalar test-function value;
#'   `select_coordinate(i)` for the common case of selecting one coordinate.
#' @param big_t Tail-model threshold; required when `method = "corrected"`.
#' @return `list(estimate = data.frame(t, method, point, lower, upper),
#'   replicates = NULL | [M+1, boot_reps] matrix)`
#' @export
get_var_Ft_ci <- function(umcmc_output, test_function = identity, M,
                          method = c("mc", "corrected"), big_t = NULL, n_rates = "grid",
                          boot_reps = 100, conf = 0.8, keep_replicates = FALSE) {
  method <- match.arg(method)
  fit <- .var_Ft_stat_fn(umcmc_output, test_function, M, method, big_t, n_rates)
  res <- bootstrap_stat(fit$n, fit$stat_fn, boot_reps = boot_reps, conf = conf, keep_replicates = keep_replicates)

  list(estimate = cbind(t = 0:M, method = method, res$estimate),
       replicates = res$replicates)
}

# Builds the stat_fn(weights) -> [M+1, ncol(weights)] closure for Var(F_t), MC or corrected.
.var_Ft_stat_fn <- function(umcmc_output, test_function, M, method, big_t, n_rates = "grid") {
  Deltas <- get_Deltas_list(umcmc_output, test_function = test_function)
  taus <- get_taus(umcmc_output)
  Fts <- get_Fts(umcmc_output, test_function = test_function, M = M) # [M+1, n]
  n <- length(Deltas)

  if (method == "mc") {
    return(list(n = n, stat_fn = function(w) bootstrap_vars_rowwise(Fts, w)))
  }

  if (is.null(big_t)) stop("get_var_Ft_ci: `big_t` is required for method = \"corrected\".")
  L <- umcmc_output[[1]]$L
  S <- get_DeltaFt_star_sq_matrix(Deltas, taus, L, M, big_t) # [n, M+1], computed once
  active <- which(taus > big_t)                        # only these rows enter the tail fit
  stats <- get_tail_stats(Deltas[active], taus[active], big_t)

  stat_fn <- function(w) {
    fits <- .refit_tail(stats, w[active, , drop = FALSE], n_rates)
    G <- vapply(fits, function(p) if (is.null(p)) rep(NA_real_, M + 1) else .DeltaFt_model(L, M, p), numeric(M + 1))
    bootstrap_vars_rowwise(Fts, w) + (G - t(S) %*% w)
  }
  list(n = n, stat_fn = stat_fn)
}

# ---- Var(F_{B:M}) ----

# Builds the stat_fn(weights) -> [M+1, ncol(weights)] closure for Var(F_{B:M}), MC or corrected.
.var_FBM_stat_fn <- function(umcmc_output, test_function, M, method, big_t, use_sharp_approx, n_rates = "grid") {
  Deltas <- get_Deltas_list(umcmc_output, test_function = test_function)
  taus <- get_taus(umcmc_output)
  FBM <- get_FBMs(get_Fts(umcmc_output, test_function = test_function, M = M), M = M) # [M+1, n]
  n <- length(Deltas)

  if (method == "mc") {
    return(list(n = n, stat_fn = function(w) bootstrap_vars_rowwise(FBM, w)))
  }

  if (is.null(big_t)) stop("get_ineff_FBM_ci: `big_t` is required for method = \"corrected\".")
  L <- umcmc_output[[1]]$L
  S <- get_DeltaFBM_star_sq_matrix(Deltas, taus, L, M, big_t) # [n, M+1], computed once
  active <- which(taus > big_t)
  stats <- get_tail_stats(Deltas[active], taus[active], big_t)

  stat_fn <- function(w) {
    fits <- .refit_tail(stats, w[active, , drop = FALSE], n_rates)
    G_0m <- vapply(fits, function(p) if (is.null(p)) rep(NA_real_, M + 1) else
      get_mean_sq_DeltaFBM_offset(rep(0, M + 1), L, M, p, use_sharp_approx), numeric(M + 1))
    bootstrap_vars_rowwise(FBM, w) + (G_0m - t(S) %*% w)
  }
  list(n = n, stat_fn = stat_fn)
}

# ---- Inefficiency of F_{B:M} ----

#' Bootstrap CI for the inefficiency of F_{B:M} (Var(F_{B:M}) times expected
#' cost), either raw Monte Carlo or geometric-tail-corrected.
#'
#' @inheritParams get_var_Ft_ci
#' @param B Burn-in value(s) to report: `NULL` sweeps `0,...,M` (the full curve);
#'   a scalar returns just that one point.
#' @param big_t Tail-model threshold; required when `method = "corrected"`.
#' @return `list(estimate = data.frame(B, method, point, lower, upper),
#'   replicates = NULL | [length(B), boot_reps] matrix)`
#' @export
get_ineff_FBM_ci <- function(umcmc_output, test_function = identity, M, B = NULL, rel_cost_Pbar = 2,
                             method = c("mc", "corrected"), big_t = NULL, use_sharp_approx = TRUE, n_rates = "grid",
                             boot_reps = 100, conf = 0.8, keep_replicates = FALSE) {
  method <- match.arg(method)
  taus <- get_taus(umcmc_output)
  L <- umcmc_output[[1]]$L
  var_fit <- .var_FBM_stat_fn(umcmc_output, test_function, M, method, big_t, use_sharp_approx, n_rates)

  stat_fn <- function(w) bootstrap_ineff_rowwise(var_fit$stat_fn(w), bootstrap_costs(taus, L, M, rel_cost_Pbar, w))
  res <- bootstrap_stat(var_fit$n, stat_fn, boot_reps = boot_reps, conf = conf, keep_replicates = keep_replicates)

  Bs <- if (is.null(B)) 0:M else B
  idx <- Bs + 1
  list(estimate = cbind(B = Bs, method = method, res$estimate[idx, , drop = FALSE]),
       replicates = if (is.null(res$replicates)) NULL else res$replicates[idx, , drop = FALSE])
}

# Tail fits on reweighted tail statistics, one per column of w (NULL where a fit fails).
.refit_tail <- function(stats, w, n_rates = "grid") {
  lapply(seq_len(ncol(w)), function(b) tryCatch(fit_tail_from_stats(stats, n_rates, w[, b]), error = function(e) NULL))
}
