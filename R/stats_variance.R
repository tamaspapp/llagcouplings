# ------------------------------------------------------------------------------
# Variance estimates, corrected for truncation error by modelling tail decay
#
# See also R/stats_tailfit.R (fitting the tail model consumed here),
# R/stats_meeting_time.R (other corrections built on the same geometric-tail
# idea), R/visualizations.R (diagnostic plots for the fits here), and
# R/stats_variance_correction_closedform.R (the sharp second-moment sum
# St_sequence() this file's use_sharp_approx branch is built on).
#
# Reading order: top-level entry points -> the offsets they're built from ->
# the DeltaFt_star/DeltaFBM_star summaries that feed those offsets -> t_star(), the
# time-warp primitive underneath all of it.
# ------------------------------------------------------------------------------

# -----------------------------
# Top-level entry points
# -----------------------------

#' Geometric-tail correction offset for Var(F_t), t=0,...,M: the offset to
#' add to E[DeltaF_t^2] (hence Var(F_t)) to correct for tail truncation.
#' @export
get_var_Ft_offset <- function(Deltas_list, taus, L, M, tail_fit) {
  mean_sq_DeltaFt_star <- colMeans(get_DeltaFt_star_sq_matrix(Deltas_list, taus, L, M, tail_fit$big_t))
  .DeltaFt_model(L, M, tail_fit) - mean_sq_DeltaFt_star
}

# Model E[DeltaF_{t*}^2], t = 0..M (the single-term offset before subtracting the truncated moment).
.DeltaFt_model <- function(L, M, p) {
  p$C_2 * p$rho_2^(2 * t_star(0:M, L, p$big_t)) / (1 - p$rho_2^(2 * L)) * .mix(p, function(r) (1 + r^L) / (1 - r^L))
}

# Corrections are linear in the interaction kernel: sum_j w_1[j] f(rho_1[j]).
.mix <- function(p, f) Reduce(`+`, Map(function(r, w) w * f(r), p$rho_1, p$w_1))

#' Geometric-tail correction offset for Var(F_{B:M}), B=0,...,M.
#' @export
get_var_FBM_offset <- function(Deltas_list, taus, L, M, tail_fit, use_sharp_approx = TRUE) {
  big_t <- tail_fit[["big_t"]]
  mean_sq_DeltaFBM_star <- colMeans(get_DeltaFBM_star_sq_matrix(Deltas_list, taus, L, M, big_t))
  get_mean_sq_DeltaFBM_offset(mean_sq_DeltaFBM_star, L, M, tail_fit, use_sharp_approx)
}

# -----------------------------
# Correction offset for Var(F_{B:M}), built from the summary below
# -----------------------------

# Offset to add to E[DeltaF{B:M}^2] (hence Var(F{B:M})) to correct for tail truncation, B=0,...,M.
get_mean_sq_DeltaFBM_offset <- function(mean_sq_DeltaFBM_star, L, M, tail_fit, use_sharp_approx = TRUE) {
  p <- tail_fit
  G_0m <- if (use_sharp_approx) {
    .mix(p, function(r) St_sequence(L, M, p$big_t, p$C_2, r, p$rho_2)) / ((M + 1):1)^2
  } else { # looser Cauchy-Schwarz estimate
    p$C_2 * .mix(p, function(r) (1 + r^L) / (1 - r^L)) / (1 - p$rho_2^(2 * L)) * suffix_mean(p$rho_2^t_star(0:M, L, p$big_t))^2
  }
  unname(G_0m) - mean_sq_DeltaFBM_star[0:M + 1]
}

# -----------------------------
# DeltaFt_star: feeds the Var(F_t) correction
# -----------------------------

# Per-replicate matrix S[r, k+1] = DeltaF_{t*}[r]^2 * 1{t^*(k) < tau[r]}, whose
# column means are E[B_{t^*(t)}^2 * 1{t^*(t) < tau}], t=0,...,M -- the one
# summary get_var_Ft_offset() needs.
#
# Returned un-reduced so a reweighted average (e.g. bootstrap) is one matmul.
get_DeltaFt_star_sq_matrix <- function(Deltas_list, taus, L, M, big_t) {
  n <- length(Deltas_list)
  DeltaFts <- get_DeltaFts_list(Deltas_list, L)

  max_len <- max(lengths(DeltaFts))
  DeltaFts_mat <- matrix(0, n, max_len)
  for (r in seq_len(n)) DeltaFts_mat[r, seq_along(DeltaFts[[r]])] <- DeltaFts[[r]]

  ts <- t_star(0:M, L, big_t)

  S <- DeltaFts_mat[, pmin(ts + 1, max_len), drop = FALSE]^2 # [n, M+1]
  mask <- outer(taus, ts, `>`)                          # [n, M+1]: TRUE where t_star(k) < tau[r]
  S * mask
}

# -----------------------------
# DeltaFBM_star: feeds the Var(F_{B:M}) correction
# -----------------------------

# Per-replicate matrix S[r, k+1] = (running mean of DeltaF_{t*}[r],...,B_{t^*(M)}[r])^2,
# zero past tau[r], whose column means are E[DeltaF_{B:M}^{*2}], B=0,...,M -- the
# one summary get_var_FBM_offset() needs.
#
# Unlike DeltaFt_star this is a running mean; each replicate is computed only up to
# min(tau[r], M)
get_DeltaFBM_star_sq_matrix <- function(Deltas_list, taus, L, M, big_t) {
  n <- length(Deltas_list)
  DeltaFts <- get_DeltaFts_list(Deltas_list, L)
  out <- matrix(0, n, M + 1)
  for (r in seq_len(n)) {
    ell <- min(taus[r], M + 1) # active length: DeltaFBM_star[r,k] = 0 for k >= tau[r]
    if (ell <= 0) next
    ks <- 0:(ell - 1)
    ts <- t_star(ks, L, big_t)
    DeltaF_star <- DeltaFts[[r]][pmin(ts + 1, length(DeltaFts[[r]]))] * (ts < taus[r])
    out[r, seq_len(ell)] <- .truncated_suffix_mean(DeltaF_star, M)^2
  }
  out
}

# Suffix mean of x (positions 0,...,length(x)-1) as if right-padded with zeros
# to virtual length M+1: out[k+1] = sum(x[k:(length(x)-1)]) / (M-k+1).
.truncated_suffix_mean <- function(x, M) {
  if (length(x) == 0) return(numeric(0))
  strided_suffix_sum(x, 1) / (M - seq_along(x) + 2)
}

# -----------------------------
# Utilities
# -----------------------------

# Starting index for tail extrapolation
t_star <- function(t, L, big_t) t + L * ceildiv(pmax(0, big_t - t), L) # t if past threshold big_t, else the first multiple-of-L step past big_t.
