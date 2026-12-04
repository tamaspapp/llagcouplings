# ------------------------------------------------------------------------------
# Statistics of the meeting time tau (Lipschitz/TVD bounds, expected cost),
# corrected for truncation error by modelling tail decay
#
# See also R/stats_variance.R (variance estimates, built on the same
# geometric-tail-correction idea) and R/visualizations.R (diagnostic plots).
# ------------------------------------------------------------------------------

# Maximum likelihood estimate of the failure probability for a right-shifted geometric distribution
mle_geom_failure <- function(x) 1 - 1 / mean(x)


#' Survival function \eqn{P(\tau > t)} with optional geometric tail correction
#' @export
surv_tau_geomtail <- function(taus, t, big_t=Inf) {
  ECDF <- ecdf(taus)
  surv <- function(t) 1 - ECDF(t)

  if (big_t == Inf) return(surv(t))

  rho <- mle_geom_failure(taus[taus > big_t] - big_t)
  prob_above <- mean(taus > big_t)

  surv_geomtail <- function(t) if (t >= big_t) prob_above * rho^(t - big_t) else surv(t)

  return(sapply(t, surv_geomtail))
}


#' Estimate of \eqn{E\!\left[\lceil(\tau - t)_+ / L\rceil\right]} with optional
#' tail correction
#' @export
tvd_bound_geomtail <- function(taus, t, L, big_t=Inf) {
  f <- function(t) ceildiv(pmax(0, taus - t), L)

  if (big_t == Inf) return(sapply(t, function(t) mean(f(t))))

  rho <- mle_geom_failure(taus[taus > big_t] - big_t)
  prob_above <- mean(taus > big_t)

  G <- function(t) rho^(t - big_t) / (1 - rho^L)

  mean_f_geomtail <- function(t) {
    if (t>=big_t) return(prob_above * G(t))

    f_i <- function(i, t) pmin(i, f(t))
    i_star <- ceildiv(pmax(0, big_t - t), L)
    t_star <- t + L * i_star
    mean(f_i(i_star, t)) + prob_above * G(t_star)
  }

  return(sapply(t, mean_f_geomtail))
}

#' Estimate of \eqn{E\!\left[\lceil(\tau - t)_+ / L\rceil^2\right]} with optional
#' tail correction
#' @export
var_bound_geomtail <- function(taus, t, L, big_t=Inf) {
  f <- function(t) ceildiv(pmax(0, taus - t), L)^2 

  if (big_t == Inf) return(sapply(t, function(t) mean(f(t))))

  rho <- mle_geom_failure(taus[taus > big_t] - big_t)
  prob_above <- mean(taus > big_t)

  G <- function(i, t) rho^(t - big_t) / (1 - rho^L) * (2*i + (1 + rho^L) / (1 - rho^L))

  mean_fsq_geomtail <- function(t) {
    if(t>=big_t) return(prob_above * G(0, t))

    f_i <- function(i, t) pmin(i^2, f(t))
    i_star <- ceildiv(pmax(0, big_t - t), L)
    t_star <- t + L * i_star
    mean(f_i(i_star, t)) + prob_above * G(i_star, t_star)
  }

  return(sapply(t, mean_fsq_geomtail))
}

#' Estimate of \eqn{E\!\left[\tau \right]} with optional tail correction
#' @export
mean_tau_geomtail <- function(taus, big_t=Inf) tvd_bound_geomtail(taus, 0, 1, big_t)

#' Monte Carlo estimate for the expected cost of F_{B:M}, with optional tail
#' correction
#'
#' The Monte Carlo estimate would be:
#' (rel_cost_Pbar-1) * mean(taus) + mean(pmax(M, taus + L))
#'
#' @export
get_expected_cost_FBM <- function(taus, L, M, rel_cost_Pbar=2, big_t=Inf) {
  Cbar <- rel_cost_Pbar
  if(big_t==Inf) {
    # Raw Monte Carlo estimate
    (Cbar-1) * mean(taus) + mean(pmax(M, taus+L))
  } else {
    # With geometric tail correction, applied via E[(tau-t)_+] = tvd_bound_geomtail(t, 1, taus, big_t).
    # Uses max(M, tau+L) = M + (tau - (M-L))_+, which also holds for M < L.
    mean_tau <- tvd_bound_geomtail(taus, 0, 1, big_t)

    (Cbar-1) * mean_tau + M + tvd_bound_geomtail(taus, M - L, 1, big_t)
  }
}
