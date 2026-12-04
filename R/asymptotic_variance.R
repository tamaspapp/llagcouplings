#' Per-chain and pooled, globally-centered autocovariance, via FFT
#'
#' Every chain is centered by the GRAND mean across all chains (not its
#' own), then each chain's own autocovariance (all lags \code{0..n-1}, via
#' zero-padded FFT, Wiener-Khinchin) is computed -- returned both
#' individually (\code{gamma_per_chain}, one column per chain) and pooled
#' (their average, by linearity of the inverse transform, identical to
#' summing power spectra before a single inverse FFT). Keeping the per-chain
#' autocovariances is what lets \code{\link{get_asymptotic_variance}} report
#' a crude standard deviation across chains, not just the pooled point
#' estimate.
#'
#' All chains are transformed in one batched FFT call, zero-padded to \code{stats::nextn(2n-1)}.
#'
#' @param x_mat \code{[n, n_reps]} numeric matrix, one column per chain, for
#'   a single coordinate
#' @return list with \code{gamma_pooled} (length-\code{n}, \code{gamma[k+1]
#'   = gamma(k)}, \code{k = 0..n-1}) and \code{gamma_per_chain} (\code{[n,
#'   n_reps]}, one chain's own autocovariance per column, same centering)
#' @keywords internal
geyer_autocovariance <- function(x_mat) {
  n <- nrow(x_mat)
  N <- ncol(x_mat)

  grand_mean <- sum(x_mat) / (N * n)

  m <- stats::nextn(2 * n - 1)

  padded <- rbind(x_mat - grand_mean, matrix(0, m - n, N))
  fr <- fftw_forward(padded)
  power <- fr * Conj(fr)
  gamma_all <- fftw_inverse(power, m) / (as.double(m) * n) # as.double: guards against integer overflow at large m*n
  gamma_per_chain <- gamma_all[seq_len(n), , drop = FALSE]

  list(gamma_pooled = rowMeans(gamma_per_chain), gamma_per_chain = gamma_per_chain)
}

#' Geyer's initial monotone sequence estimator, from a pre-computed
#' autocovariance
#'
#' Initial monotone sequence estimator (Geyer, 1992, "Practical Markov Chain
#' Monte Carlo"): truncate at the first \code{m} where \code{Gamma(m) =
#' gamma(2m) + gamma(2m+1)} goes negative, then enforce \code{Gamma}
#' non-increasing up to that point.
#'
#' \code{hit_cap} in the return value flags when \code{Gamma(m)} never went
#' negative within the available lag range -- meaning the truncation is an
#' artifact of chain length, not the stopping rule itself, and
#' \code{sigma2} is very likely an UNDERESTIMATE. This is checked and warned
#' on by \code{\link{get_asymptotic_variance}}, not here.
#'
#' @param gamma autocovariance vector, \code{gamma[k+1] = gamma(k)},
#'   \code{k = 0..n-1} (e.g. one column of \code{gamma_per_chain}, or
#'   \code{gamma_pooled}, from \code{\link{geyer_autocovariance}})
#' @return list with \code{sigma2}, \code{truncation_lag} (\code{M}), and
#'   \code{hit_cap} (logical: did the initial-monotone-sequence search reach
#'   the end of the available lags without finding a negative pair?)
#' @keywords internal
geyer_imse_from_gamma <- function(gamma) {
  lag_max <- length(gamma) - 1
  n_gamma <- lag_max %/% 2

  Gamma <- gamma[2 * (0:(n_gamma - 1)) + 1] + gamma[2 * (0:(n_gamma - 1)) + 2]

  M <- as.integer(n_gamma)
  neg <- which(Gamma < 0)
  if (length(neg) > 0) M <- neg[1] - 1L
  hit_cap <- (length(neg) == 0)

  if (M == 0) {
    return(list(sigma2 = -gamma[1], truncation_lag = 0L, hit_cap = hit_cap))
  }

  Gtrunc <- cummin(Gamma[seq_len(M)])

  list(sigma2 = -gamma[1] + 2 * sum(Gtrunc), truncation_lag = M, hit_cap = hit_cap)
}

#' Coordinate-wise asymptotic variance of parallel MCMC output
#'
#' Geyer's (1992) initial monotone sequence estimator, computed
#' independently per coordinate, pooled (globally centered and averaged)
#' across replicate chains.
#'
#' \code{se} is a crude standard error: the standard deviation of the single-chain estimates divided by
#' \code{sqrt(n_reps)}.
#'
#' @param chains list of \code{n_reps} numeric matrices, each \code{[n, d]}
#'   (same \code{n}, \code{d}), or a single \code{[n, d]} matrix (treated as
#'   \code{n_reps = 1}, in which case \code{se} is \code{NA})
#' @param coords column indices to compute; \code{NULL} (default) uses all
#'   columns
#' @return list with \code{sigma2}, \code{se}, \code{truncation_lag},
#'   \code{hit_cap} (each length \code{length(coords)}, from the POOLED
#'   estimate), \code{hit_cap_per_chain} (\code{[n_reps, length(coords)]},
#'   from the per-chain estimates underlying \code{se}), and \code{coords}
#' @export
get_asymptotic_variance <- function(chains, coords = NULL) {
  if (is.matrix(chains)) chains <- list(chains)
  n_reps <- length(chains)
  if (is.null(coords)) coords <- seq_len(ncol(chains[[1]]))
  n <- nrow(chains[[1]])

  compute_coord <- function(j) {
    x_mat <- vapply(chains, function(ch) ch[, j], numeric(n))
    ac <- geyer_autocovariance(x_mat)
    pooled <- geyer_imse_from_gamma(ac$gamma_pooled)
    per_chain <- lapply(seq_len(n_reps), function(c) geyer_imse_from_gamma(ac$gamma_per_chain[, c]))
    sigma2_per_chain <- vapply(per_chain, `[[`, numeric(1), "sigma2")
    list(sigma2 = pooled$sigma2, truncation_lag = pooled$truncation_lag, hit_cap = pooled$hit_cap,
         se = if (n_reps > 1) stats::sd(sigma2_per_chain) / sqrt(n_reps) else NA_real_,
         hit_cap_per_chain = vapply(per_chain, `[[`, logical(1), "hit_cap"))
  }
  results <- lapply(coords, compute_coord)

  hit_cap <- vapply(results, `[[`, logical(1), "hit_cap")
  if (any(hit_cap)) {
    warning(sprintf(
      "get_asymptotic_variance: Gamma(m) never went negative for %d/%d coordinate(s) (%s) within the available lag range (chain length %d) -- the initial-monotone-sequence truncation never fired there. sigma2 for those coordinates is very likely an UNDERESTIMATE; increase the chain length and re-check.",
      sum(hit_cap), length(coords), paste(coords[hit_cap], collapse = ", "), n), call. = FALSE)
  }

  list(sigma2 = vapply(results, `[[`, numeric(1), "sigma2"),
       se = vapply(results, `[[`, numeric(1), "se"),
       truncation_lag = vapply(results, `[[`, integer(1), "truncation_lag"),
       hit_cap = hit_cap,
       hit_cap_per_chain = sapply(results, `[[`, "hit_cap_per_chain"),
       coords = coords)
}
