# Tail model past big_t (methods paper, Section 3.2):
#   E[Delta_t^2] = C_2 rho_2^(2t),   E[Delta_u Delta_{u+k}] = E[Delta_u^2] c_k,   c_k = sum_j w_1[j] rho_1[j]^k, w_1 >= 0.

#' Fits the tail model past `big_t`: `(C_2, rho_2)` by [fit_l2()], the interaction `(rho_1, w_1)` by [fit_interaction()].
#'
#' @param n_rates `"grid"` (default; non-negative mixture over a fixed grid of rates, see [fit_interaction()]) or 1 (single rate).
#' @param r_min Lags k are used while at least `r_min` replicates are alive at `big_t + k`.
#' @param min_exceedances Errors out if fewer replicates have tau > big_t.
#' @export
fit_geom_tail_params <- function(Deltas_list, taus, big_t, n_rates = "grid", r_min = 20, min_exceedances = 5L) {
  if (sum(taus > big_t) < min_exceedances)
    stop(sprintf("Only %d replicate(s) exceed big_t = %d (need %d).", sum(taus > big_t), big_t, min_exceedances))
  fit_tail_from_stats(get_tail_stats(Deltas_list, taus, big_t, r_min), n_rates)
}

#' Per-replicate tail statistics, for replicates (rows) with tau > big_t; zero rows otherwise.
#' `Sq[r, j] = Delta_{big_t+j-1}^2`, `Lag[r, k+1] = sum_{u >= big_t} Delta_u Delta_{u+k}` for lags `k` with
#' `R[k+1] = #{tau > big_t + k} >= r_min`. Column means (or reweighted means) are the pooled statistics.
#' @export
get_tail_stats <- function(Deltas_list, taus, big_t, r_min = 20) {
  ts <- big_t:(max(taus) - 1)
  R <- rev(cumsum(rev(tabulate(taus - big_t, length(ts)))))
  K <- sum(R >= r_min) - 1
  if (K < 1) stop(sprintf("Fewer than %d replicates alive at big_t + 1.", r_min))
  Sq <- matrix(0, length(Deltas_list), length(ts)); Lag <- matrix(0, length(Deltas_list), K + 1)
  for (r in which(taus > big_t)) {
    x <- Deltas_list[[r]][(big_t + 1):min(taus[r], length(Deltas_list[[r]]))]
    l <- length(x); nf <- nextn(2 * l); m <- min(l, K + 1)
    Sq[r, seq_len(l)] <- x^2
    Lag[r, seq_len(m)] <- Re(fft(Mod(fft(c(x, numeric(nf - l))))^2, inverse = TRUE))[seq_len(m)] / nf
  }
  list(big_t = big_t, ts = ts, Sq = Sq, Lag = Lag, R = R[seq_len(K + 1)])
}

# Tail fit from (reweighted) pooled statistics; w = replicate weights summing to 1.
fit_tail_from_stats <- function(stats, n_rates = "grid", w = rep(1 / nrow(stats$Sq), nrow(stats$Sq))) {
  l2 <- fit_l2(stats$ts, drop(crossprod(stats$Sq, w)), stats$big_t)
  c(l2, fit_interaction(drop(crossprod(stats$Lag, w)), stats$R, l2$rho_2, n_rates))
}

#' NLS fit of `E[Delta_t^2] = C_2 rho_2^(2t)` to the Monte Carlo means `sq` at `ts >= big_t`.
#' @export
fit_l2 <- function(ts, sq, big_t) {
  x <- 2 * (ts - big_t)
  co <- coef(minpack.lm::nls.lm(.geom_decay_start(x, sq), fn = function(p) p[["a"]] * exp(p[["b"]] * x) - sq,
                                control = minpack.lm::nls.lm.control(maxiter = 200)))
  rho_2 <- exp(co[["b"]])
  if (!(is.finite(rho_2) && rho_2 > 0 && rho_2 < 1)) stop(sprintf("L2 fit does not decay (rho_2 = %.6g).", rho_2))
  list(big_t = big_t, C_2 = co[["a"]] * rho_2^(-2 * big_t), rho_2 = rho_2)
}

#' Weighted least-squares fit of `c_k = lag_sums[k+1] / lag_sums[1]`, k >= 1, by `sum_j w_1[j] rho_1[j]^k`,
#' weights `R` (replicates alive at lag k), rates capped at `rho_2` (Cauchy-Schwarz).
#' `n_rates = 1`: a single rate. `n_rates = "grid"`: non-negative weights over `n_grid` rates with `1 - rho_1`
#' log-spaced from `1 - rho_2` to 0.95, by non-negative
#' least squares with the weights summing to one exactly. Only rates with positive weight are returned.
#' @references Lawson, C. L. and Hanson, R. J. (1995). Linear least squares with linear inequality constraints. In
#'   Solving Least Squares Problems, Chapter 23, pp. 158--173. SIAM. \doi{10.1137/1.9781611971217.ch23}
#' @export
fit_interaction <- function(lag_sums, R, rho_2, n_rates = "grid", n_grid = 40) {
  k <- seq_along(lag_sums)[-1] - 1; ck <- lag_sums[-1] / lag_sums[1]; v <- R[-1] / sum(R[-1])
  if (isTRUE(n_rates == 1)) return(list(rho_1 = optimize(function(r) sum(v * (ck - r^k)^2), c(1e-8, rho_2))$minimum, w_1 = 1))
  if (!isTRUE(n_rates == "grid")) stop("n_rates must be 1 or \"grid\".")
  r <- 1 - exp(seq(log(1 - rho_2), log(0.95), length.out = n_grid))
  # For sum(w) = 1, A w - y = (A - y 1') w: NNLS of [A - y 1'; 1'] w ~ [0; 1], rescaled to sum 1, is the exact
  # minimiser over the simplex (the last row only fixes the scale of w).
  sv <- sqrt(v); A <- sv * outer(k, r, function(k, r) r^k); y <- sv * ck
  w <- .nnls(rbind(A - y, 1), c(numeric(length(y)), 1))
  list(rho_1 = r[w > 0], w_1 = w[w > 0] / sum(w))
}

# Non-negative least squares, min |A x - y| s.t. x >= 0: active-set algorithm NNLS of Lawson and Hanson (1995),
# Solving Least Squares Problems, SIAM, Chapter 23 [lawson1995linear].
.nnls <- function(A, y, tol = 1e-12) {
  n <- ncol(A); x <- numeric(n); P <- logical(n)
  repeat {
    g <- drop(crossprod(A, y - A %*% x))
    if (all(P) || max(g[!P]) <= tol) break
    P[which(!P)[which.max(g[!P])]] <- TRUE
    repeat {
      z <- numeric(n); z[P] <- qr.solve(A[, P, drop = FALSE], y)
      if (all(z[P] > 0)) { x <- z; break }
      j <- P & z <= 0; x <- x + min(x[j] / (x[j] - z[j])) * (z - x); P <- P & x > tol; x[!P] <- 0
    }
  }
  x
}

# Starting value (a, b) for a * exp(b * x): log-linear regression through the positive points.
.geom_decay_start <- function(x, y) {
  pos <- which(y > 0)
  if (length(pos) < 2) return(c(a = mean(y), b = -0.01))
  b <- unname(lm.fit(cbind(1, x[pos]), log(y[pos]))$coefficients[2])
  if (!is.finite(b) || b >= 0) b <- -0.01
  c(a = y[pos[1]] * exp(-b * x[pos[1]]), b = b)
}
