library(llagcouplings)

# --------------------------------------------------
# Strided suffix sums, with geometric correction terms
# --------------------------------------------------

# Computes zero-indexed infinite series y[t] = sum_{i >= 0} x[t + i * L] using
# truncated sequence x, plus a correction term using geometric tail decay assumption
# x[t] ~ C * rho^t for large t, where C = x[T] / rho^T is estimated from the last
# element. This allows us to very accurately compute TVD bounds, variance bounds,
# etc. while only summing a finite number of terms.
corrected_strided_suffix_series <- function(x, L, rho) {
  t_max  <- length(x) - 1
  t      <- 0:t_max
  last_i <- floordiv(t_max - t, L)  # last_i[t] is the largest i s.t. t + i*L <= t_max
  i_star <- last_i + 1              # first out-of-range stride index
  t_star <- t + i_star * L          # first out-of-range stride point

  # C * rho^t_star = x[T] / rho^T * rho^t_star = x[T] * rho^(t_star - T)
  correction <- x[t_max + 1] * rho^(t_star - t_max) / (1 - rho^L)

  strided_suffix_sum(x, L) + correction
}

# Computes zero-indexed infinite series y[t] = sum_{i >= 0} (2i + 1) * x[t + i * L]
# using truncated sequence x, plus a correction term using geometric tail decay
# assumption x[t] ~ C * rho^t for large t, where C = x[T] / rho^T is estimated
# from the last element.
corrected_weighted_strided_suffix_series <- function(x, L, rho) {
  t_max  <- length(x) - 1
  t      <- 0:t_max
  last_i <- floordiv(t_max - t, L)  # last_i[t] is the largest i s.t. t + i*L <= t_max
  i_star <- last_i + 1              # first out-of-range stride index
  t_star <- t + i_star * L          # first out-of-range stride point

  rhoL       <- rho^L
  # C * rho^t_star / (1 - rho^L), with C * rho^t_star = x[T] * rho^(t_star - T)
  corr_base  <- x[t_max + 1] * rho^(t_star - t_max) / (1 - rhoL)
  correction <- corr_base * (2 * i_star + (1 + rhoL) / (1 - rhoL))

  sum_x  <- strided_suffix_sum(x, L)          # sum_{i >= 0} x[t + i * L]
  wsum_x <- weighted_strided_suffix_sum(x, L) # sum_{i >= 0} i * x[t + i * L]
  (2 * wsum_x + sum_x) + correction
}

# Weighted strided suffix sum: out[t] = sum_{i>=0} i * x[t + i * L]
weighted_strided_suffix_sum <- function(x, L) {
  n <- length(x)
  if (n <= L) return(numeric(n)) # only i=0 contributes, so all zeros
  # We use the identity: sum_{i>=0} i * x[t + i * L] = sum_{j>=1} sum_{i>=j} x[t + i * L],
  # i.e. output is strided suffix sum of {strided suffix sum with first L entries removed}
  sum_x <- strided_suffix_sum(x, L)
  strided_suffix_sum(c(tail(sum_x, -L), rep(0, L)), L)[1:n]
}
