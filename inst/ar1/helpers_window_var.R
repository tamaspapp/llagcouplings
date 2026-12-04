# ------------------------------------------------------------------------------
# Exact Var(H_{B:B+T-1}) for a fixed window length T and increasing burn-in B
# (AR(1) target N(0,1), f(x) = x, lag-L reflection-max coupling).
#
# Requires helpers_misc.R and helpers_moments.R to be sourced (working dir: inst/ar1).
#
# Notation. X is indexed from -L and Y from 0, so X_{t-L} and Y_t both have law pi_t. Then
#   Delta_t = X_t - Y_t,    F_t = X_{t-L} + DF_t,    DF_t = sum_{j >= 0} Delta_{t+jL},
#   F_{B:M} = (1/T) sum_{t=B}^{M} F_t,    M = B + T - 1.
# Since E[F_t] = 0,
#   Var(F_{B:M}) = T^{-2} sum_{s,u=B}^{M} E[F_s F_u].
#
# The one fact everything rests on (Markov property; both chains use the AR(1) kernel):
#   for U, V in {X, Delta} and a <= b,    E[U_a V_b] = rho^(b-a) E[U_a V_a].          (*)
# So every cross moment reduces to a power of rho times one of the "diagonal" moments
#   E_D2(t) = E[Delta_t^2]    or    E_XD(t) = E[X_t Delta_t],
# and E[F_s F_u] becomes a sum of geometric series over the stride-L grids s + jL, u + kL.
#
# Main entry points
#   window_ctx()      precompute the moment vectors for one (L, rho, initialization)
#   cross_moment_F()  E[F_s F_u] for s <= u
#   var_fixedT()      Var(H_{B:B+T-1}) for B = 0, ..., Bmax
# ------------------------------------------------------------------------------

# Moment vectors are indexed by time t, starting at t = `first`. at(v, t) reads v at times t,
# hiding R's 1-based offset, and returns 0 for times before `first` (empty strided sums).
time_vec <- function(values, first = 0) structure(values, first = first)
at <- function(v, t) {
  i <- t - attr(v, "first") + 1
  out <- numeric(length(t))
  out[i >= 1] <- v[i[i >= 1]]
  out
}

# All quantities that depend on (L, rho, mu0, sig0, start), for time indices up to N.
window_ctx <- function(L, rho, mu0, sig0, start, N) {
  rho_L <- rho^L

  # E_D2(t) = E[Delta_t^2] and its strided suffix sum  S_D2(t) = sum_{j >= 0} E_D2(t + jL),
  # the latter with a geometric-tail correction beyond t_max.
  t_max <- max(N + 2 * L + 2,
               auto_geo_decay_t(function(t) mean_diff_squared(t, mu0, sig0, L, rho, start), rho))
  E_D2 <- mean_diff_squared(0:t_max, mu0, sig0, L, rho, start)
  S_D2 <- corrected_strided_suffix_series(E_D2, L, rho)

  # E_XD(t) = E[X_t Delta_t] = (E[X_t^2] - E[Y_t^2] + E_D2(t)) / 2, where
  #   E[X_t^2] - E[Y_t^2] = kappa rho^(2t) (rho^(2L) - 1),    kappa = mu0^2 + sig0^2 - 1,
  # is written out to avoid cancelling two numbers close to 1.
  # For t < 0 (before Y starts) we *define*  E_XD(t) := rho^t E[X_t Delta_0],  so that (*) still
  # holds in the form E[X_t Delta_a] = rho^(a-t) E_XD(t) for t < 0 <= a. This removes all
  # special cases for early times (s < L or u < L) below.
  kappa <- mu0^2 + sig0^2 - 1
  t_pos <- 0:(N + L + 1)
  t_neg <- -L:-1
  E_XD <- time_vec(first = -L, c(
    rho^t_neg * mean_x_diff_prod(t_neg, rep(0, L), mu0, sig0, L, rho, start),
    0.5 * (kappa * rho^(2 * t_pos) * (rho^(2 * L) - 1) + E_D2[t_pos + 1])))

  # Strided prefix sums with decaying weights,
  #   P_h(t) = sum_{j >= 0, t - jL >= 0} rho^(jL) h(t - jL),    i.e.  P_h(t) = h(t) + rho^L P_h(t - L).
  # (All weights <= 1, unlike rho^(-t)-weighted cumulative sums, which amplify rounding error.)
  strided_prefix <- function(h) {
    out <- numeric(length(h))
    for (i in seq_along(h)) out[i] <- h[i] + if (i > L) rho_L * out[i - L] else 0
    time_vec(out)
  }

  list(L = L, rho = rho, rho_L = rho_L, kappa = kappa,
       E_D2 = time_vec(E_D2), S_D2 = time_vec(S_D2), E_XD = E_XD,
       P_D2 = strided_prefix(E_D2[t_pos + 1]),
       P_XD = strided_prefix(at(E_XD, t_pos)))
}

# E[F_s F_u] for elementwise s <= u (vectors). Write d = u - s = qL + r with 0 <= r < L.
# Expand F_s F_u = (X_{s-L} + DF_s)(X_{u-L} + DF_u) into four terms. Each is a sum of (*) over
# the grids a_j = s + jL (from DF_s) and b_k = u + kL (from DF_u), split by which index is smaller:
# the smaller side gives a strided prefix sum P, the larger side a geometric series in rho^L.
cross_moment_F <- function(s, u, ctx) {
  L <- ctx$L; rho <- ctx$rho; rho_L <- ctx$rho_L
  d <- u - s; q <- d %/% L; r <- d %% L

  # (1) + (2)   E[X_{s-L} X_{u-L}] + E[X_{s-L} DF_u]  =  rho^d E[X_{s-L} F_s],  with
  #   E[X_{s-L} F_s] = E[X_{s-L}^2] + E[X_{s-L} Delta_s] / (1 - rho^L)
  #                  = (1 + kappa rho^(2s)) + rho^L E_XD(s - L) / (1 - rho^L).
  E_XF_diag <- 1 + ctx$kappa * rho^(2 * s) + rho_L * at(ctx$E_XD, s - L) / (1 - rho_L)
  term_12 <- rho^d * E_XF_diag

  # (3)   E[DF_s X_{u-L}] = sum_j E[Delta_{a_j} X_b],  b = u - L.
  #   a_j <= b  (j < q):  rho^(b - a_j) E_XD(a_j)  ->  rho^r [P_XD(s + (q-1)L) - rho^(qL) P_XD(s - L)]
  #   a_j >  b  (j >= q): rho^(a_j - b) E_XD(b)    ->  E_XD(b) rho^(L-r) / (1 - rho^L)
  # (For q = 0 the first part vanishes, as it should.)
  term_3 <- rho^r * (at(ctx$P_XD, s + (q - 1) * L) - rho^(q * L) * at(ctx$P_XD, s - L)) +
    at(ctx$E_XD, u - L) * rho^(L - r) / (1 - rho_L)

  # (4)   E[DF_s DF_u] = sum_{j,k} E[Delta_{a_j} Delta_{b_k}].
  #   a_j <= b_k:  summing over k first, (rho^r / (1 - rho^L)) *
  #                [P_D2(s + qL) - rho^((q+1)L) P_D2(s - L)  +  S_D2(s + (q+1)L)]
  #                   (j <= q: prefix sum)                       (j > q: suffix sum)
  #   a_j >  b_k:  S_D2(u) rho^(L-r) / (1 - rho^L)
  term_4 <- (rho^r * (at(ctx$P_D2, s + q * L) - rho^((q + 1) * L) * at(ctx$P_D2, s - L) +
                        at(ctx$S_D2, s + (q + 1) * L)) +
               at(ctx$S_D2, u) * rho^(L - r)) / (1 - rho_L)

  term_12 + term_3 + term_4
}

# Var(H_{B:B+T-1}) for B = 0..Bmax. With V(B) = sum_{s,u in [B, B+T-1]} E[F_s F_u],
#   V(B) = V(B+1) + contribution(B, [B, B+T-1]) - contribution(B+T, [B+1, B+T]),
# where contribution(s, I) = 2 sum_{u in I} E[F_s F_u] - E[F_s^2] is the change in V when s
# enters or leaves I. We slide backward from B = Bmax, where V is smallest: sliding forward
# would amplify rounding errors by V(0) / V(B), which can be ~1e5.
var_fixedT <- function(L, Bmax, T, rho, mu0, sig0, start) {
  ctx <- window_ctx(L, rho, mu0, sig0, start, N = Bmax + T)
  contribution <- function(s, window) {
    pairs <- cross_moment_F(pmin(s, window), pmax(s, window), ctx)
    2 * sum(pairs) - cross_moment_F(s, s, ctx)
  }
  V <- numeric(Bmax + 1)
  for (t in Bmax:(Bmax + T - 1)) V[Bmax + 1] <- V[Bmax + 1] + contribution(t, Bmax:t)
  for (B in rev(seq_len(Bmax)) - 1) {
    V[B + 1] <- V[B + 2] + contribution(B, B:(B + T - 1)) - contribution(B + T, (B + 1):(B + T))
  }
  V / T^2
}
