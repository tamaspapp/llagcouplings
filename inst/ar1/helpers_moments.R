library(llagcouplings)
library(pbivnorm)

# Source helpers_misc.R first.

# --------------------------------------------------
# Survivor function of meeting times P(tau > t)
# --------------------------------------------------

# Bivariate normal probability P(Z1 < h, Z2 < k) under Z1, Z2 ~ N(0,1) with
# correlation rho
bvn <- function(h, k, rho) pbivnorm::pbivnorm(h, k, rho)

hitting_surv_bm_gauss <- function(t, mu, sig) {
  h   <- mu / sig
  k   <- mu / sqrt(t + sig^2)
  rho <- sig / sqrt(t + sig^2)
  # Below is equivalent to 2 * bvn(h, k, rho) + 2 * bvn(-h, -k, rho) - 1
  out <- 4 * bvn(h, k, rho) - 2 * pnorm(h) - 2 * pnorm(k) + 1
  # In the far tail the cancellation above leaves ~1e-16 absolute noise (non-monotone in t); there we use the
  # leading-order term S = sqrt(2 / (pi t)) E|X_0|, whose relative error is O((mu^2 + sig^2) / t)
  far <- (mu^2 + sig^2) / t < 1e-10
  mean_abs <- sig * sqrt(2 / pi) * exp(-h^2 / 2) + mu * (1 - 2 * pnorm(-h))  # E|X_0|, X_0 ~ N(mu, sig^2)
  out[far] <- sqrt(2 / (pi * t[far])) * mean_abs
  out
}

hitting_surv_bm_delta <- function(t, x) pchisq(x^2 / t, df = 1)  # P(|Z| < |x| / sqrt(t)), without cancellation

# Correlation between X_0 (after its L solo steps) and Y_0 for a Gaussian initial coupling:
# "indep" = 0, "w2-optimal" = 1 (optimal transport map), "corr:<c>" = correlation c, i.e.
#   Y_0 = mu_y + c * (sig_y / sig_x) * (X_0 - mu_x) + sig_y * sqrt(1 - c^2) * Z,  Z ~ N(0,1) independent.
# NA for any other start type.
start_corr <- function(start) {
  if (start == "indep") 0
  else if (start == "w2-optimal") 1
  else if (grepl("^corr:", start)) as.numeric(sub("^corr:", "", start))
  else NA_real_
}

surv_fun <- function(ts, mu0, sig0, L, rho, start = "indep") {
  sig_x    <- sqrt(sig0^2 * rho^(2*L) + 1 - rho^(2*L))
  sig_y    <- sig0
  mu_diff  <- mu0 * (1 - rho^L)
  delta_t  <- -2 * log(rho)
  sig_diff <- switch(start,
                     "indep"      = sqrt(sig_x^2 + sig_y^2),
                     "w2-optimal" = abs(sig_x - sig_y),
                     "reflected"  = sig_x + sig_y,
                     {
                       c_xy <- start_corr(start)
                       if (is.na(c_xy)) stop("Start not implemented.")
                       sqrt(max(sig_x^2 + sig_y^2 - 2 * c_xy * sig_x * sig_y, 0))
                     }
  )
  us <- ts * delta_t
  rv <- if (sig_diff == 0)
    hitting_surv_bm_delta(4 * expm1(us), mu_diff)
  else
    hitting_surv_bm_gauss(4 * expm1(us), mu_diff, sig_diff)
  pmin(pmax(rv, 0), 1) # Clean up any numerical noise
}

# --------------------------------------------------
# Moments
# --------------------------------------------------

# Marginal first moment E[Y_t] = E[X_{t-L}]
marginal_mean <- function(t, mu0, rho) mu0 * rho^t
# Marginal variance Var[Y_t] = Var[X_{t-L}]
marginal_var <- function(t, sig0, rho) sig0^2 * rho^(2 * t) + 1 - rho^(2 * t)
# Marginal second moment E[Y_t^2] = E[X_{t-L}^2]
marginal_2nd_moment <- function(t, mu0, sig0, rho) marginal_mean(t, mu0, rho)^2 + marginal_var(t, sig0, rho)

# E[Delta_t^2] = E[(X_t - Y_t)^2]
.mean_diff_squared <- function(t, mu0, sig0, L, rho, start) {
  mu_x0 <- marginal_mean(L, mu0, rho)
  mu_y0 <- marginal_mean(0, mu0, rho)
  sig_x0 <- sqrt(marginal_var(L, sig0, rho))
  sig_y0 <- sqrt(marginal_var(0, sig0, rho))
  
  mu_diff <- mu_x0 - mu_y0
  if (start == "indep") {
    sd_diff <- sqrt(sig_x0^2 + sig_y0^2)
  } else if (start == "w2-optimal") {
    sd_diff <- abs(sig_x0 - sig_y0)
  } else if (!is.na(start_corr(start))) {
    sd_diff <- sqrt(max(sig_x0^2 + sig_y0^2 - 2 * start_corr(start) * sig_x0 * sig_y0, 0))
  } else {
    stop(paste("Starting condition", start, "is not implemented."))
  }

  if (t == 0) {
    if (sd_diff < 1e-9) return(mu_diff^2)
    return(mu_diff^2 + sd_diff^2)
  }
  
  sig2 <- 1 - rho^(2 * t)
  cc <- 0.5 * rho^t / sqrt(sig2)
  if (sd_diff < 1e-9) return(mu_diff^2 * rho^(2 * t))
  if (cc * max(abs(mu_diff), sd_diff, 1) < 1e-10) return(0) # Guard against catastrophic cancellation when c is tiny
  
  # Closed form for Ef(mu, sigma, c) := E[f(c|D|)], D ~ N(mu, sigma^2),
  # where f(alpha) = 4(alpha^2+1)(2 Phi(alpha) - 1) + 8 alpha phi(alpha).
  # E[f(c|D|)] = 8 c^2 A1 + 8 A2 - 4 c^2 (mu^2 + sigma^2) - 4 + 8 c B, constants below
  Ef <- function(mu, sigma, c) {
    # Derived using sympy, checked against `integrate(...)` to machine precision
    a <- c * mu; b <- c * sigma
    omega <- sqrt(1 + b^2)
    h <- -mu / sigma
    L_const <- omega * h + a * b / omega
    phi_aw <- dnorm(a / omega)
    
    # I_j = int_h^inf z^j Phi(a + b z) phi(z) dz, j = 0, 1, 2
    I0 <- pnorm(a / omega) - pbivnorm::pbivnorm(h, a / omega, rho = -b / omega)
    J1 <- phi_aw / omega * pnorm(-L_const)
    I1 <- dnorm(h) * pnorm(a + b * h) + b * J1
    Kint <- phi_aw * (dnorm(L_const) / omega^2 - (a * b / omega^3) * pnorm(-L_const))
    I2 <- I0 + h * dnorm(h) * pnorm(a + b * h) + b * Kint
    
    # E[D^j Phi(cD)], unrestricted
    P <- pnorm(a / omega)
    Q <- (b / omega) * phi_aw
    R <- P - (a * b^2 / omega^3) * phi_aw
    U0 <- P
    U2 <- mu^2 * P + 2 * mu * sigma * Q + sigma^2 * R
    
    # E[D^j Phi(cD) 1{D >= 0}]
    T0 <- I0
    T2 <- mu^2 * I0 + 2 * mu * sigma * I1 + sigma^2 * I2
    
    # S_j = E[D^j sgn(D) Phi(cD)] = 2 T_j - U_j
    S0 <- 2 * T0 - U0
    S2 <- 2 * T2 - U2
    
    # M_j = E[D^j sgn(D)]
    a_std <- mu / sigma
    M0 <- 2 * pnorm(a_std) - 1
    M2 <- (mu^2 + sigma^2) * M0 + 2 * mu * sigma * dnorm(a_std)
    
    # A_j = E[D^j Phi(c|D|)]
    A1 <- 0.5 * (mu^2 + sigma^2) - 0.5 * M2 + S2
    A2 <- 0.5 - 0.5 * M0 + S0
    
    # B = E[|D| phi(c D)], complete the square
    s <- sigma / omega
    J_pos <- function(nu) {
      m <- nu / omega^2
      K <- dnorm(c * nu / omega) / omega
      mos <- nu / (sigma * omega)
      K * (m * pnorm(mos) + s * dnorm(mos))
    }
    B <- J_pos(mu) + J_pos(-mu)
    
    8 * c^2 * A1 + 8 * A2 - 4 * c^2 * (mu^2 + sigma^2) - 4 + 8 * c * B
  }

  sig2 * Ef(mu_diff, sd_diff, cc)
}
mean_diff_squared <- function(t, mu0, sig0, L, rho, start) vapply(t, function(t) .mean_diff_squared(t, mu0, sig0, L, rho, start), numeric(1))

# E[X_t * Y_s], where t >= -L, s >= 0.
.mean_cross_prod <- function(t, s, mu0, sig0, L, rho, start) {
  if (t < -L) stop("Not implemented for t < -L. (The indexing of X starts at t=-L.)")
  if (s < 0)  stop("Not implemented for s < 0. (The indexing of Y starts at s=0.)")
  
  if (t >= 0) {
    # For t>=0, E[X_t * Y_s] = rho^abs(s - t) * E[X_min(s,t) * Y_min(s,t)] using Markov property
    # Further, evaluate E[X_r * Y_r] = -0.5 * E[(X_r - Y_t)^2] + 0.5 * E[X_r^2] + 0.5 * E[Y_r^2]
    min_st <- min(s, t)
    return(0.5 * rho^abs(s - t) *
             (marginal_2nd_moment(min_st + L, mu0, sig0, rho) +
                marginal_2nd_moment(min_st, mu0, sig0, rho) -
                mean_diff_squared(min_st, mu0, sig0, L, rho, start)))
  } else {
    # For t < 0, E[X_t * Y_s] = E[X_t * Y_0] * rho^s using Markov property, since t < 0 <= s.
    # The term E[X_t * Y_0] depends on the initialization.
    if (start == "indep") {
      # E[X_t * Y_0] = E[X_t] * E[Y_0] 
      return(rho^s * marginal_mean(t + L, mu0, rho) * marginal_mean(0, mu0, rho))
    } else if (start == "w2-optimal") {
      # E[X_t * Y_0] = E[X_t * (a * X_0 + b)], with constants (a, b) from optimal transport map
      a <- sqrt(marginal_var(0, sig0, rho) / marginal_var(L, sig0, rho))
      b <- marginal_mean(0, mu0, rho) - a * marginal_mean(L, mu0, rho)
      return(rho^(s-t) * a * marginal_2nd_moment(t + L, mu0, sig0, rho) + rho^s * b * marginal_mean(t + L, mu0, rho))
    } else if (!is.na(start_corr(start))) {
      # Gaussian coupling with correlation c: Y_0 = a * X_0 + b + independent noise, with a = c * (OT slope)
      a <- start_corr(start) * sqrt(marginal_var(0, sig0, rho) / marginal_var(L, sig0, rho))
      b <- marginal_mean(0, mu0, rho) - a * marginal_mean(L, mu0, rho)
      return(rho^(s-t) * a * marginal_2nd_moment(t + L, mu0, sig0, rho) + rho^s * b * marginal_mean(t + L, mu0, rho))
    } else {
      stop(paste("Starting condition", start, "is not implemented."))
    }
  }
}
mean_cross_prod <- Vectorize(.mean_cross_prod, c("t", "s"))

# E[X_t * Delta_s] = E[X_t * (X_s - Y_s)]
.mean_x_diff_prod <- function(t, s, mu0, sig0, L, rho, start) {
  # E[X_t * X_s] - [X_t * Y_s]
  rho^abs(s - t) * marginal_2nd_moment(min(t, s) + L, mu0, sig0, rho) - 
    .mean_cross_prod(t, s, mu0, sig0, L, rho, start)     
}
mean_x_diff_prod <- Vectorize(.mean_x_diff_prod, c("t", "s"))


# --------------------------------------------------
# Variance calculations
# --------------------------------------------------

### Get {Var(F_{t})}_{t=0}^m for test function f(x) = x using the relation
###    Var(F_{t}) = E[F_{t}^2],
### plus analytical manipulations.
var_singleterm_ar1_exact <- function(L, M, rho, mu0, sig0, start = "indep", t_min_geo_decay=NULL) {

  rhoL <- rho^L
  # ------------------------------------------------------------------
  # EDeltaF2[t+1] = E[DeltaF_t^{odot 2}] = sum_{i>=0} E[Delta_{t+iL}^2] for
  # t = 0:M, via truncation + geometric correction.
  # ------------------------------------------------------------------
  # If not supplied, detect the truncation point automatically (see auto_geo_decay_t).
  if (is.null(t_min_geo_decay))
    t_min_geo_decay <- auto_geo_decay_t(function(t) mean_diff_squared(t, mu0, sig0, L, rho, start), rho)
  t_min <- max(M, t_min_geo_decay) # Artificially increase the range of summation to improve accuracy.
  EDelta2 <- mean_diff_squared(0:t_min, mu0, sig0, L, rho, start) # E[Delta_{t}^2]
  EDeltaF2 <- corrected_strided_suffix_series(EDelta2, L, rho)

  # ------------------------------------------------------------------
  # E[F_t^2] = E[X_{t-L}^2] + 2 * E[X_{t-L} * Delta_t] / (1 - rhoL)
  #            + (1 + rhoL) / (1 - rhoL) * E[DeltaF_t^{o2}],
  # using Markov property and formula for E[DeltaF_t^2.
  # ------------------------------------------------------------------
  EF2 <- function(t)
    marginal_2nd_moment(t, mu0, sig0, rho) +
    2 / (1 - rhoL) * mean_x_diff_prod(t - L, t, mu0, sig0, L, rho, start) +
    (1 + rhoL) / (1 - rhoL) * EDeltaF2[t + 1]

  EF2(0:M)
}


### Get {Var(F_{t:m})}_{t=0}^m for test function f(x) = x using the relation
###    Var(F_{t:m} = E[F_{oplus t:m}^2] / (m-t+1)^2,
### evaluating {E[F_{oplus t:m}^2]}_{t=0}^m using a backward recursion 
### based on analytical manipulations (Algorithm 2 in the paper.
###
### Inputs: m, L, rho, mu0, sig0, 
###         start: "indep" or "w2-optimal"
###
### Calls:
###   mean_diff_squared(t, ...)          -> E[Delta_t^2]
###   mean_x_diff_prod(t, s, ...)        -> E[X_t * Delta_s]   (X-index t >= -L, Y-index s >= 0)
###   marginal_2nd_moment(t, ...)        -> E[X_t^2]           (X-index t >= -L)
###   corrected_strided_suffix_series    -> sum_{i>=0} x[t + i*L]  with geometric tail correction
###
var_timeavg_ar1_exact <- function(L, M, rho, mu0, sig0, start = "indep",
                                  t_geo_decay = NULL, # Extend range for extra accuracy calculation of EDeltaF2; NULL = detect automatically (see auto_geo_decay_t)
                                  cache=NULL) {      # Optional: cache for expensive quantities
  mL   <- M - L
  rhoL <- rho^L

  # E[Delta_t^2]
  if(!is.null(cache$ED2)) { # Optionally, load this from an external cache
    ED2_vec <- cache$ED2
  } else {
    if (is.null(t_geo_decay))
      t_geo_decay <- auto_geo_decay_t(function(t) mean_diff_squared(t, mu0, sig0, L, rho, start), rho)
    t_min <- max(M, t_geo_decay) # Extend range for accuracy in EDeltaF2 calculation below
    ED2_vec <- mean_diff_squared(0:t_min, mu0, sig0, L, rho, start)
  }
  ED2 <- function(t) ED2_vec[t +1] # mean_diff_squared(t, mu0, sig0, L, rho, start)

  # EDeltaF2[t+1] = E[DeltaF_t^{odot2}] = \sum_{j>=0} E[\Delta{t+jL}^2]
  EDeltaF2_vec <- if(!is.null(cache$EDeltaF2)) cache$EDeltaF2 else corrected_strided_suffix_series(ED2_vec, L, rho)
  EDeltaF2 <- function(t) EDeltaF2_vec[t +1]

  # E[X_t^2] = E[Y_{t+L}^2] 
  EY2_vec <- if(!is.null(cache$EY2)) cache$EY2 else marginal_2nd_moment(0:(M+L), mu0, sig0, rho)
  EX2 <- function(t) EY2_vec[t+L+1]

  # E[X_t * Delta_s]
  # EXD <- function(t, s) mean_x_diff_prod(t, s, mu0, sig0, L, rho, start)
  EXD <- function(t, s) {
    if (t >= 0) {
      # Use Markov property: E[X_t * X_s] - E[X_t * Y_s] = rho^abs(s-t) * (E[X_min^2] - E[X_min * Y_min]) where min=min(s,t)
      # Then: E[X_t^2] - E[X_t * Y_t] = 0.5 * (E[X_t^2] - E[Y_t^2] + E[(X_t - Y_t)^2]),
      # and E[Y_min^2] = E[X_{min-L}^2] = EX2(min_st - L) (Y's marginal lags X's by L).
      min_st <- min(s, t)
      0.5 * rho^abs(s-t) * (EX2(min_st) - EX2(min_st-L) + ED2(min_st))
    } else {
      .mean_x_diff_prod(t, s, mu0, sig0, L, rho, start)
    }
  }

  # E[F_t^2] = E[X_{t-L}^2] + 2/(1-rhoL) * E[X_{t-L}*Delta_t] + (1+rhoL)/(1-rhoL) * E[DeltaF_t^{o2}]
  EF2 <- function(t) EX2(t-L) + 2/(1-rhoL) * EXD(t-L, t) + (1+rhoL)/(1-rhoL) * EDeltaF2(t)

  # V[t+1]  = E[F_{oplus t:M}^2],  CD[t+1] = C_t + D_t  (1-indexed storage)
  V  <- numeric(M + 1)
  CD <- numeric(M + 1)
  V[M + 1] <- EF2(M)
  RS <- 0  # R_t + S_t (scalar carry, updated in place)

  if (M > 0)
  for (t in (M-1):0) {
    ti <- t + 1L  # Storage index "ti" corresponds to time "t"
    
    # ------------------------------------------------------------------
    # AB = E[X_{t-L} * F_{oplus(t+1):M}]
    #    = rho*(1-rho^(M-t))/(1-rho) * (E[X_{t-L}^2] + E[X_{t-L}*Delta_t]/(1-rhoL))
    g  <- rho * (1 - rho^(M - t)) / (1 - rho)
    # ------------------------------------------------------------------
    AB <- g * (EX2(t-L) + EXD(t-L, t) / (1-rhoL))
    
    # ------------------------------------------------------------------
    # RS = R_t + S_t, updated via O(1) recursion
    # RS_t = E[X_{t-L+1} * Delta_t] + rho^(L-1) * E[DeltaF_{t+1}^{odot2}] + RS_{t+1}/rho
    #        - 1{t<mL} * (E[X_{t+1} * Delta_{t+1}] + E[DeltaF_{t+L+1}^{odot2}]) / rho
    # ------------------------------------------------------------------
    RS <- EXD(t-L+1, t) + rho^(L-1) * EDeltaF2(t+1) + RS/rho
    if (t < mL)
      RS <- RS - (EXD(t+1, t+1) + EDeltaF2(t + L + 1)) / rho
    
    # ------------------------------------------------------------------
    # CD = E[DeltaF_t * F_{oplus(t+1):M}], via recursion in steps of L
    # C_t = RS/(1-rhoL) + g_far * (E[X_t*Delta_t] + C_{t+L}) 1{t<mL}
    # D_t = RS/(1-rhoL) + g_near * E[DeltaF_t^{odot2}]
    #                   + g_far * (rhoL/(1-rhoL) * E[Delta_t^2] + D_{t+L}) 1{t<mL}
    # ------------------------------------------------------------------
    g_near <- rho * (1 - rho^min(L, M-t)) / (1-rho) / (1-rhoL)
    g_far  <- rho * (1 - rho^(M-L-t))     / (1-rho)
    CD[ti] <- RS / (1-rhoL) + g_near * EDeltaF2(t)
    if (t < mL)
      CD[ti] <- CD[ti] + CD[ti+L] + g_far * (EXD(t, t) + rhoL/(1-rhoL) * ED2(t))

    V[ti] <- EF2(t) + 2*(AB + CD[ti]) + V[ti+1]
  }

  V / ((M+1):1)^2
}




# --------------------------------------------------
# Automatic truncation point for the geometric-tail correction
# --------------------------------------------------

# corrected_strided_suffix_series() (and callers that build its input sequence,
# e.g. mean_diff_squared()/surv_fun()) assume x[t] ~ C * rho^t for t past some
# truncation point. This holds asymptotically (geometric decay at rate rho is
# the spectral-gap rate of the coupling), but the sequence can take a long time
# to settle into that regime -- e.g. for large sig0 or rho close to 1, where a
# fixed truncation constant like t_geo_decay=100 badly underestimates how far
# out the tail actually needs to be evaluated.
#
# This detects the truncation point automatically: it doubles a candidate t
# until a trailing window of `window` consecutive values of x, once divided by
# rho^t, agree with each other to within relative tolerance `tol` -- i.e. until
# x[t] really does look like C * rho^t over that window, not just at one point.
#
# seq_fun: vectorized function t -> x[t] (e.g. function(t) mean_diff_squared(t, ...))
auto_geo_decay_t <- function(seq_fun, rho, tol = 1e-6, t_start = 64, window = 8,
                             growth = 2, max_iter = 40, t_cap = 2^22) {
  stopifnot(rho > 0, rho < 1, window >= 2, t_start >= window)
  t <- t_start
  log_rho <- log(rho)
  for (i in seq_len(max_iter)) {
    idx  <- (t - window + 1):t
    x    <- seq_fun(idx)
    # Some sequences (e.g. mean_diff_squared's catastrophic-cancellation guard)
    # hard-underflow to exactly 0 once the true value is negligible, rather than
    # decaying smoothly through it. That's not a failure to converge -- a window
    # of exact zeros means the tail contributes nothing further, so accept it.
    if (all(x == 0)) return(t)
    logC <- log(abs(x)) - idx * log_rho  # implied log(C) if x[t] = C * rho^t exactly
    spread <- diff(range(logC))
    if (is.finite(spread) && spread < tol) return(t)
    if (t >= t_cap) {
      warning(sprintf(
        "auto_geo_decay_t: geometric-tail convergence not detected by t=%d (spread=%.2e > tol=%.2e); proceeding with this truncation anyway.",
        t, spread, tol))
      return(t)
    }
    t <- min(t * growth, t_cap)
  }
  t
}
