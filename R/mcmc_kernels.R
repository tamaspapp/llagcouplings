# ------------------------------------------------------------------------------
# MCMC kernels
# ------------------------------------------------------------------------------

# Reflection-maximal coupling of N(m1, Sigma) and N(m2, Sigma) with covariance
# Sigma = scale^2 * A %*% t(A). Passing `scale` is equivalent to passing A * scale, without rescaling the matrix.
reflmax_coupling <- function(m1, m2, A, upper.tri=FALSE, scale=1) {
  p <- length(m1)

  if (all(m1 == m2)) {
    x <- m1 + scale * drop(A %*% rnorm(p))
    return(list(x = x, y = x, coupled = TRUE))
  }

  # O(d^2) Cholesky solve
  z <- (if(upper.tri) backsolve(A, m1 - m2) else forwardsolve(A, m1 - m2)) / scale
  e <- z / sqrt(sum(z^2))

  xdot <- rnorm(p)
  x <- m1 + scale * drop(A %*% xdot)

  coupled <- log(runif(1)) < -0.5 * sum((xdot + z)^2) + 0.5 * sum(xdot^2)

  if (coupled) {
    y <- x
  } else {
    ydot <- xdot - 2 * sum(xdot * e) * e
    y <- m2 + scale * drop(A %*% ydot)
  }

  list(x = x, y = y, coupled = coupled)
}


# ------------------------------------------------------------------------------
# MALA
# ------------------------------------------------------------------------------

# The proposal covariance is scale^2 * L %*% t(L). Passing `scale` (e.g. a random step-size multiplier) is equivalent to
# passing L * scale, but avoids rescaling the matrix on every call.
#'@export
mala.single_kernel <- function(state, logpdf_and_grad, L, scale = 1) {
  x <- state$position
  if(is.null(state$logpdf) || is.null(state$grad)) {
    evals <- logpdf_and_grad(x)
    state$logpdf <- evals$logpdf
    state$grad <- evals$grad
  }

  logpi_x <- state$logpdf
  grad_x <- state$grad

  p <- length(x)

  Sigma_grad_x <- scale^2 * drop(L %*% drop(grad_x %*% L))
  mean_x <- x + 0.5 * Sigma_grad_x
  z <- rnorm(p)
  xp <- mean_x + scale * drop(L %*% z)

  evals <- logpdf_and_grad(xp)
  logpi_xp <- evals$logpdf
  grad_xp <- evals$grad

  Sigma_grad_xp <- scale^2 * drop(L %*% drop(grad_xp %*% L))

  # Titsias' closed-form log q(x|xp) - log q(xp|x) = h(x,xp) - h(xp,x)
  log_ratio_q <- 0.5 * sum((grad_x + grad_xp) * (x - xp)) -
    0.125 * (sum(grad_xp * Sigma_grad_xp) - sum(grad_x * Sigma_grad_x))

  log_u <- log(runif(1))
  acc <- log_u <= (logpi_xp - logpi_x) + log_ratio_q

  if (acc) list(position = xp, logpdf = logpi_xp, grad = grad_xp, accepted = TRUE)
  else { state$accepted <- FALSE; state } # (same as modifyList(state, list(accepted = FALSE)), without its overhead)
}

# Reflection-maximal coupling of MALA kernels; the proposal covariance is scale^2 * L %*% t(L) (see mala.single_kernel)
#'@export
mala.coupled_kernel <- function(state1, state2, logpdf_and_grad, L, upper.tri=FALSE, scale = 1) {

  x1 <- state1$position
  if(is.null(state1$logpdf) || is.null(state1$grad)) {
    evals <- logpdf_and_grad(x1)
    state1$logpdf <- evals$logpdf
    state1$grad <- evals$grad
  }
  logpi_x1 <- state1$logpdf
  grad_x1 <- state1$grad

  x2 <- state2$position
  if(is.null(state2$logpdf) || is.null(state2$grad)) {
    evals <- logpdf_and_grad(x2)
    state2$logpdf <- evals$logpdf
    state2$grad <- evals$grad
  }
  logpi_x2 <- state2$logpdf
  grad_x2 <- state2$grad

  Sigma_grad_x1 <- scale^2 * drop(L %*% drop(grad_x1 %*% L))
  Sigma_grad_x2 <- scale^2 * drop(L %*% drop(grad_x2 %*% L))

  mean_x1 <- x1 + 0.5 * Sigma_grad_x1
  mean_x2 <- x2 + 0.5 * Sigma_grad_x2

  propose_out <- reflmax_coupling(mean_x1, mean_x2, L, upper.tri=upper.tri, scale=scale)
  xp1 <- propose_out$x
  xp2 <- propose_out$y

  identical_proposals <- propose_out$coupled

  evals <- logpdf_and_grad(xp1)
  logpi_xp1 <- evals$logpdf
  grad_xp1 <- evals$grad
  evals <- logpdf_and_grad(xp2)
  logpi_xp2 <- evals$logpdf
  grad_xp2 <- evals$grad

  Sigma_grad_xp1 <- scale^2 * drop(L %*% drop(grad_xp1 %*% L))
  Sigma_grad_xp2 <- scale^2 * drop(L %*% drop(grad_xp2 %*% L))

  log_ratio_q1 <- 0.5 * sum((grad_x1 + grad_xp1) * (x1 - xp1)) -
    0.125 * (sum(grad_xp1 * Sigma_grad_xp1) - sum(grad_x1 * Sigma_grad_x1))

  log_ratio_q2 <- 0.5 * sum((grad_x2 + grad_xp2) * (x2 - xp2)) -
    0.125 * (sum(grad_xp2 * Sigma_grad_xp2) - sum(grad_x2 * Sigma_grad_x2))

  log_u <- log(runif(1))
  acc1 <- log_u <= (logpi_xp1 - logpi_x1) + log_ratio_q1
  acc2 <- log_u <= (logpi_xp2 - logpi_x2) + log_ratio_q2

  state1 <- if (acc1) list(position = xp1, logpdf = logpi_xp1, grad = grad_xp1, accepted = TRUE)
  else { state1$accepted <- FALSE; state1 }

  state2 <- if (acc2) list(position = xp2, logpdf = logpi_xp2, grad = grad_xp2, accepted = TRUE)
  else { state2$accepted <- FALSE; state2 }

  list(state1 = state1, state2 = state2, identical = all(state1$position == state2$position))
}


# ------------------------------------------------------------------------------
# Albert & Chib (1993) Gibbs sampler for probit regression
#
# Model: y_i = 1(z_i > 0), z_i | beta ~ N(x_i'beta, 1), beta ~ N(b, B).
#
# Sampler:
#   1. z_i | beta, y_i ~ N(x_i'beta, 1) truncated to (0,inf) if y_i=1, else (-inf,0)
#   2. beta | z        ~ N(m, Sigma), Sigma^{-1} = X'X + B^{-1} (fixed, precomputed once)
#                                     m = Sigma (X'z + B^{-1}b)
# ------------------------------------------------------------------------------

#'@export
albertchib.make_kernel_params <- function(y, X, b, B) {
  pos <- (y == 1)

  # Truncation side and bounds, for sampling Z's
  sgn <- ifelse(pos, 1, -1)
  lb <- ifelse(pos, 0, -Inf)
  ub <- ifelse(pos, Inf, 0)

  B_inv <- solve(B)
  Prec <- crossprod(X) + B_inv      # Prec = X'X + B^{-1}

  R <- chol(Prec)                   # t(R) %*% R = Prec; upper triangular
  Sigma <- chol2inv(R)              # Sigma = (X'X + B^{-1})^{-1}
  A <- backsolve(R, diag(nrow(R)))  # A %*% t(A) == Sigma (A = R^{-1}); upper-triangular

  rhs_prior <- drop(B_inv %*% b)

  list(X = X, n = nrow(X), pos = pos, sgn = sgn, lb = lb, ub = ub,
       Prec = Prec, Sigma = Sigma, A = A, rhs_prior = rhs_prior)
}

# Truncated N(mu, 1) draw via inverse-CDF, vectorized
albertchib.draw_trunc_normal <- function(mu, sgn, u, lb, ub) {
  m <- sgn * mu
  log_surv <- pnorm(m, log.p = TRUE) # log P(Z > -m)
  log_q <- log_surv + log1p(-u)      # log( P(Z > -m) * (1-u) )
  t <- -qnorm(log_q, log.p = TRUE)
  mu + sgn * t
}

# Conditional mean of beta_new | beta_old, exposing the uniforms for the auxiliary z's
albertchib.beta_mean <- function(beta, u, params) {
  z <- albertchib.draw_trunc_normal(drop(params$X %*% beta), params$sgn, u, params$lb, params$ub)
  drop(params$Sigma %*% (crossprod(params$X, z) + params$rhs_prior))
}

#'@export
albertchib.single_kernel <- function(state, params) {
  beta_prev <- state$position

  m <- albertchib.beta_mean(beta_prev, runif(params$n), params)
  beta_new <- m + drop(params$A %*% rnorm(length(m)))

  state$position <- beta_new
  state
}

# Coupling of Albert and Chib (1993) Gibbs kernels for probit regression
#
# Use CRN's on the auxiliary Z's (OT coupling) and reflection-maximal on 
# the betas.
#'@export
albertchib.coupled_kernel <- function(state1, state2, params) {
  beta1 <- state1$position
  beta2 <- state2$position

  # CRN coupling of the auxiliary z draws
  u <- runif(params$n)
  m1 <- albertchib.beta_mean(beta1, u, params)
  m2 <- albertchib.beta_mean(beta2, u, params)

  # Reflection-maximal coupling of the beta updates
  step <- reflmax_coupling(m1, m2, params$A, upper.tri=TRUE)

  state1$position <- step$x
  state2$position <- step$y

  list(state1 = state1, state2 = state2, identical = step$coupled)
}

# ------------------------------------------------------------------------------
# Direct assignment Gibbs sampler for Dirichlet process mixture model
# ------------------------------------------------------------------------------

#'@export
dpmm.make_kernel_params <- dpmm_make_kernel_params # Rename purely for consistency with the other samplers

#'@export
dpmm.single_kernel <- dpmm_single_kernel

#'@export
dpmm.coupled_kernel <- dpmm_coupled_kernel

### Also define initializations
dpmm.format_labels <- function(z) as.integer(factor(z, levels = unique(z))) # Kernels expect labels as consecutive integers (1,2,...)

dpmm.make_full_state <- function(z, params) {
  # Full state used by the internal C++ implementation includes cluster sizes
  # sums, and posterior parameters (Reference: src/partition.hpp)
  
  # Call this even though our initializations should never have the wrong format
  z <- dpmm.format_labels(z) 
  
  K <- max(z)
  sizes <- as.integer(tabulate(z, K)) # [K]
  
  sums <- matrix(0, params$D, K) # [D, K]
  for (k in seq_len(K)) sums[, k] <- colSums(params$data[z == k, , drop = FALSE])
  
  c_sig <- 1 / (params$Prec0 + sizes * params$Prec1)  # [K]
  inv_tv <- 1 / (c_sig + params$Sig1)                 # [K]
  c_mean <- sweep(sums, 2, c_sig * params$Prec1, `*`) # [D, K]
  log_norm_consts <- log(sizes) + 0.5 * params$D * log(inv_tv / (2 * pi)) # [K]
  
  list(position = z, sizes = sizes, sums = sums, c_mean = c_mean,
       inv_tv = inv_tv, log_norm_consts = log_norm_consts)
}

# All points in the same cluster
dpmm.init_allsame <- function(N) rep(1L, N)

# Draw from Chinese Restaurant process
dpmm.init_crp <- function(N, alpha) {
  z <- integer(N); z[1] <- 1L; counts <- 1
  for (n in 2:N) {
    total <- (n - 1) + alpha
    probs <- c(counts, alpha) / total
    newk <- findInterval(runif(1), cumsum(probs)) + 1L
    if (newk > length(counts)) counts <- c(counts, 0)
    z[n] <- newk
    counts[newk] <- counts[newk] + 1
  }
  z
}

# Draw from an initializations of the DPMM Gibbs sampler
#'@export
dpmm.rinit <- function(init_type = c("all_same", "crp"), params) {
  init_type <- match.arg(init_type)

  z <- switch(init_type,
              "all_same" = dpmm.init_allsame(params$N),
              "crp" = dpmm.init_crp(params$N, params$alpha))
  
  dpmm.make_full_state(z, params)
}

# ------------------------------------------------------------------------------
# Locally informed MH for Bayesian variable selection in a linear model
# (LIT-MH-2, Zhou et al., 2022)
#
# Target: posterior over inclusion indicators {0,1}^p, with independent
# N(0, sigma^2 g) coefficient priors, Bernoulli(h) inclusions
# ------------------------------------------------------------------------------

#'@export
lit.make_params <- function(X, y, g = 100, h = .05) {
  X <- as.matrix(X); y <- as.numeric(y)
  list(gram = crossprod(X), xy = drop(crossprod(X, y)), yy = sum(y^2), n = length(y), g = g, h = h, p = ncol(X))
}

#'@export
lit.make_state <- function(position, params) lit_state(params, as.integer(position))

#'@export
lit.make_kernels <- function(params) {
  force(params)
  list(single_kernel = function(state) lit_single(state, params),
       coupled_kernel = function(state1, state2) lit_coupled(state1, state2, params))
}

# Point-mass start at `position`
#'@export
lit.make_rinit <- function(position, params) {
  state <- lit.make_state(position, params)
  function() state
}

# Hill-climb the exact posterior from `position` (best single flip or swap, i.e. delete i then add j) to a local mode
#'@export
lit.climb <- function(position, params) {
  state <- lit.make_state(position, params)
  repeat {
    best <- state
    flips <- which(state$neighbors > best$logpdf)
    if (length(flips)) {
      j <- flips[which.max(state$neighbors[flips])]
      best <- lit.make_state(replace(state$position, j, 1L - state$position[j]), params)
    }
    for (i in which(state$position == 1L)) {
      reduced <- lit.make_state(replace(state$position, i, 0L), params)
      add <- which(reduced$position == 0L & seq_along(position) != i)
      j <- add[which.max(reduced$neighbors[add])]
      if (reduced$neighbors[j] > best$logpdf) best <- lit.make_state(replace(reduced$position, j, 1L), params)
    }
    if (best$logpdf <= state$logpdf + 1e-9) return(state)
    state <- best
  }
}

# Dispersed start: a fresh draw from the prior (independent Bernoulli(h) inclusions) at every call
#'@export
lit.make_prior_rinit <- function(params) {
  function() lit.make_state(rbinom(params$p, 1L, params$h), params)
}


# ------------------------------------------------------------------------------
# Metropolis-Hastings with scalable subsampling (MH-SS of Prado, Nemeth and Sherlock, arXiv:2407.19602), with a coupled
# version (kernels in src/mhss.cpp).
#
# Target: GLM posterior with flat prior, linear predictor eta_i = x_i' theta; model "logistic" or "poisson" (mean
# log(1 + e^eta)).  `order` is the order (1 or 2) of the control variates, expanded around the posterior mode.
# ------------------------------------------------------------------------------

#'@export
mhss.make_params <- function(X, y, model = c("poisson", "logistic"), order = 1, kappa = 1.5, full = FALSE) {
  model <- match.arg(model)
  X <- as.matrix(X); storage.mode(X) <- "double"; y <- as.numeric(y)
  n <- nrow(X); d <- ncol(X)
  softplus <- function(e) pmax(e, 0) + log1p(exp(-abs(e)))
  sigmoid <- function(e) 1 / (1 + exp(-e))
  loglik <- function(eta) if (model == "logistic") y * eta - softplus(eta) else y * log(softplus(eta)) - softplus(eta)
  d1 <- function(eta) if (model == "logistic") y - sigmoid(eta) else (y / softplus(eta) - 1) * sigmoid(eta)   # dl/deta
  d2 <- function(eta) {                                                                                       # d2l/deta2
    if (model == "logistic") return(-sigmoid(eta) * (1 - sigmoid(eta)))
    lambda <- softplus(eta); s <- sigmoid(eta)
    -y * s^2 / lambda^2 + (y / lambda - 1) * s * (1 - s)
  }

  theta_hat <- optim(rep(0, d), function(th) -sum(loglik(drop(X %*% th))), function(th) -drop(crossprod(X, d1(drop(X %*% th)))),
                     method = "BFGS", control = list(reltol = 1e-14, maxit = 500))$par
  eta_hat <- drop(X %*% theta_hat)
  w <- -d2(eta_hat)                                          # H_i = -w_i x_i x_i'
  hessian <- -crossprod(X * w, X)

  # Constants K1, L1 of |l_i(theta') - l_i(theta) - r_i| <= c_i M(theta, theta'), c_i = K1 |x_i|^2 or L1 |x_i|^3 / 2 (the paper's bounds)
  K1 <- if (model == "logistic") 1 / 4 else 0.25 + 0.168 * y
  L1 <- if (model == "logistic") sqrt(3) / 18 else sqrt(3) / 18 + 0.061 * y
  c_i <- rep_len(if (order == 1) K1 * rowSums(X^2) else L1 * rowSums(X^2)^1.5 / 2, n)

  list(Xt = t(X), y = y, hessian = hessian, chol = chol(solve(-hessian)) * kappa / sqrt(d), resid = d1(eta_hat), w = w,
       eta_hat = eta_hat, c = c_i, cum_w = cumsum(c_i) / sum(c_i), grad = drop(crossprod(X, d1(eta_hat))), theta_hat = theta_hat,
       C = sum(c_i), order = as.integer(order), poisson = model == "poisson", full = full, n = n, d = d,
       posterior_cov = solve(-hessian))
}

#'@export
mhss.make_state <- function(position) list(position = as.numeric(position), accepted = NA)

#'@export
mhss.make_kernels <- function(params) {
  force(params)
  list(single_kernel = function(state) mhss_single(state, params),
       coupled_kernel = function(state1, state2) mhss_coupled(state1, state2, params))
}

# Start at the mode (scale = 0) or from the Laplace approximation N(theta_hat, scale^2 V) at every call
#'@export
mhss.make_rinit <- function(params, scale = 0) {
  A <- chol(params$posterior_cov)
  function() mhss.make_state(params$theta_hat + scale * drop(crossprod(A, rnorm(params$d))))
}
