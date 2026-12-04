library(llagcouplings)
library(matrixStats)
library(doRNG)

# Called inside a factory function to evaluate all of its arguments immediately,
# so the resulting closure ships its captured values (not promises) to parallel workers
force_all <- function() invisible(as.list(parent.frame()))

# -----
# Model builders
# -----

make_sonar <- function() {
  data <- read.csv("data/sonar.csv")

  y <- data[,"y"]
  X <- cbind(`(Intercept)` = 1, scale(as.matrix(data[, setdiff(names(data), "y")]))) # All 60 predictors are continuous

  list(y = as.numeric(y), X = X)
}


make_dataset <- function(which_dataset)
  switch(which_dataset,
         "sonar" = make_sonar())

# -----
# Target evaluators
# -----

make_logpdf_eval <- function(X, y, prior_var) {
  p <- ncol(X)
  s <- ifelse(y == 1, 1, -1)

  lambda <- prior_var

  # Probit model ---
  logpdf_probit <- function(beta) {
    eta <- drop(X %*% beta)
    loglik <- sum(pnorm(s * eta, log.p = TRUE))
    loglik - 0.5 * sum(beta^2) / lambda
  }

  grad_probit <- function(beta) {
    eta <- drop(X %*% beta)
    grad_eta <- s * exp(dnorm(eta, log = TRUE) - pnorm(s * eta, log.p = TRUE))
    drop(crossprod(X, grad_eta) - beta / lambda)
  }

  logpdf_and_grad_probit <- function(beta) {
    eta <- drop(X %*% beta)
    ratio <- exp(dnorm(eta, log = TRUE) - pnorm(s * eta, log.p = TRUE))
    grad_eta <- s * ratio
    loglik <- sum(pnorm(s * eta, log.p = TRUE))
    grad <- drop(crossprod(X, grad_eta) - beta / lambda)
    list(logpdf = loglik - 0.5 * sum(beta^2) / lambda, grad = grad)
  }

  hess_probit <- function(beta) {
    eta <- drop(X %*% beta)
    s <- ifelse(y == 1, 1, -1)
    z <- s * eta
    lambda_i <- exp(dnorm(z, log = TRUE) - pnorm(z, log.p = TRUE))
    w <- lambda_i * (lambda_i + z)
    -crossprod(X, X * w) - diag(1/lambda, ncol(X))
  }
  # ----

  list(logpdf = logpdf_probit,
       grad = grad_probit,
       hess = hess_probit,
       logpdf_and_grad = logpdf_and_grad_probit)
}

# -----
# Optimizers
# -----

find_laplace_approx <- function(init, logpdf, grad, hess) {

  # Start from the prior mean, use many iterations and tight tolerance
  cat(sprintf("Finding Laplace approximation... \n"))
  optim_out <- optim(init, logpdf, grad, method="BFGS", control=list(reltol=.Machine$double.eps, maxit=1e4, fnscale=-1))

  cat(sprintf("Optim convergence code: %d \n", optim_out$convergence))
  if(!is.null(optim_out$message)) cat(sprintf("Optim output message: %s \n", optim_out$message))
  cat(sprintf("L2-norm of gradient at the mode: %f \n\n", sum(grad(optim_out$par)^2)))

  mean <- optim_out$par
  prec <- -hess(optim_out$par)
  L <- t(chol(chol2inv(chol(prec)))) # Cholesky inverse is stabler

  list(mean = mean, L = L, prec = prec)
}

# -----
# Initialization and kernel factories
# -----
# Arguments are materialized instantly so they ship correctly to parallel workers

make_rinit <- function(init, laplace, prior_var, d) {
  force_all()

  switch(init,
         "prior"   = function() list(position = sqrt(prior_var) * rnorm(d)),
         "laplace" = function() list(position = laplace$mean + drop(laplace$L %*% rnorm(d))),
         "mode"    = function() list(position = laplace$mean))
}

make_kernels <- function(algorithm, logpdf_eval, laplace, data, d, prior_var) {
  force_all()

  if (algorithm == "mala") {
    # Laplace preconditioner + stationary optimal scaling + robustness via step size randomization
    L_scaling <- 1.65 * d^(-1/6)
    L <- L_scaling * laplace$L

    single_kernel <- function(state) mala.single_kernel(state, logpdf_eval$logpdf_and_grad, L * sqrt(rexp(1)))
    coupled_kernel <- function(state1, state2) mala.coupled_kernel(state1, state2, logpdf_eval$logpdf_and_grad, L * sqrt(rexp(1)))
  } else if (algorithm == "gibbs") {
    kernel_params <- albertchib.make_kernel_params(data$y, data$X, rep(0, d), diag(prior_var, d))

    single_kernel <- function(state) albertchib.single_kernel(state, kernel_params)
    coupled_kernel <- function(state1, state2) albertchib.coupled_kernel(state1, state2, kernel_params)
  } else {
    stop(sprintf("No kernel defined for algorithm = '%s'", algorithm))
  }

  list(single_kernel = single_kernel, coupled_kernel = coupled_kernel)
}


# -----
# Model setup shared by the experiment scripts
# -----

# Data, target, Laplace approximation, initialization and kernels for one
# (dataset, algorithm, init)
setup_model <- function(dataset, algorithm, init, prior_var) {
  data <- make_dataset(dataset)
  d <- ncol(data$X)
  logpdf_eval <- make_logpdf_eval(data$X, data$y, prior_var)
  laplace <- find_laplace_approx(rep(0, d), logpdf_eval$logpdf, logpdf_eval$grad, logpdf_eval$hess)

  list(rinit = make_rinit(init, laplace, prior_var, d),
       kernels = make_kernels(algorithm, logpdf_eval, laplace, data, d, prior_var))
}

## Coupling kernel is about twice as expensive as base kernel, in all configurations
rel_cost_Pbar <- 2
