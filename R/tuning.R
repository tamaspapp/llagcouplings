# Bisection search for min{t >= lo: is_true(t) == true}. Only correct when the
# the function is_true is monotonically increasing.
#
#' @export
find_first_true <- function(is_true, lo = 0) {
  if (is_true(lo)) return(lo)
  hi <- max(1, 2 * lo)
  while (!is_true(hi)) {
    lo <- hi
    hi <- hi * 2L
  }
  while (hi - lo > 1L) {
    mid <- (lo + hi) %/% 2L
    if (!is_true(mid)) lo <- mid else hi <- mid
  }
  hi
}

# Fixed-point solver for the lag L (methods paper, Section "Tuning procedure").
#
# sample_taus = function(L){...} that returns a vector of meeting times at lag L
#
#' @export
find_L_fixedpoint <- function(thresh, L0, n_iter = 5, sample_taus = NULL) {
  if (!is.finite(thresh) || thresh <= 0 || !is.finite(L0) || L0 < 1 ||
      n_iter < 1 || is.null(sample_taus)) stop("Invalid fixed-point tuning inputs")
  Ls <- taus <- vector("list")
  Ls[[1]] <- as.integer(L0)

  for(i in seq_len(n_iter)) {
    taus_i <- sample_taus(Ls[[i]])

    if (!length(taus_i) || any(!is.finite(taus_i)))
      stop("sample_taus must return finite meeting times")
    L_i <- find_first_true(function(t)
      var_bound_geomtail(taus_i, t, Ls[[i]]) <= thresh, lo = 1L)

    taus[[i]] <- taus_i
    Ls[[i+1]] <- L_i
  }

  list(Ls = unlist(Ls), taus = taus)
}





# Shared implementation of several tuning methods
#
# `big_t` is the threshold of the geometric tail model for the pooled meeting times of
# method "ours" (ignored by the other methods). The default, Inf, uses no tail model.
#' @export
postprocess_tuning <- function(output_tuning, method="ours", eps_L=0.2, eps_T=0.2, rel_cost_Pbar=2,
                               burnin=0, make_plots=FALSE, big_t=Inf) {
  if (!(is.numeric(big_t) && length(big_t) == 1L && !is.na(big_t)))
    stop("big_t must be a single number (Inf for no tail model).")

  n_tuning <- length(output_tuning$taus[[1]]) # Infer the sample size used in the tuning run
  thresh_tuning <- eps_L / 4

  cat(sprintf("Tuning method: %s.\n\n", method))

  ## Diagnostic: plot the solution path of the tuning run
  if(make_plots) {
    cat("Plotting solution path of tuning run.\n")
    L_path <- output_tuning$Ls
    iter_tuning <- seq_along(L_path) - 1
    plot(iter_tuning, L_path, xlab = "Iteration", ylab = "Lag L", main = sprintf("Result of tuning run (n=%d)", n_tuning))
    abline(v=burnin-0.1, lty=2)
    legend("bottomright", legend="Burn-in", col="black", lty=2)
  }
  ##

  if(method == "ours") {
    # We average over the solution path in its stationary phase
    iter_tuning <- length(output_tuning$Ls) - 1
    if (iter_tuning <= burnin) stop(sprintf("Tuning method 'ours' needs iter_tuning > burnin to have a post-burnin window to average over (got iter_tuning=%d, burnin=%d).", iter_tuning, burnin))
    iter_stationary <- seq.int(burnin + 1L, iter_tuning)

    L_path_stationary <- output_tuning$Ls[iter_stationary + 1L]
    L_average <- ceiling(mean(L_path_stationary))

    ## Print some diagnostics:
    ##   1) standard error of L
    ##   2) would our stricter criterion have set L to be larger
    std_error <- function(x) sqrt(var(x)/length(x))
    L_stderr <- if (length(L_path_stationary) > 1L) std_error(L_path_stationary) else NA_real_

    taus <- unlist(output_tuning$taus[iter_stationary]) # Aggregate the meeting times in the stationary phase
    L_intended <- find_first_true(function(t)
      var_bound_geomtail(taus, t, L_average, big_t) <= thresh_tuning, lo = 1L)
    L <- max(L_average, L_intended)
    cat(sprintf("Lag: path average %d (SE %.2g), pooled criterion %d, selected %d\n",
                L_average, L_stderr, L_intended, L))
    ##

    ## Set the parameters for the inference run
    L_inference <- L
    B_inference <- L
    # T = large multiple of B, taking into account the extra cost of the auxiliary chain!
    T_inference <- ceiling((B_inference + (rel_cost_Pbar-1) * mean_tau_geomtail(taus, big_t)) / eps_T)

  } else if(method == "AJ2026" || method == "JOA2020") {
    # We set B=L (for AJ2026) or B as a large quantile of tau^{(L=1)}

    L0 <- output_tuning$Ls[[1]]
    if(L0 != 1) stop("Tunings of JOA2020 and AJ2026 only apply to runs initialized at L0=1.")
    taus <- output_tuning$taus[[1]]

    ## Print some diagnostics: confidence interval for L
    L_ci_tuning <- quantile_ci_binom(taus, 1-thresh_tuning, 0.8)
    L <- L_ci_tuning$estim
    cat(sprintf("Final estimate of B for tuning method of %s (80 percent confidence interval): %d (%d, %d) \n", method, L, L_ci_tuning$lower, L_ci_tuning$upper))
    ##

    ## Set the parameters for the inference run
    L_inference <- switch(method, "AJ2026" = L, "JOA2020"=1)
    B_inference <- L
    # T = large multiple of B
    T_inference <- ceiling(B_inference / eps_T) # Large multiple of B
  } else stop(sprintf("Tuning method %s not implemented.", method))


  # M is the minimum iterations of the X-chain needed to output standard MCMC term of unbiased estimator
  list(L=L_inference, B=B_inference, T=T_inference, M=B_inference + T_inference - 1)
}



# Computes exact confidence intervals for quantiles by transforming binomial ones
#' @export
quantile_ci_binom <- function(x, p=0.975, conf=0.95) {
  n <- length(x)
  x <- sort(x)
  alpha <- 1 - conf
  
  lo <- qbinom(alpha / 2, n, p)
  hi <- qbinom(1 - alpha / 2, n, p)
  
  point_estim <- x[round(n * p)]
  
  list(estim = point_estim,
       lower = x[max(lo, 1)], upper = x[min(hi + 1, n)])
}

