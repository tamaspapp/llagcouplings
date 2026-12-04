#' For replicate i, select B by minimizing the empirical variance of F_{B:M} 
#' over B=0,...,M using all replicates except i.
#' 
#' @param umcmc_output List returned by repeated sample_coupled_chains().
#' @param test_function Scalar test function applied to stored paths.
#' @param M Last time index of the time average.
#' @param rel_cost_Pbar Cost of a coupled step relative to a single step.
#' @param conf Normal interval coverage, treating held-out estimates as independent.
#' @return Per-replicate burn-ins and estimates, their central 80 percent
#'   burn-in interval, and point and normal interval summaries.
#' @export
posthoc_B_loo <- function(umcmc_output, test_function = identity, M, rel_cost_Pbar = 2, conf = 0.8) {
  n <- length(umcmc_output)
  L <- umcmc_output[[1L]]$L

  FBM <- get_FBMs(get_Fts(umcmc_output, test_function = test_function, M = M), M = M)
  FBM <- matrix(FBM, nrow = M + 1L, ncol = n) # [time, replicate]
  
  ## Set B by minimizing the leave-one-out variance curves
  B <- apply(loo_row_variances(FBM), 2L, which.min) - 1L
  
  ## Get estimators, and summaries
  values <- FBM[cbind(B + 1L, seq_len(n))]
  
  mean_value <- mean(values)
  variance <- var(values)
  mean_se <- sqrt(variance) / sqrt(n)
  
  ## Get costs, and summaries
  taus <- get_taus(umcmc_output)
  costs <- (rel_cost_Pbar - 1) * taus + pmax(M, taus + L)
  
  expected_cost <- mean(costs)
  
  ## Finally, get inefficiency and delta-method standard errors
  inefficiency <- variance * expected_cost
  
  influence <- expected_cost * ((values - mean_value)^2 - variance) + variance * (costs - expected_cost)
  ineff_se <- sd(influence) / sqrt(n)
  
  z_val <- qnorm((1 + conf) / 2)
  
  list(B = B, 
       estimates = values,
       B_interval = quantile(B, c(0.1, 0.9), type=1, names=F), 
       mean = mean_value,
       mean_interval = mean_value + c(-1, 1) * z_val * mean_se,
       variance = variance, 
       expected_cost = expected_cost,
       inefficiency = inefficiency,
       inefficiency_interval = inefficiency + c(-1, 1) * z_val * ineff_se)
}


# Leave-one-out sample variance of each row of `x`.
# Entry [i, j] is the variance of row i with column j left out.
loo_row_variances <- function(x) {
  n_cols <- ncol(x)
  row_total <- rowSums(x)
  row_total_sq <- rowSums(x^2)
  
  # Sum and sum of squares of row i with column j removed.
  loo_total <- sweep(-x, 1L, row_total, `+`)
  loo_total_sq <- sweep(-x^2, 1L, row_total_sq, `+`)
  
  # Sample variance of the remaining n_cols - 1 values.
  (loo_total_sq - loo_total^2 / (n_cols - 1L)) / (n_cols - 2L)
}
