# ------------------------------------------------------------------------------
# Baseline for the experiment: asymptotic variance and IACT of the test function (the intercept) from long single-chain runs
# (Geyer's initial sequence estimator, get_asymptotic_variance()). Saved to results/asympvar.RData and reused (skipped if it exists; delete
# the file to recompute).
# Run from inst/tall_data (as for all scripts here).
# ------------------------------------------------------------------------------
source("setup.R")

output_file <- file.path(results_dir, "asympvar.RData")
if (file.exists(output_file)) {
  cat(sprintf("Baseline already exists, reusing: %s\n", output_file))
} else {
  tic <- Sys.time()

  # The asymptotic variance doesn't depend on initialization: always start from the Laplace approximation
  rinit <- make_rinit("laplace")
  mcmc <- function() sample_chain(baseline_iters, baseline_burnin, rinit, single_kernel, test_function)$xs

  set.seed(1)
  cat(sprintf("Sampling: %d chains x %d iterations\n", baseline_reps, baseline_iters))
  chains <- foreach(r = seq_len(baseline_reps), .packages = "llagcouplings") %dorng% mcmc()

  cat("Computing asymptotic variance (Geyer).\n")
  asympvar <- get_asymptotic_variance(chains)
  target_variance <- colVars(do.call(rbind, chains))
  iact <- asympvar$sigma2 / target_variance

  cat(sprintf("Relative standard error of the asymptotic variance estimate (crude, across chains): %.3f\n", asympvar$se / asympvar$sigma2))
  cat(sprintf("\n%s: posterior mean %.5f, asymptotic variance %.4g, target variance %.4g, IACT %.1f\n", test_function_name,
              mean(unlist(lapply(chains, colMeans))), asympvar$sigma2, target_variance, iact))

  asympvar_result <- list(asympvar = asympvar, test_function = test_function_name, target_variance = target_variance, iact = iact)
  save(asympvar_result, file = output_file)
  cat("Done. "); print(difftime(Sys.time(), tic, units = "secs"))
}
