# ------------------------------------------------------------------------------
# The experiment: for every (init, tuning method),
#
#   1. Tuning run: sample meeting times and choose (L, B, M) by the method.
#   2. Inference run: n_inference independent unbiased estimators of the test function of setup.R.
#
# Results go to results/{rawtuning,inference}_<init>_<method>.RData; configurations whose outputs exist are skipped
# (delete the files to recompute).
# ------------------------------------------------------------------------------
source("setup.R")

for (init in inits) for (method in methods) {
  slug <- paste(init, method, sep = "_")
  raw_tuning_file <- file.path(results_dir, sprintf("rawtuning_%s.RData", slug))
  inference_file <- file.path(results_dir, sprintf("inference_%s.RData", slug))
  cat(sprintf("Configuration: %s\n", slug))
  if (file.exists(raw_tuning_file) && file.exists(inference_file)) { cat("Outputs already exist, skipping.\n"); next }

  rinit <- make_rinit(init)
  tic <- Sys.time()
  set.seed(12345678)

  # AJ2026 and JOA2020 only use the first tuning round, so all of their replicates go into that round. This makes the number
  # of tuning replicates the same across methods.
  if (method == "ours") {
    n_tuning <- reps_per_tuning_iter; rounds <- iter_tuning
  } else {
    n_tuning <- reps_per_tuning_iter * iter_tuning; rounds <- 1
  }

  # Tuning run
  sample_tau <- function(L) sample_meeting_time(L, rinit, single_kernel, coupled_kernel, max_iterations = max_iterations)$tau
  sample_taus <- function(L) times(n_tuning) %dorng% sample_tau(L)
  res_tuning <- find_L_fixedpoint(eps_L / 4, L0_tuning, rounds, sample_taus)
  if (any(!is.finite(unlist(res_tuning$taus)))) stop("A tuning replicate hit the iteration cap")
  save(res_tuning, file = raw_tuning_file)

  # Inference run
  parameters_tuning <- postprocess_tuning(res_tuning, method = method, burnin = tuning_burnin, eps_L = eps_L, eps_T = eps_T,
                                          rel_cost_Pbar = rel_cost_Pbar, make_plots = FALSE)
  cat(sprintf("Tuned: L = %d, B = %d, M = %d. Starting inference run\n", parameters_tuning$L, parameters_tuning$B, parameters_tuning$M))
  sample_path <- function() sample_coupled_chains(L = parameters_tuning$L, M = parameters_tuning$M, rinit = rinit, single_kernel = single_kernel, coupled_kernel = coupled_kernel, test_function = test_function, max_iterations = max_iterations)
  res_inference <- foreach(i = seq_len(n_inference)) %dorng% sample_path()
  if (any(!is.finite(get_taus(res_inference)))) stop("An inference replicate hit the iteration cap")

  inference_result <- list(init = init, method = method, n_tuning = n_tuning, iter_tuning = rounds, parameters_tuning = parameters_tuning,
                           test_function = test_function_name, res_inference = res_inference)
  save(inference_result, file = inference_file)
  cat(sprintf("Done: %s. ", slug)); print(difftime(Sys.time(), tic, units = "secs"))
}
