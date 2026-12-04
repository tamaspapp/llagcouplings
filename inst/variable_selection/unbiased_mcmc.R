# ------------------------------------------------------------------------------
# One configuration of the experiment: (init, tuning method).
#
#   1. Tuning run: sample meeting times and choose (L, B, M) by the given method.
#   2. Inference run: n_inference independent coupled chains of the tracked
#      coordinate (bufTRS:detN).
#
# Results go to results/{rawtuning,inference}_<slug>.RData; existing files are
# reused unless --overwrite.
#
#   Rscript unbiased_mcmc.R --init=mode --method=JOA2020
#
# Run with --help for all arguments and defaults.
# ------------------------------------------------------------------------------
rm(list = ls())

library(optparse)

source("setup.R") # Data, kernels, initializations

# -----
# Arguments
# -----

option_list <- list(
  make_option("--init",      type = "character", default = "mode",        help = "'mode' or 'prior'"),
  make_option("--method",    type = "character", default = "ours",        help = "tuning method: 'ours', 'AJ2026', or 'JOA2020'"),
  make_option("--seed",      type = "integer",   default = 12345678),
  make_option("--overwrite", action = "store_true", default = FALSE,      help = "whether to recompute and overwrite existing output files"),
  make_option("--reps_per_tuning_iter", type = "integer", default = 100,  help = "number of replicates sampled per tuning round"),
  make_option("--iter_tuning",  type = "integer", default = 50,           help = "number of tuning rounds"),
  make_option("--tuning_burnin", type = "integer", default = 2,           help = "number of initial tuning rounds discarded before averaging the output; only used when --method=ours"),
  make_option("--n_inference", type = "integer", default = 10000,         help = "number of replicates for the inference run"),
  make_option("--max_iterations", type = "double", default = 2e5,         help = "iteration cap for meeting times"),
  make_option("--cores",       type = "integer", default = parallel::detectCores() - 1, help = "number of parallel workers")
)
config <- parse_args(OptionParser(option_list = option_list))
config$help <- NULL
if (!(config$method %in% c("ours", "AJ2026", "JOA2020"))) stop(sprintf("Unknown method: %s", config$method))

doParallel::registerDoParallel(cores = config$cores)

# -----
# Fixed settings (not command-line options)
# -----

config <- modifyList(config, list(eps_L = 0.2, eps_T = 0.2, L0_tuning = 1, rel_cost_Pbar = rel_cost_Pbar))

# AJ2026 and JOA2020 only use the first tuning round, so all of their replicates
# go into that round. This makes the number of tuning replicates the same across methods.
if (config$method == "ours") {
  n_tuning <- config$reps_per_tuning_iter
  iter_tuning <- config$iter_tuning
} else {
  n_tuning <- config$reps_per_tuning_iter * config$iter_tuning
  iter_tuning <- 1
}

# -----
# Output files, and reuse of existing ones
# -----

slug <- paste(config$init, config$method, sep = "_")
cat(sprintf("Configuration: %s\n", slug))

dir.create("results", showWarnings = FALSE)
raw_tuning_file <- sprintf("results/rawtuning_%s.RData", slug)
inference_file  <- sprintf("results/inference_%s.RData", slug)

reuse <- function(file) !config$overwrite && file.exists(file)

if (reuse(raw_tuning_file) && reuse(inference_file)) {
  cat("All outputs already exist, skipping.\n")
  quit(save = "no")
}

# -----
# Model
# -----

rinit <- make_rinit(config$init)

tic <- Sys.time()
set.seed(config$seed)

# -----
# Tuning run
# -----

if (reuse(raw_tuning_file)) {
  cat(sprintf("Loading existing tuning run: %s\n", raw_tuning_file))
  load(raw_tuning_file) # res_tuning
} else {
  cat("Starting tuning run\n")
  sample_tau <- function(L) sample_meeting_time(L, rinit, single_kernel, coupled_kernel, max_iterations = config$max_iterations)$tau
  sample_taus <- function(L) times(n_tuning) %dorng% sample_tau(L)

  res_tuning <- find_L_fixedpoint(config$eps_L / 4, config$L0_tuning, iter_tuning, sample_taus)
  if (any(!is.finite(unlist(res_tuning$taus)))) stop("A tuning replicate hit the iteration cap")
  save(res_tuning, file = raw_tuning_file)
}

# -----
# Inference run
# -----

if (reuse(inference_file)) {
  cat(sprintf("Inference output already exists, skipping: %s\n", inference_file))
  quit(save = "no")
}

parameters_tuning <- postprocess_tuning(res_tuning, method = config$method,
                                        burnin = config$tuning_burnin, eps_L = config$eps_L,
                                        eps_T = config$eps_T, rel_cost_Pbar = config$rel_cost_Pbar,
                                        make_plots = FALSE)

cat("Starting inference run\n")
sample_path <- function() sample_coupled_chains(L = parameters_tuning$L, M = parameters_tuning$M, rinit = rinit, single_kernel = single_kernel, coupled_kernel = coupled_kernel, test_function = function(position) as.numeric(position[coordinate]), max_iterations = config$max_iterations)
res_inference <- foreach(i = seq_len(config$n_inference)) %dorng% sample_path()
if (any(!is.finite(get_taus(res_inference)))) stop("An inference replicate hit the iteration cap")

# -----
# Save
# -----

inference_result <- list(config = config, method = config$method, n_tuning = n_tuning, iter_tuning = iter_tuning,
                         parameters_tuning = parameters_tuning, coordinate = coordinate, res_inference = res_inference)
save(inference_result, file = inference_file)

cat(sprintf("Done: %s. ", slug))
print(difftime(Sys.time(), tic, units = "secs"))
