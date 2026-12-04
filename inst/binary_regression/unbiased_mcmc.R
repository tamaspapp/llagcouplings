# ------------------------------------------------------------------------------
# One configuration of the experiment: (dataset, algorithm, init, tuning method).
# Probit link only.
#
#   1. Tuning run: sample meeting times and choose (L, B, M) by the given method.
#   2. Inference run: n_inference independent unbiased estimators of the
#      posterior mean of the coordinate with the largest IACT (selected by
#      asymptotic_variance.R, which must be run first).
#
# Results go to results/{rawtuning,inference}_<slug>.RData; existing files are
# reused unless --overwrite.
#
#   Rscript unbiased_mcmc.R --dataset=sonar \
#     --algorithm=mala --init=laplace --method=JOA2020
#
# Run with --help for all arguments and defaults.
# ------------------------------------------------------------------------------
rm(list = ls())

library(optparse)

source("setup.R") # Data loaders, Laplace approximation, kernel/init factories

# -----
# Arguments
# -----

option_list <- list(
  make_option("--dataset",   type = "character", default = "sonar"),
  make_option("--prior_var", type = "double",     default = 10),
  make_option("--algorithm", type = "character", default = "mala",        help = "'mala' or 'gibbs'"),
  make_option("--init",      type = "character", default = "prior",       help = "'prior', 'laplace', or 'mode'"),
  make_option("--method",    type = "character", default = "ours",        help = "tuning method: 'ours', 'AJ2026', or 'JOA2020'"),
  make_option("--seed",      type = "integer",   default = 12345678),
  make_option("--overwrite", action = "store_true", default = FALSE,      help = "whether to recompute and overwrite existing output files"),
  make_option("--reps_per_tuning_iter", type = "integer", default = 100,  help = "number of replicates sampled per tuning round"),
  make_option("--iter_tuning",  type = "integer", default = 50,           help = "number of tuning rounds"),
  make_option("--tuning_burnin", type = "integer", default = 2,           help = "number of initial tuning rounds discarded before averaging the output; only used when --method=ours"),
  make_option("--n_inference", type = "integer", default = 10000,         help = "number of replicates for the inference run"),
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

slug <- paste(config$dataset, config$algorithm, config$init, config$method, sep = "_")
cat(sprintf("Configuration: %s\n", slug))

dir.create("results", showWarnings = FALSE)
raw_tuning_file <- sprintf("results/rawtuning_%s.RData", slug)
inference_file  <- sprintf("results/inference_%s.RData", slug)
asympvar_file   <- sprintf("results/asympvar_%s_%s.RData", config$dataset, config$algorithm)

reuse <- function(file) !config$overwrite && file.exists(file)

if (reuse(raw_tuning_file) && reuse(inference_file)) {
  cat("All outputs already exist, skipping.\n")
  quit(save = "no")
}

# -----
# Coordinate to track: the highest-IACT one from the baseline
# -----

# Checked before the (long) tuning run so a missing baseline fails early
if (!file.exists(asympvar_file)) stop("Run asymptotic_variance.R first to select the worst IACT coordinate")
load(asympvar_file) # asympvar_result
coordinate <- asympvar_result$worst_iact_coordinate

# -----
# Model
# -----

model <- setup_model(config$dataset, config$algorithm, config$init, config$prior_var)
rinit <- model$rinit
kernels <- model$kernels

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
  sample_tau <- function(L) sample_meeting_time(L, rinit, kernels$single_kernel, kernels$coupled_kernel)$tau
  sample_taus <- function(L) times(n_tuning) %dorng% sample_tau(L)

  res_tuning <- find_L_fixedpoint(config$eps_L / 4, config$L0_tuning, iter_tuning, sample_taus)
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
sample_path <- function() sample_coupled_chains(L = parameters_tuning$L, M = parameters_tuning$M, rinit = rinit, single_kernel = kernels$single_kernel, coupled_kernel = kernels$coupled_kernel, test_function = function(position) position[coordinate])
res_inference <- foreach(i = seq_len(config$n_inference)) %dorng% sample_path()

# -----
# Save
# -----

inference_result <- list(config = config, method = config$method, n_tuning = n_tuning, iter_tuning = iter_tuning,
                         parameters_tuning = parameters_tuning, coordinate = coordinate, res_inference = res_inference)
save(inference_result, file = inference_file)

cat(sprintf("Done: %s. ", slug))
print(difftime(Sys.time(), tic, units = "secs"))
