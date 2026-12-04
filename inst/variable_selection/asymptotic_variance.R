# ------------------------------------------------------------------------------
# Baseline for the experiment: asymptotic variance, IACT and ESS of every
# inclusion indicator, from long single-chain runs (Geyer's initial sequence
# estimator, get_asymptotic_variance()). unbiased_mcmc.R and analysis.R track the
# coordinate `coordinate` of setup.R (bufTRS:detN).
#
# Memory: Geyer's estimator needs every chain in memory, [iters, d] per chain
# (the defaults take ~7GB).
# ------------------------------------------------------------------------------
rm(list = ls())

library(optparse)

source("setup.R") # Data, kernels, initializations

# -----
# Command-line arguments
# -----

option_list <- list(
  make_option("--seed",      type = "integer",   default = 1),
  make_option("--iters",     type = "integer",   default = 1e6,           help = "chain length"),
  make_option("--burnin",    type = "integer",   default = 1e4),
  make_option("--reps",      type = "integer",   default = 10,            help = "number of parallel chains"),
  make_option("--overwrite", action = "store_true", default = FALSE,      help = "recompute and overwrite an existing output file"),
  make_option("--cores",     type = "integer",   default = parallel::detectCores() - 1, help = "number of parallel workers")
)
config <- parse_args(OptionParser(option_list = option_list))
config$help <- NULL

doParallel::registerDoParallel(cores = config$cores)

# -------
# Run
# -------
tic <- Sys.time()

dir.create("results", showWarnings = FALSE)
output_file <- "results/asympvar.RData"

if (!config$overwrite && file.exists(output_file)) {
  cat(sprintf("Output already exists, skipping: %s\n", output_file))
  quit(save = "no")
}

# The asymptotic variance doesn't depend on initialization: always start from the mode
rinit <- make_rinit("mode")
mcmc <- function() sample_chain(config$iters, config$burnin, rinit, single_kernel, as.numeric)$xs # all indicators

set.seed(config$seed)

cat(sprintf("Sampling: %d chains x %d iterations\n", config$reps, config$iters))
chains <- foreach(r = 1:config$reps, .packages = "llagcouplings") %dorng% mcmc()

cat("Computing asymptotic variance (Geyer).\n")
asympvar <- get_asymptotic_variance(chains)

pip <- Reduce(`+`, lapply(chains, colMeans)) / config$reps
chain_means <- do.call(rbind, lapply(chains, colMeans))
within <- colMeans(do.call(rbind, lapply(chains, colVars)))
rhat <- sqrt(((config$iters - 1) / config$iters * within + colVars(chain_means)) / within)
iact <- asympvar$sigma2 / (pip * (1 - pip)) # the target variance of an indicator is pip (1 - pip)
ess <- config$reps * config$iters / iact

cat("Summary of relative standard errors of asymptotic variance estimates (crude, across chains):\n")
print(summary(asympvar$se / asympvar$sigma2))
cat(sprintf("\nTracked coordinate %s: PIP %.3f, asymptotic variance %.4g, IACT %.1f, ESS %.3g, R-hat %.4f\n",
            covariate, pip[coordinate], asympvar$sigma2[coordinate], iact[coordinate], ess[coordinate], rhat[coordinate]))

asympvar_result <- list(config = config, asympvar = asympvar, variable = colnames(data$X), pip = pip, iact = iact, ess = ess,
                        rhat = rhat, coordinate = coordinate)
save(asympvar_result, file = output_file)

toc <- Sys.time()
cat("Done. ")
print(difftime(toc, tic, units = "secs"))
