# ------------------------------------------------------------------------------
# Baseline for the experiment: asymptotic variance and IACT of each coordinate
# of one (dataset, algorithm), from long single-chain runs (Geyer's initial
# sequence estimator, get_asymptotic_variance()). Also records the coordinate
# with the largest IACT, which unbiased_mcmc.R and analysis.R then track.
#
# Memory: Geyer's estimator needs every chain in memory, [iters, d] per chain.
# The defaults (10 chains x 5e6 iterations, d = 61) take ~24GB. On a smaller
# machine lower --reps/--iters, or run (dataset, algorithm) pairs separately.
# ------------------------------------------------------------------------------
rm(list = ls())

library(optparse)

source("setup.R") # Data loaders, Laplace approximation, kernel/init factories

# -----
# Command-line arguments
# -----

option_list <- list(
  make_option("--dataset",   type = "character", default = "sonar"),
  make_option("--prior_var", type = "double",     default = 10),
  make_option("--algorithm", type = "character", default = "mala",        help = "'mala' or 'gibbs'"),
  make_option("--seed",      type = "integer",   default = 1),
  make_option("--iters",     type = "integer",   default = 5e6,           help = "chain length"),
  make_option("--reps",      type = "integer",   default = 10,            help = "number of parallel chains"),
  make_option("--make_plots", action = "store_true", default = FALSE,     help = "save diagnostic plots to results/"),
  make_option("--overwrite", action = "store_true", default = FALSE,      help = "recompute and overwrite an existing output file"),
  make_option("--cores",     type = "integer",   default = parallel::detectCores() - 1, help = "number of parallel workers")
)
config <- parse_args(OptionParser(option_list = option_list))
config$help <- NULL

doParallel::registerDoParallel(cores = config$cores)

slug <- paste(config$dataset, config$algorithm, sep = "_")
cat(sprintf("Configuration: %s\n", slug))

# -----
# Diagnostics
# -----

print_asympvar_summaries <- function(asympvar) {
  rel_ses <- asympvar$se / asympvar$sigma2
  cat("Summary of relative standard errors of asymptotic variance estimates (crude, across chains):\n")
  print(summary(rel_ses))
  invisible(asympvar)
}

plot_asympvar_summaries <- function(asympvar) {
  coords <- asympvar$coords
  means <- asympvar$sigma2
  ses <- asympvar$se

  plot(coords, means, xlab = "Coordinate", ylab = "Asymptotic variance", log = "y",
       main = sprintf("Asymptotic variance in each coordinate (d = %d)", length(coords)))
  suppressWarnings(
    arrows(coords, means - 2 * ses, coords, means + 2 * ses, angle = 90, code = 3, length = 0.05)
  )
  invisible(asympvar)
}

# Sample variance per coordinate, pooled across chains (for IACT)
pooled_sample_var <- function(chains) {
  N <- length(chains); n <- nrow(chains[[1]]); d <- ncol(chains[[1]])
  grand_mean <- Reduce(`+`, lapply(chains, colSums)) / (N * n)
  ss <- Reduce(`+`, lapply(chains, function(ch) colSums(sweep(ch, 2, grand_mean)^2)))
  ss / (N * n - 1)
}

plot_iact <- function(iact) {
  coords <- seq_along(iact)
  plot(coords, iact, xlab = "Coordinate", ylab = "Integrated autocorrelation time",
       main = sprintf("Integrated autocorrelation time (d = %d)", length(iact)), pch = 19)
  invisible(iact)
}

# -------
# Run
# -------
tic <- Sys.time()

dir.create("results", showWarnings = FALSE)
output_file <- sprintf("results/asympvar_%s.RData", slug)

if (!config$overwrite && file.exists(output_file)) {
  cat(sprintf("Output already exists, skipping: %s\n", output_file))
  quit(save = "no")
}

# The asymptotic variance doesn't depend on initialization: always start from the Laplace approximation
model <- setup_model(config$dataset, config$algorithm, "laplace", config$prior_var)
rinit <- model$rinit
kernels <- model$kernels

mcmc <- function() sample_chain(config$iters, burnin = 0, rinit, kernels$single_kernel)$xs

set.seed(config$seed)

cat(sprintf("Sampling: %d chains x %d iterations, no burn-in: %s\n", config$reps, config$iters, slug))
chains <- foreach(r = 1:config$reps, .packages = "llagcouplings") %dorng% mcmc()

cat("Computing asymptotic variance (Geyer).\n")
asympvar <- get_asymptotic_variance(chains)
target_variance <- pooled_sample_var(chains)
iact <- asympvar$sigma2 / target_variance
print_asympvar_summaries(asympvar)

if (config$make_plots) {
  pdf(sprintf("results/asympvar_%s_summary.pdf", slug))
  plot_asympvar_summaries(asympvar)
  dev.off()

  pdf(sprintf("results/asympvar_%s_iact.pdf", slug))
  plot_iact(iact)
  dev.off()
}

worst_iact_coordinate <- which.max(iact)
cat(sprintf("Highest IACT: coordinate %d (%.3g)\n", worst_iact_coordinate, iact[worst_iact_coordinate]))
asympvar_result <- list(config = config, asympvar = asympvar, iact = iact,
                        target_variance = target_variance,
                        worst_iact_coordinate = worst_iact_coordinate)
save(asympvar_result, file = output_file)

toc <- Sys.time()
cat(sprintf("Done: %s. ", slug))
print(difftime(toc, tic, units = "secs"))
