library(llagcouplings)
library(matrixStats)
library(doRNG)

# --------------
# Settings
# --------------

results_dir <- "results"; dir.create(results_dir, showWarnings = FALSE) # all outputs, including the baseline

doParallel::registerDoParallel(cores = parallel::detectCores() - 1)

inits <- c("mode", "laplace")            # point mass at the posterior mode, or the Laplace approximation N(theta_hat, V)
methods <- c("AJ2026", "JOA2020", "ours") # tuning methods

baseline_reps <- 10; baseline_iters <- 1e6; baseline_burnin <- 1e4 # single long chains for the asymptotic variance
reps_per_tuning_iter <- 100; iter_tuning <- 50; tuning_burnin <- 2 # tuning rounds; the first tuning_burnin are discarded by "ours"
n_inference <- 1e4                # independent unbiased estimators in the inference run
max_iterations <- 1e5                     # iteration cap for meeting times
eps_L <- 0.2; eps_T <- 0.2; L0_tuning <- 1
boot_reps <- 1000; conf <- 0.8            # bootstrap intervals in analysis.R

# Approximate relative cost of the coupling kernel (measured 2.07 here: 52 us per single step, 108 us per coupled step)
rel_cost_Pbar <- 2

# --------------
# Data
# --------------

# French motor claims (freMTPL2freq, OpenML dataset 41214), n = 678,013, response = claim count. Poisson regression with link log(1 + e^eta)
# (the MH-SS paper's), preprocessed as in the paper: every non-intercept column standardised. Small design (d = 9): area as an
# ordinal score, vehicle power/age, driver age, bonus-malus, log density, gas type, and log exposure (the link has no offset).
# Downloads the data (36 MB, OpenML) on first use. Written to a temporary file and checksummed, so a partial download is never kept.
fetch_fremtpl <- function(path = "data/freMTPL2freq.arff",
                          url = "https://openml.org/data/v1/download/20649148/freMTPL2freq.arff",
                          md5 = "f8875568bf0ca622929105197e2db613") {
  if (file.exists(path)) return(path)
  message("Downloading freMTPL2freq (36 MB) from OpenML to ", path)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  tmp <- tempfile(tmpdir = dirname(path))
  on.exit(unlink(tmp))
  old <- options(timeout = max(600, getOption("timeout"))); on.exit(options(old), add = TRUE)
  download.file(url, tmp, mode = "wb")
  if (unname(tools::md5sum(tmp)) != md5) stop("Checksum mismatch for the file downloaded from ", url)
  if (!file.rename(tmp, path)) stop("Could not move the download to ", path)
  path
}

make_fremtpl <- function() {
  d <- read.csv(fetch_fremtpl(), header = FALSE, comment.char = "@", quote = "'", stringsAsFactors = FALSE,
                col.names = c("IDpol", "ClaimNb", "Exposure", "Area", "VehPower", "VehAge", "DrivAge", "BonusMalus",
                              "VehBrand", "VehGas", "Density", "Region"))
  d <- d[!is.na(d$ClaimNb) & d$VehGas %in% c("Regular", "Diesel"), ]
  X <- cbind(area = match(d$Area, LETTERS), veh_power = d$VehPower, veh_age = d$VehAge, driv_age = d$DrivAge,
             bonus_malus = d$BonusMalus, log_density = log(d$Density), diesel = as.numeric(d$VehGas == "Diesel"),
             log_exposure = log(d$Exposure))
  list(y = as.numeric(d$ClaimNb), X = cbind(intercept = 1, scale(X)))
}
data <- make_fremtpl()

# --------------
# Model and kernel: MH-SS-2 (library kernels with the paper's bounds and tuning: lambda = 1.5, proposal covariance lambda^2 V / d)
# --------------

params <- mhss.make_params(data$X, data$y, "poisson", order = 2)
kernels <- mhss.make_kernels(params)
single_kernel <- kernels$single_kernel
coupled_kernel <- kernels$coupled_kernel

make_rinit <- function(init) switch(init,
  mode = mhss.make_rinit(params, scale = 0),
  laplace = mhss.make_rinit(params, scale = 1),
  stop(sprintf("Unknown initialization: %s", init)))

# --------------
# Test function
# --------------

# The intercept (the first entry of the parameter vector). Every coordinate behaves alike here: the Hessian-preconditioned proposal
# gives them the same IACT, and their relative inefficiencies agree within noise.
test_function <- function(position) position[[1]]
test_function_name <- "intercept"
