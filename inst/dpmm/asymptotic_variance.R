rm(list = ls())
source("setup.R") 

# --------
# Do parallel MCMC
# --------

seed <- 1

chain_length <- 5e5
burnin <- 5e3
reps <- 20
cores <- parallel::detectCores() - 1

rinit <- function() dpmm.rinit("crp", params)
mcmc <- function() sample_chain(chain_length, burnin, rinit, single_kernel, test_function)$xs

cat("Running parallel MCMC.\n")

set.seed(seed)
doParallel::registerDoParallel(cores = cores)
parmcmc_out <- foreach(r=1:reps, .packages="llagcouplings") %dorng% mcmc()
# --------


# --------
# Calculate asymptotic variance
# --------
cat("Running asymptotic variance calculation.\n")

asympvar_res <- get_asymptotic_variance(parmcmc_out)
# --------


# --------
# Print some diagnostics
# --------
cat("Asymptotic variance estimates:\n")
cat("\nLCP(1) || CC(2,4):\n")
print(signif(asympvar_res$sigma2, 3))
cat("Relative standard errors (rough approximation):\n")
print(signif(asympvar_res$se / asympvar_res$sigma2, 3)) # Relative std. error is < 0.3% for both of the test functions we investigate
# --------


# --------
# Save the results
# --------
asympvar_res$seed <- seed

dir.create("results", showWarnings = FALSE)
save(asympvar_res, file = "results/asympvar.RData")
# --------