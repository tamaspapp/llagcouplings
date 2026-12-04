library(llagcouplings)
library(matrixStats)
library(doRNG)

# --------------
# Model and kernel
# --------------

source("protein.R") # Data loader; run all scripts from inst/variable_selection

# Protein activity data (Clyde and Parmigiani, 1998) with the design of Moran et al. (2019): n = 96, p = 88
data <- lit.load_protein()
params <- lit.make_params(data$X, data$y) # g = 100, h = 0.05

kernels <- lit.make_kernels(params)
single_kernel <- kernels$single_kernel
coupled_kernel <- kernels$coupled_kernel

# Approximate relative cost of the coupling kernel
rel_cost_Pbar <- 2

# --------------
# Initializations
# --------------

# "mode": point mass at the posterior mode, found by hill-climbing from the median probability model published by Clyde et al.
# "prior": independent Bernoulli(h) draws
make_rinit <- function(init) switch(init,
  mode = lit.make_rinit(lit.climb(data$mpm, params)$position, params),
  prior = lit.make_prior_rinit(params),
  stop(sprintf("Unknown initialization: %s", init)))

# --------------
# Tracked coordinate
# --------------

# We focus on the interaction of buffer TRS and detergent N: included in the median probability model, with inclusion
# probability 0.67 (the model is uncertain about it), and close to the worst relative inefficiency over the coordinates
covariate <- "bufTRS:detN"
coordinate <- which(colnames(data$X) == covariate)
