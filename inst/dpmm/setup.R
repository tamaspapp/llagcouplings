library(llagcouplings)
library(matrixStats)
library(doRNG)

# --------------
# Model
# --------------

# Data and model parameters as in Nguyen et al. (2022)
gene_data <- as.matrix(read.csv("data/gene.csv"))
sd0 <- 0.5
sd1 <- 1.3
alpha <- 1.0

# --------------
# MCMC kernels
# --------------

params <- dpmm.make_kernel_params(gene_data, sd0, sd1, alpha)

single_kernel <- function(state) dpmm.single_kernel(state, params)
coupled_kernel <- function(state1, state2) dpmm.coupled_kernel(state1, state2, params)

# Approximate (measured) relative cost of the coupling kernel
rel_cost_Pbar <- 4.4

# --------------
# Test functions
# --------------

## Proportion of points in the top k clusters
lcp <- function(z, k) {
  cluster_sizes <- sort(table(z), decreasing = TRUE)
  n_clusters <- length(cluster_sizes)
  n_points <- length(z)
  
  proportions <- rep(1.0, k)
  n_fill <- min(k, n_clusters)
  proportions[seq_len(n_fill)] <- cumsum(cluster_sizes)[seq_len(n_fill)] / n_points
  
  proportions
}

## Are points (i, j) in the same cluster?
cc_single <- function(z, i, j) as.numeric(z[i] == z[j])

## We only consider LCP(1) and CC(2,4) in this experiment
test_function <- function(z) c(lcp(z, 1), cc_single(z, 2, 4))


# --------------
# Other
# --------------

# Helper to sort out the output files
config_slugger <- function(...) paste(..., method, sep = "_")
