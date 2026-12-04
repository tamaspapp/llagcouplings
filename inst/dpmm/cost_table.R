# Expected cost per unbiased estimator relative to the IACT of LCP(1), for every DPMM run.
# No MCMC is run; reads stored coupled-chain output and writes results/cost_table.RData.
# The target variance of LCP(1) is estimated from the X-chains of the "ours" runs (late times,
# pooled over replicates); IACT = asymptotic variance / target variance.
# Run from inst/dpmm.
rm(list = ls())
source("setup.R")
load("results/asympvar.RData")

boot_reps <- 1000
conf <- 0.8
lcp1 <- 1 # LCP(1) is the first test function

load_inference <- function(slug) {
  env <- new.env()
  load(sprintf("results/inference_%s.RData", slug), envir = env)
  env$inference_res
}
load_tp <- function(slug) {
  env <- new.env()
  load(sprintf("results/tuning_%s.RData", slug), envir = env)
  env$tuning_res$tuning_params
}

# Target variance of LCP(1): variance across replicates of h(X_t), averaged over late t
hx_var <- function(res) {
  fxs <- sapply(res, function(r) r$xs[, lcp1]) # [M+1, n]
  late <- (nrow(fxs) %/% 2):nrow(fxs)
  mean(matrixStats::rowVars(fxs[late, , drop = FALSE]))
}
target_variance <- c(all_same = hx_var(load_inference("all_same_ours")), crp = hx_var(load_inference("crp_ours")))
print(target_variance)
iact <- asympvar_res$sigma2[lcp1] / mean(target_variance) # pooled over the two runs

cost_row <- function(init, method, taus, L, M) {
  cost_fun <- function(taus) get_expected_cost_FBM(taus, L, M, rel_cost_Pbar)
  set.seed(1)
  boot <- replicate(boot_reps, cost_fun(sample(taus, replace = TRUE)))
  q <- quantile(boot, c((1 - conf) / 2, 1 - (1 - conf) / 2))
  data.frame(init, method, L, M, iact, cost = cost_fun(taus), cost_lower = q[[1]], cost_upper = q[[2]])
}

rows <- list()
for (init in c("all_same", "crp")) for (method in c("AJ2026", "ours", "JOA2020")) {
  slug <- paste(init, method, sep = "_")
  tp <- load_tp(slug)
  rows[[slug]] <- cost_row(init, method, get_taus(load_inference(slug)), tp$L, tp$M)
}

cost_table <- do.call(rbind, rows)
rownames(cost_table) <- NULL
save(cost_table, file = "results/cost_table.RData")
print(cost_table)
