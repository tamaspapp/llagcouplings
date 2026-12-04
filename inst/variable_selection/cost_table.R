# Expected cost per unbiased estimator, and cost relative to the IACT of the tracked
# coordinate, for every configuration. No MCMC is run; reads the stored coupled-chain
# output (meeting times) and writes results/cost_table.RData.
# Run from inst/variable_selection.
library(llagcouplings)

rel_cost_Pbar <- 2 # as in setup.R
boot_reps <- 1000
conf <- 0.8

configurations <- expand.grid(
  method = c("JOA2020", "AJ2026", "ours"),
  init = c("mode", "prior"),
  stringsAsFactors = FALSE)

load("results/asympvar.RData") # asympvar_result

cost_row <- function(i) {
  cfg <- configurations[i, ]
  slug <- with(cfg, paste(init, method, sep = "_"))
  load(sprintf("results/inference_%s.RData", slug)) # inference_result
  tuned <- inference_result$parameters_tuning
  taus <- get_taus(inference_result$res_inference)
  cost_fun <- function(taus) get_expected_cost_FBM(taus, tuned$L, tuned$M, rel_cost_Pbar)

  set.seed(1)
  boot <- replicate(boot_reps, cost_fun(sample(taus, replace = TRUE)))
  iact <- asympvar_result$iact[inference_result$coordinate]
  q <- quantile(boot, c((1 - conf) / 2, 1 - (1 - conf) / 2))
  cat(slug, "\n")
  data.frame(initialization = cfg$init, method = cfg$method, L = tuned$L, M = tuned$M, iact = iact,
             cost = cost_fun(taus), cost_lower = q[[1]], cost_upper = q[[2]])
}
cost_table <- do.call(rbind, lapply(seq_len(nrow(configurations)), cost_row))
save(cost_table, file = "results/cost_table.RData")
print(cost_table)
