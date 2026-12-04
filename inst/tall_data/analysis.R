# ------------------------------------------------------------------------------
# Relative inefficiency (vs. the asymptotic-variance baseline) of every configuration, and its expected cost per estimator.
# No MCMC is run; reads the stored coupled chains. Writes ineff_table.{RData,csv}, cost_table.RData (cost with bootstrap intervals and
# the IACT, as read by inst/summary_plot.R) and ineff_curves.pdf to the results folder.
# ------------------------------------------------------------------------------
source("setup.R")

load(file.path(results_dir, "asympvar.RData")) # asympvar_result
asympvar_baseline <- asympvar_result$asympvar$sigma2
fmt <- function(x) formatC(signif(x, 3), format = "fg")

rows <- list(); cost_rows <- list()
pdf(file.path(results_dir, "ineff_curves.pdf"), width = 10, height = 6)
par(mfrow = c(length(inits), length(methods)))
for (init in inits) for (method in methods) {
  slug <- paste(init, method, sep = "_")
  load(file.path(results_dir, sprintf("inference_%s.RData", slug))) # inference_result
  coupled_paths <- inference_result$res_inference
  tuned <- inference_result$parameters_tuning
  taus <- get_taus(coupled_paths)
  F_by_burnin <- get_FBMs(get_Fts(coupled_paths, M = tuned$M), M = tuned$M)
  cost_fun <- function(taus) get_expected_cost_FBM(taus, tuned$L, tuned$M, rel_cost_Pbar)
  cost <- cost_fun(taus)
  set.seed(1)
  cost_ci <- quantile(replicate(boot_reps, cost_fun(sample(taus, replace = TRUE))), c((1 - conf) / 2, 1 - (1 - conf) / 2))
  cost_rows[[slug]] <- data.frame(initialization = init, method = method, L = tuned$L, M = tuned$M, iact = asympvar_result$iact,
                                  cost = cost, cost_lower = cost_ci[[1]], cost_upper = cost_ci[[2]])

  # First stage: (L, B) as chosen by the tuning method
  set.seed(1)
  ci <- bootstrap_ineff_ci(F_by_burnin[tuned$B + 1L, ], taus, tuned$L, tuned$M, rel_cost_Pbar = rel_cost_Pbar,
                           boot_reps = boot_reps, conf = conf)$ci_df
  rows[[slug]] <- data.frame(init = init, tuning = method, replicates = length(coupled_paths), L = tuned$L, B = tuned$B, M = tuned$M,
                             cost = cost, relineff = ci$ineff / asympvar_baseline,
                             lower = ci$ineff_lower / asympvar_baseline, upper = ci$ineff_upper / asympvar_baseline)

  # Second stage ("ours" only): post-hoc leave-one-out choice of B
  if (method == "ours") {
    posthoc <- posthoc_B_loo(coupled_paths, M = tuned$M, rel_cost_Pbar = rel_cost_Pbar, conf = conf)
    rows[[paste0(slug, "_posthoc")]] <- data.frame(init = init, tuning = "ours + post-hoc B", replicates = length(coupled_paths),
      L = tuned$L, B = stats::median(posthoc$B), M = tuned$M, cost = cost, relineff = posthoc$inefficiency / asympvar_baseline,
      lower = posthoc$inefficiency_interval[1] / asympvar_baseline, upper = posthoc$inefficiency_interval[2] / asympvar_baseline)
  }

  # Inefficiency as a function of the burn-in B
  curve <- matrixStats::rowVars(F_by_burnin) * cost / asympvar_baseline
  plot(0:tuned$M, curve, type = "l", log = "y", xlab = "Burn-in B", ylab = "Relative inefficiency", main = slug)
  abline(h = 1, lty = 2); points(tuned$B, rows[[slug]]$relineff, pch = 16, col = "#0072B2")
  if (method == "ours") points(rows[[paste0(slug, "_posthoc")]]$B, rows[[paste0(slug, "_posthoc")]]$relineff, pch = 17, col = "#D55E00")
}
dev.off()

ineff_table <- do.call(rbind, rows); rownames(ineff_table) <- NULL
cost_table <- do.call(rbind, cost_rows); rownames(cost_table) <- NULL
save(cost_table, file = file.path(results_dir, "cost_table.RData"))
save(ineff_table, file = file.path(results_dir, "ineff_table.RData"))
write.csv(ineff_table, file.path(results_dir, "ineff_table.csv"), row.names = FALSE)
print(with(ineff_table, data.frame(init, tuning, replicates, L, B, M, cost = fmt(cost), relineff = fmt(relineff),
                                   ci = sprintf("[%s, %s]", fmt(lower), fmt(upper)))))
