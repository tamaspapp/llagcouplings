# Analyse one dataset, sampler, initialization and tuning rule.
# Run from inst/binary_regression after the inference pipeline.
rm(list = ls())
library(optparse)
source("setup.R")

# -----
# Arguments
# -----

option_list <- list(
  make_option("--dataset", type = "character", default = "sonar"),
  make_option("--algorithm", type = "character", default = "mala"),
  make_option("--init", type = "character", default = "laplace"),
  make_option("--method", type = "character", default = "ours"),
  make_option("--boot_reps", type = "integer", default = 1000),
  make_option("--conf", type = "double", default = 0.8),
  make_option("--make_plots", action = "store_true", default = FALSE)
)
config <- parse_args(OptionParser(option_list = option_list))
config$help <- NULL
slug <- paste(config$dataset, config$algorithm, config$init, config$method, sep = "_")

# -----
# Load inputs
# -----

inference_path <- sprintf("results/inference_%s.RData", slug)
asympvar_path <- sprintf("results/asympvar_%s_%s.RData", config$dataset, config$algorithm)
if (!file.exists(inference_path) || !file.exists(asympvar_path)) stop("Run asymptotic_variance.R and unbiased_mcmc.R first")
load(inference_path) # inference_result
load(asympvar_path) # asympvar_result

coupled_paths <- inference_result$res_inference
tuned <- inference_result$parameters_tuning
coordinate <- inference_result$coordinate
asympvar_baseline <- asympvar_result$asympvar$sigma2[coordinate]

# -----
# First stage: (L, B) as chosen by the tuning method
# -----

F_by_burnin <- get_FBMs(get_Fts(coupled_paths, M = tuned$M), M = tuned$M)
taus <- get_taus(coupled_paths)

set.seed(1)
first_stage_ci <- bootstrap_ineff_ci(F_by_burnin[tuned$B + 1L, ], taus, tuned$L, tuned$M,
                            rel_cost_Pbar = rel_cost_Pbar,
                            boot_reps = config$boot_reps, conf = config$conf)$ci_df
ineff_table <- data.frame(
  dataset = config$dataset, algorithm = config$algorithm, initialization = config$init,
  method = config$method, stage = "First stage", coordinate = coordinate,
  L = tuned$L, B = tuned$B, B_lower = tuned$B, B_upper = tuned$B, T = tuned$T,
  relineff = first_stage_ci$ineff / asympvar_baseline,
  lower = first_stage_ci$ineff_lower / asympvar_baseline, upper = first_stage_ci$ineff_upper / asympvar_baseline)

# -----
# Second stage (ours only): post-hoc leave-one-out choice of B
# -----

if (config$method == "ours") {
  posthoc <- posthoc_B_loo(coupled_paths, M = tuned$M, rel_cost_Pbar = rel_cost_Pbar,
                          conf = config$conf)
  ineff_table <- rbind(ineff_table, data.frame(
    dataset = config$dataset, algorithm = config$algorithm, initialization = config$init,
    method = config$method, stage = "First + post-hoc B", coordinate = coordinate,
    L = tuned$L, B = stats::median(posthoc$B),
    B_lower = posthoc$B_interval[1], B_upper = posthoc$B_interval[2],
    T = tuned$M - stats::median(posthoc$B) + 1,
    relineff = posthoc$inefficiency / asympvar_baseline,
    lower = posthoc$inefficiency_interval[1] / asympvar_baseline,
    upper = posthoc$inefficiency_interval[2] / asympvar_baseline))
}
print(ineff_table)

# -----
# Optional plot: inefficiency as a function of B
# -----

if (config$make_plots) {
  cost_per_estimator <- get_expected_cost_FBM(taus, tuned$L, tuned$M, rel_cost_Pbar)
  ineff_curve <- data.frame(B = 0:tuned$M,
                            point = matrixStats::rowVars(F_by_burnin) * cost_per_estimator)
  pdf(sprintf("results/ineff_curve_%s.pdf", slug), width = 7, height = 4)
  plot(ineff_curve$B, ineff_curve$point / asympvar_baseline, type = "l", log = "y",
       xlab = "Burn-in B", ylab = "Relative inefficiency")
  abline(h = 1, lty = 2)
  points(tuned$B, ineff_table$relineff[1], pch = 16, col = "#0072B2")
  if (nrow(ineff_table) > 1L)
    points(ineff_table$B[2], ineff_table$relineff[2], pch = 17, col = "#D55E00")
  legend("topleft", c("First stage", "Second stage")[seq_len(nrow(ineff_table))],
         pch = c(16, 17)[seq_len(nrow(ineff_table))], col = c("#0072B2", "#D55E00")[seq_len(nrow(ineff_table))])
  dev.off()
}

# -----
# Save
# -----

ineff_result <- list(config = config, parameters_tuning = tuned, rows = ineff_table)
save(ineff_result, file = sprintf("results/ineff_%s.RData", slug))
