# ------------------------------------------------------------------------------
# Appendix results table: tuning methods compared across real-data experiments.
#
# Reads saved results only (no MCMC). Run from inst/. Inputs:
#   binary_regression/results/ineff_*.RData
#   dpmm/results/ineff.RData
#   variable_selection/results/ineff_*.RData
#   tall_data/results/ineff_table.RData
# Prints the exact (unrounded) tuning parameters and relative-inefficiency
# estimates / bootstrap interval endpoints to the R terminal, one row per
# (algorithm, dataset, tuning method, initialization), in the order of the
# appendix table: probit regression, Poisson regression, variable selection, DPMM. Rounding and LaTeX formatting are left to the reader.
# ------------------------------------------------------------------------------

alg_label  <- c(mala = "MALA", gibbs = "Gibbs")
data_label <- c(sonar = "Sonar")
init_label <- c(dispersed = "Dispersed", point_mass = "Point-mass")
tuning_levels <- c("JOA2020", "AJ2026", "Stage 1", "Stage 2")

# Stage 1 = first stage of our method; Stage 2 = after post-hoc refinement of B.
tuning_label <- function(method, stage)
  ifelse(stage == "First + post-hoc B", "Stage 2",
         ifelse(method %in% c("ours", "Ours"), "Stage 1", method))

keep <- c("alg", "dataset", "tuning", "init", "L", "B", "T", "relineff", "lower", "upper")

# ------------------------------------------------------------------------------
# 1. Binary regression (MALA, Gibbs on Sonar); laplace = dispersed, mode = point mass
# ------------------------------------------------------------------------------
configs <- expand.grid(method = c("JOA2020", "AJ2026", "ours"), init = c("laplace", "mode"),
                       algorithm = c("mala", "gibbs"), dataset = "sonar",
                       stringsAsFactors = FALSE)
binreg_files <- with(configs, sprintf("binary_regression/results/ineff_%s_%s_%s_%s.RData",
                                      dataset, algorithm, init, method))
binreg_raw <- do.call(rbind, lapply(binreg_files, function(f) {
  load(f); ineff_result$rows[, c("method", "stage", "initialization", "algorithm", "dataset",
                                 "L", "B", "T", "relineff", "lower", "upper")] }))
binreg <- with(binreg_raw, data.frame(
  alg = alg_label[algorithm], dataset = data_label[dataset],
  tuning = tuning_label(method, stage),
  init = init_label[c(laplace = "dispersed", mode = "point_mass")[initialization]],
  L, B, T, relineff, lower, upper))

# ------------------------------------------------------------------------------
# 2. DPMM, Gibbs on the Gene (RNAseq) data; crp = dispersed, all_same = point mass
# ------------------------------------------------------------------------------
load("dpmm/results/ineff.RData") # ineff_table
dpmm <- with(ineff_table, data.frame(
  alg = "Gibbs", dataset = "DPMM",
  tuning = tuning_label(method, stage),
  init = init_label[c(crp = "dispersed", all_same = "point_mass")[as.character(init)]],
  L, B, T, relineff, lower, upper))

# ------------------------------------------------------------------------------
# 3. Variable selection, LIT-MH on the Protein data; prior = dispersed, mode = point mass
# ------------------------------------------------------------------------------
varsel_files <- with(expand.grid(init = c("prior", "mode"), method = c("JOA2020", "AJ2026", "ours"),
                                 stringsAsFactors = FALSE),
                     sprintf("variable_selection/results/ineff_%s_%s.RData", init, method))
varsel_raw <- do.call(rbind, lapply(varsel_files, function(f) {
  load(f)
  cbind(ineff_result$rows[, c("method", "stage", "L", "B", "T", "relineff", "lower", "upper")],
        initialization = sub("^ineff_([a-z]+)_.*$", "\\1", basename(f))) }))
varsel <- with(varsel_raw, data.frame(
  alg = "LIT-MH", dataset = "Protein",
  tuning = tuning_label(method, stage),
  init = init_label[c(prior = "dispersed", mode = "point_mass")[initialization]],
  L, B, T, relineff, lower, upper))

# ------------------------------------------------------------------------------
# 4. Poisson regression, MH-SS on the insurance claims data; laplace = dispersed, mode = point mass.
#    T = M - B + 1, as in the other experiments (B is the median across replicates for Stage 2).
# ------------------------------------------------------------------------------
load("tall_data/results/ineff_table.RData") # ineff_table
tall <- with(ineff_table, data.frame(
  alg = "MH-SS", dataset = "Insurance",
  tuning = c(AJ2026 = "AJ2026", JOA2020 = "JOA2020", ours = "Stage 1", "ours + post-hoc B" = "Stage 2")[tuning],
  init = init_label[c(laplace = "dispersed", mode = "point_mass")[init]],
  L, B, T = M - B + 1, relineff, lower, upper))

# ------------------------------------------------------------------------------
# 5. Assemble in the appendix table's order and print exact values
# ------------------------------------------------------------------------------
tab <- rbind(binreg, tall, varsel, dpmm)[, keep]
rownames(tab) <- NULL
row_order <- order(
  match(paste(tab$alg, tab$dataset),
        c("MALA Sonar", "Gibbs Sonar", "MH-SS Insurance", "LIT-MH Protein", "Gibbs DPMM")),
  match(tab$tuning, tuning_levels),
  match(tab$init, init_label))
tab <- tab[row_order, ]

options(width = 200, digits = 10)
print(tab, row.names = FALSE)
