# ------------------------------------------------------------------------------
# Summary figure: tuning methods compared across the real-data settings (algorithm + dataset), in the order probit regression,
# Poisson regression, variable selection, DPMM.
#
# Reads saved results only (no MCMC). Run from inst/. Inputs:
#   binary_regression/results/ineff_*.RData, cost_table.RData
#   tall_data/results/ineff_table.RData, cost_table.RData
#   variable_selection/results/ineff_*.RData, cost_table.RData
#   dpmm/results/ineff.RData, cost_table.RData
# Output (real_data_experiments_summary.pdf): two log-scale panels, with a shared legend on the right
#   left   relative inefficiency (inefficiency / asymptotic variance), y-axis capped:
#          estimates above the cap are drawn as triangles labelled with their value
#   right  normalized cost (cost per estimator / IACT)
#
# Encoding: x = setting, colour = tuning method, alpha = initialization.
# ------------------------------------------------------------------------------
library(ggplot2)
library(patchwork)

# ------------------------------------------------------------------------------
# 1. Labels and factor orders
# ------------------------------------------------------------------------------
settings <- c("MALA\nSonar",
              "Gibbs\nSonar",
              "MH-SS\nInsurance",
              "LIT-MH\nProtein",
              "Gibbs\nDPMM")
tunings  <- c("ours", "ours + post-hoc B", "AJ2026", "JOA2020")
inits    <- c("Point mass", "Dispersed")

binreg_setting <- function(algorithm, dataset)
  paste(c(mala = "MALA", gibbs = "Gibbs")[algorithm],
        c(sonar = "Sonar")[dataset], sep = "\n")
binreg_init <- c(mode = "Point mass", laplace = "Dispersed")
tall_init   <- c(mode = "Point mass", laplace = "Dispersed")
varsel_init <- c(mode = "Point mass", prior = "Dispersed")
dpmm_init   <- c(all_same = "Point mass", crp = "Dispersed")

tidy <- function(df) { # fix factor orders so every panel uses the same ordering
  df$setting <- factor(df$setting, levels = settings)
  df$tuning  <- factor(df$tuning,  levels = tunings)
  df$init    <- factor(df$init,    levels = inits)
  df
}

# ------------------------------------------------------------------------------
# 2. Relative inefficiency: one row per (setting, tuning, init) with columns relineff, lower, upper
# ------------------------------------------------------------------------------
configs <- expand.grid(method = c("JOA2020", "AJ2026", "ours"), init = names(binreg_init),
                       algorithm = c("mala", "gibbs"), dataset = "sonar",
                       stringsAsFactors = FALSE)
binreg_files <- with(configs, sprintf("binary_regression/results/ineff_%s_%s_%s_%s.RData",
                                      dataset, algorithm, init, method))
binreg_raw <- do.call(rbind, lapply(binreg_files, function(f) { load(f); ineff_result$rows }))
binreg_ineff <- with(binreg_raw, data.frame(
  setting = binreg_setting(algorithm, dataset),
  tuning  = ifelse(stage == "First stage", method, "ours + post-hoc B"),
  init    = binreg_init[initialization],
  relineff, lower, upper))

load("tall_data/results/ineff_table.RData") # ineff_table; the tuning labels are already those of this figure
tall_ineff <- with(ineff_table, data.frame(
  setting = "MH-SS\nInsurance",
  tuning  = tuning,
  init    = tall_init[init],
  relineff, lower, upper))

varsel_files <- with(expand.grid(init = names(varsel_init), method = c("JOA2020", "AJ2026", "ours"),
                                 stringsAsFactors = FALSE),
                     sprintf("variable_selection/results/ineff_%s_%s.RData", init, method))
varsel_raw <- do.call(rbind, lapply(varsel_files, function(f) { load(f); ineff_result$rows }))
varsel_ineff <- with(varsel_raw, data.frame(
  setting = "LIT-MH\nProtein",
  tuning  = ifelse(stage == "First stage", method, "ours + post-hoc B"),
  init    = varsel_init[initialization],
  relineff, lower, upper))

load("dpmm/results/ineff.RData") # ineff_table
dpmm_ineff <- with(ineff_table, data.frame(
  setting = "Gibbs\nDPMM",
  tuning  = ifelse(stage == "First + post-hoc B", "ours + post-hoc B",
                   c(Ours = "ours", AJ2026 = "AJ2026", JOA2020 = "JOA2020")[method]),
  init    = dpmm_init[init],
  relineff, lower, upper))

ineff_df <- tidy(rbind(binreg_ineff, tall_ineff, varsel_ineff, dpmm_ineff))

# ------------------------------------------------------------------------------
# 3. Normalized cost = expected cost per estimator / IACT.
#    The post-hoc B row shares the first-stage cost, so it copies the "ours" row.
# ------------------------------------------------------------------------------
load("binary_regression/results/cost_table.RData") # cost_table
binreg_cost <- with(cost_table, data.frame(
  setting = binreg_setting(algorithm, dataset), tuning = method, init = binreg_init[initialization],
  relcost = cost / iact, lower = cost_lower / iact, upper = cost_upper / iact))

load("tall_data/results/cost_table.RData") # overwrites cost_table
tall_cost <- with(cost_table, data.frame(
  setting = "MH-SS\nInsurance", tuning = method, init = tall_init[initialization],
  relcost = cost / iact, lower = cost_lower / iact, upper = cost_upper / iact))

load("variable_selection/results/cost_table.RData") # overwrites cost_table
varsel_cost <- with(cost_table, data.frame(
  setting = "LIT-MH\nProtein", tuning = method, init = varsel_init[initialization],
  relcost = cost / iact, lower = cost_lower / iact, upper = cost_upper / iact))

load("dpmm/results/cost_table.RData") # overwrites cost_table
dpmm_cost <- with(cost_table, data.frame(
  setting = "Gibbs\nDPMM", tuning = c(ours = "ours", AJ2026 = "AJ2026", JOA2020 = "JOA2020")[method],
  init = dpmm_init[init],
  relcost = cost / iact, lower = cost_lower / iact, upper = cost_upper / iact))

cost_df <- rbind(binreg_cost, tall_cost, varsel_cost, dpmm_cost)
cost_df <- tidy(rbind(cost_df, transform(subset(cost_df, tuning == "ours"), tuning = "ours + post-hoc B")))

# ------------------------------------------------------------------------------
# 4. Shared plot style
# ------------------------------------------------------------------------------
dodge <- position_dodge(width = 0.8) # the two inits sit side by side within each tuning method
scales_by_tuning <- list(
  scale_colour_manual(values = c("ours" = "#0072B2", "ours + post-hoc B" = "#009E73",
                                 "AJ2026" = "#E69F00", "JOA2020" = "#D55E00"),
                      labels = c("ours" = "Stage 1", "ours + post-hoc B" = "Stage 2",
                                 "AJ2026" = "AJ2026", "JOA2020" = "JOA2020"),
                      guide = guide_legend(order = 1)),   # tuning method first in the legend
  scale_alpha_manual(values = c("Point mass" = 1, "Dispersed" = 0.4),
                     labels = c("Point mass" = "Point", "Dispersed" = "Dispersed"),
                     guide = guide_legend(order = 2)))
base_theme <- list(
  theme_bw(base_size = 12),
  theme(panel.grid.minor = element_blank(), legend.position = "top", legend.box = "vertical"))
legend_labels <- labs(colour = "Tuning", alpha = "Initialization")

# ------------------------------------------------------------------------------
# 5. Panels
#    Left: relative inefficiency, capped at `cap`; the axis starts just
#    below the baseline at 1 and keeps its usual padding at the left and right.
# ------------------------------------------------------------------------------
cap <- 3.6
off <- ineff_df$relineff > cap
zoom_df <- transform(ineff_df,
                     lower = ifelse(lower >= cap, NA, lower),   # drop bars lying entirely above the cap
                     shown = pmin(relineff, cap),               # off-scale estimates sit on the cap
                     label = ifelse(off, formatC(signif(relineff, 2), format = "fg"), NA),
                     shape = ifelse(off, "above axis range", "within axis range"))

p_ineff <- ggplot(zoom_df, aes(setting, shown, colour = tuning, alpha = init, group = interaction(init, tuning))) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_errorbar(aes(ymin = lower, ymax = ifelse(is.na(lower), NA, upper)), width = 0.2, position = dodge) +
  geom_point(aes(shape = shape), size = 2, position = dodge) +
  geom_text(aes(label = label), size = 2.5, angle = 90, hjust = 1.25, na.rm = TRUE,
            position = dodge, show.legend = FALSE) +
  scale_shape_manual(values = c("within axis range" = 16, "above axis range" = 17), guide = "none") +
  scale_y_log10(breaks = c(1, 1.1, 1.2, 1.5, 2, 2.5, 3.5)) +
  coord_cartesian(ylim = c(0.965, 3.8), expand = c(top = FALSE, right = TRUE, bottom = FALSE, left = TRUE)) +
  scales_by_tuning + labs(x = NULL, y = "Relative inefficiency") + legend_labels + base_theme

#    Right: normalized cost
p_cost <- ggplot(cost_df, aes(setting, relcost, colour = tuning, alpha = init, group = interaction(init, tuning))) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2, position = dodge) +
  geom_point(size = 2, position = dodge) +
  scale_y_log10() +
  scales_by_tuning + labs(x = NULL, y = "Normalized cost") + legend_labels + base_theme

# ------------------------------------------------------------------------------
# 6. Combine side by side with one shared legend on the right of the panels, and save
# ------------------------------------------------------------------------------
p <- (p_ineff + p_cost) + plot_layout(guides = "collect") &
  theme(legend.position = "right", legend.box = "vertical", legend.key.width = unit(0.7, "lines"), legend.text = element_text(size = 9.5), legend.title = element_text(size = 10.5), legend.margin = margin(0, 0, 0, 0),
        legend.spacing.x = unit(2, "lines"), legend.spacing.y = unit(0.8, "lines"))
ggsave("real_data_experiments_summary.pdf", p, width = 11, height = 3.8, device = cairo_pdf)
