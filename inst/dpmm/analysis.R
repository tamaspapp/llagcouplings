# ------------------------------------------------------------------------------
# Compare tuning methods:
#   1. relative inefficiency table
#   2. figure with variance of the single-term estimator vs t, and with 
#      inefficiency of the time-averaged estimator vs B (all_same init only)
# ------------------------------------------------------------------------------
rm(list=ls())
library(matrixStats)
library(ggplot2)
library(patchwork)
source("setup.R")
source("restart_inference.R")
load("results/asympvar.RData")
doParallel::registerDoParallel(cores = max(1L, parallel::detectCores() - 1L))

select_lcp1 <- select_coordinate(1) # we only look at LCP(1) in this analysis
rel <- function(ineff) ineff / asympvar_res$sigma2[1] # relative to standard MCMC

boot_reps <- 1000
boot_conf <- 0.8
boot_ci <- function(f, ...) {
  set.seed(1) # Fix the seed so results don't depend on call order
  f(..., boot_reps = boot_reps, conf = boot_conf)
}

# Load saved results from results/{inference,tuning}_<slug>.RData
load_inference <- function(slug) {
  env <- new.env()
  load(sprintf("results/inference_%s.RData", slug), envir = env)
  env$inference_res
}
load_run <- function(slug) {
  env <- new.env()
  load(sprintf("results/tuning_%s.RData", slug), envir = env)
  list(res = load_inference(slug), tp = env$tuning_res$tuning_params)
}

# ------------------------------------------------------------------------------
# 1. Relative inefficiency table
# ------------------------------------------------------------------------------
runs <- list(all_same_AJ2026 = load_run("all_same_AJ2026"), all_same_ours = load_run("all_same_ours"),
             crp_AJ2026      = load_run("crp_AJ2026"),      crp_ours      = load_run("crp_ours"),
             all_same_JOA2020 = load_run("all_same_JOA2020"), crp_JOA2020 = load_run("crp_JOA2020"))

table_row <- function(init, method, stage, L, B, T, cost, point, lower, upper)
  data.frame(init, method, stage, L, B, T, cost,
             relineff = rel(point), lower = rel(lower), upper = rel(upper))

# Bootstrap CI for the inefficiency of the time-averaged estimator (all B, or the given B).
# With `corrected = TRUE`, runs listed in `tail_big_t` use the geometric-tail-corrected variance
# with that threshold; otherwise (and always in the table) the raw Monte Carlo variance.
tail_big_t <- c(all_same_ours = 100, all_same_AJ2026 = 100)
ineff_ci <- function(slug, B = NULL, corrected = FALSE) {
  run <- runs[[slug]]
  tail_args <- if (corrected && slug %in% names(tail_big_t)) list(method = "corrected", big_t = tail_big_t[[slug]])
  do.call(boot_ci, c(list(get_ineff_FBM_ci, run$res, test_function = select_lcp1, M = run$tp$M, B = B, rel_cost_Pbar = rel_cost_Pbar), tail_args))$estimate
}

# One row per run; "Ours" gets a second row with the post-hoc choice of B
run_rows <- function(slug) {
  run <- runs[[slug]]
  init <- sub("_(ours|AJ2026|JOA2020)$", "", slug)
  method <- c(ours = "Ours", AJ2026 = "AJ2026", JOA2020 = "JOA2020")[[sub(".*_", "", slug)]]
  tp <- run$tp
  cost <- get_expected_cost_FBM(get_taus(run$res), tp$L, tp$M, rel_cost_Pbar)

  ci <- ineff_ci(slug, B = tp$B)
  rows <- table_row(init, method, "First stage", tp$L, tp$B, tp$T, cost,
                    ci$point, ci$lower, ci$upper)
  if (method == "Ours") {
    ph <- posthoc_B_loo(run$res, test_function = select_lcp1, M = tp$M, rel_cost_Pbar = rel_cost_Pbar, conf = boot_conf)
    B <- median(ph$B)
    rows <- rbind(rows, table_row(init, method, "First + post-hoc B", tp$L, B, tp$M - B + 1, cost,
                                  ph$inefficiency, ph$inefficiency_interval[1], ph$inefficiency_interval[2]))
  }
  rows
}

ineff_table <- do.call(rbind, lapply(names(runs), run_rows))
print(transform(ineff_table, cost = round(cost), relineff = signif(relineff, 3),
                lower = signif(lower, 3), upper = signif(upper, 3)))
save(ineff_table, file = "results/ineff.RData") # read by ../summary_plot.R and ../appendix_table.R

# ------------------------------------------------------------------------------
# 2. Figure (all_same initialization only)
# ------------------------------------------------------------------------------
all_same <- ineff_table[ineff_table$init == "all_same", ]
all_same$selection <- ifelse(all_same$stage == "First + post-hoc B", "Post-hoc", "Initial")

# Methods ordered by L; the same scales are used in both panels so one legend is shared
method_L <- with(all_same[!duplicated(all_same$method), ], setNames(L, method))
method_order <- names(sort(method_L))
method_color <- c(Ours = "#D55E00", AJ2026 = "#0072B2", JOA2020 = "#009E73")[method_order]
method_label <- sprintf("%-3d (%s)", method_L[method_order], method_order)
shared_scales <- list(
  scale_color_manual(name = "Lag L", values = method_color, breaks = method_order, labels = method_label, drop = FALSE),
  scale_fill_manual(name = "Lag L", values = method_color, breaks = method_order, labels = method_label, drop = FALSE),
  scale_shape_manual(name = "Burn-in B", values = c("Initial" = 16, "Post-hoc" = 17)),
  scale_linetype_manual(name = NULL, values = c("Standard MCMC" = "dashed"), labels = c("Standard MCMC" = "MCMC baseline")))

## This helper fixes the plotting order
by_method <- function(df) { df$method <- factor(df$method, levels = method_order); df }

## Build one data frame per method with `f(method)`, stack them, and fix the plotting order
stack_methods <- function(methods, f) by_method(do.call(rbind, lapply(methods, f)))


# -------------
# Panel 1: inefficiency curves, time-averaged estimator
# -------------

ineff_curve_one <- function(m) {
  ci <- ineff_ci(paste0("all_same_", sub("Ours", "ours", m)), corrected = TRUE)
  data.frame(t = ci$B, relineff = rel(ci$point), lower = rel(ci$lower), upper = rel(ci$upper), method = m)
}
ineff_curve <- stack_methods(c("Ours", "AJ2026"), ineff_curve_one)

plt_ineff <-
  ggplot(ineff_curve, aes(x = t, y = relineff, color = method, fill = method)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.2, color = NA) +
  geom_line() +
  geom_hline(aes(yintercept = 1, linetype = "Standard MCMC"), color = "black", inherit.aes = FALSE) +
  geom_point(data = by_method(subset(all_same, method != "JOA2020")),
             aes(x = B, y = relineff, shape = selection), size = 2.5) +
  shared_scales +
  labs(x = "Burn-in B", y = "Relative inefficiency", title = "Inefficiency of time-averaged estimator") +
  scale_y_log10() +
  theme_bw()


# -------------
# Panel 2: variance curves, single-term estimator
# -------------

M_plot <- 700

## Avoid truncation error by fitting geometric tail models
big_t <- c(Ours = 100, 
           AJ2026 = 100, 
           JOA2020 = 50)

## Retrieve unbiased MCMC estimators, extending runs that stop short of M_plot
res_var <- list(Ours = runs$all_same_ours$res, 
                AJ2026 = runs$all_same_AJ2026$res,
                JOA2020 = runs$all_same_JOA2020$res)
res_var <- lapply(res_var, extend_inference_runs, M_new = M_plot,
                  single_kernel = single_kernel, test_function = test_function)

get_variance_curve <- function(method_label) {
  res <- res_var[[method_label]]
  big_t <- big_t[[method_label]]
  
  ci <- boot_ci(get_var_Ft_ci, res, test_function = select_lcp1, M = M_plot, method = "corrected", big_t = big_t)$estimate
  data.frame(t = ci$t, variance = ci$point, lower = ci$lower, upper = ci$upper, method = method_label)
}
variance_curve <- stack_methods(method_order, get_variance_curve)

## Standard MCMC term
var_fxs <- rowVars(get_fxs(res_var$Ours, test_function = select_lcp1, M = M_plot))
standard_curve <- data.frame(t = 0:M_plot, variance = var_fxs)

# Variance at each method's selected B
variance_at_B <- merge(data.frame(method = all_same$method, t = all_same$B, selection = all_same$selection),
                       variance_curve, by = c("method", "t"), sort = FALSE)
stopifnot(nrow(variance_at_B) == nrow(all_same))

plt_var <-
  ggplot() +
  geom_ribbon(data = variance_curve, aes(x = t, ymin = lower, ymax = upper, fill = method), alpha = 0.2, color = NA) +
  geom_line(data = variance_curve, aes(x = t, y = variance, color = method)) +
  geom_line(data = standard_curve, aes(x = t, y = variance, linetype = "Standard MCMC"), color = "black") +
  geom_point(data = variance_at_B, aes(x = t, y = variance, color = method, shape = selection), size = 2.5) +
  shared_scales +
  scale_y_log10() +
  labs(x = "Time index t", y = "Variance", title = "Variance of single-term estimator") +
  theme_bw() +
  guides(color = guide_legend(order = 1), fill = guide_legend(order = 1),
         shape = guide_legend(order = 2), linetype = guide_legend(order = 3))

## Combine: legend is taken from the left-hand panel and shown once on the right
no_guides <- guides(color = "none", fill = "none", shape = "none", linetype = "none")
combined_plot <- (plt_var + (plt_ineff + no_guides)) +
  plot_layout(guides = "collect") & theme(legend.position = "right")
ggsave("figures/dpmm_estimators.pdf", combined_plot, width = 11, height = 4, device = cairo_pdf)
