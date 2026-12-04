# Truncation error of Monte Carlo variance estimates, and its geometric-tail correction.
#
# AR(1) with rho = 0.999, L = 1, pi_0 = N(0, 3) with independent initial states. We run n_repeats batches of
# n_chains coupled chains up to t_max, and plot, against t, the exact value and the uncorrected and corrected
# Monte Carlo estimates of (a) the Lipschitz variance bound E[ceil((tau - t)_+ / L)^2], and the variances of
# (b) the single-term and (c) the time-averaged estimators. The correction fits a geometric tail beyond the
# threshold big_t, chosen by inspecting the meeting-time survivor and the L1/L2 decay of Delta_t.
#
# Results are cached in results/ar1_truncation.rds; delete the file to rerun (about a minute).
# Run with working directory inst/ar1.

library(llagcouplings)
library(matrixStats)
library(ggplot2)
source("helpers_misc.R")
source("helpers_moments.R")

# --------------------------------------------------
# Settings
# --------------------------------------------------
mu0 <- 0; sig0 <- sqrt(3); init <- "indep"
rho <- 0.999; L <- 1; t_max <- 20000
n_chains <- 1e4; n_repeats <- 5
big_t <- 1500       # ~83% quantile of tau
results_file <- "results/ar1_truncation.rds"

# --------------------------------------------------
# Exact values and Monte Carlo estimates (cached)
# --------------------------------------------------
ts <- 0:t_max
curve <- function(value, quantity, estimate, rep = NA) data.frame(t = ts, value, quantity, estimate, rep)

if (!file.exists(results_file)) {
  surv <- surv_fun(ts, mu0, sig0, L, rho, init)
  out <- rbind(
    curve(corrected_weighted_strided_suffix_series(surv, L, rho), "var_bound", "exact"),
    curve(var_singleterm_ar1_exact(L, t_max, rho, mu0, sig0, start = init), "var_singleterm", "exact"),
    curve(var_timeavg_ar1_exact(L, t_max, rho, mu0, sig0, start = init), "var_timeavg", "exact"))

  set_seeds(12345)
  for (r in 1:n_repeats) {
    chains <- replicate(n_chains, l_lag_ar1_reflmax_gauss_init(mu0, sig0, L, t_max, rho, init), simplify = FALSE)
    taus <- get_taus(chains)
    Deltas <- get_Deltas_list(chains)
    Fts <- get_Fts(chains, M = t_max)
    var_Fts <- rowVars(Fts)
    var_FBMs <- rowVars(get_FBMs(Fts))
    fit <- fit_geom_tail_params(Deltas, taus, big_t)
    out <- rbind(out,
      curve(var_bound_geomtail(taus, ts, L, Inf), "var_bound", "mc", r),
      curve(var_bound_geomtail(taus, ts, L, big_t), "var_bound", "corrected", r),
      curve(var_Fts, "var_singleterm", "mc", r),
      curve(var_Fts + get_var_Ft_offset(Deltas, taus, L, t_max, fit), "var_singleterm", "corrected", r),
      curve(var_FBMs, "var_timeavg", "mc", r),
      curve(var_FBMs + get_var_FBM_offset(Deltas, taus, L, t_max, fit), "var_timeavg", "corrected", r))
    rm(chains, Fts)
  }
  dir.create("results", showWarnings = FALSE)
  saveRDS(out, results_file)
}
df <- readRDS(results_file)

# --------------------------------------------------
# Plot
# --------------------------------------------------
titles <- c(   # plotmath, parsed by the facet labeller
  var_bound      = "'(a)'~~E*group('[', (tau - t)[scriptscriptstyle('+')]^2, ']')",
  var_singleterm = "'(b)'~~Var(F[1*','*t])",
  var_timeavg    = "'(c)'~~Var(F[1*','*t*','*M - t + 1])")
estimates <- c(mc = "Monte Carlo", corrected = "Corrected", exact = "Ground truth")
df$quantity <- factor(titles[df$quantity], levels = titles)
df$estimate <- factor(df$estimate, levels = names(estimates))
df <- df[order(df$estimate), ]   # exact drawn last, on top

fig <- ggplot(df, aes(t, value, colour = estimate, alpha = estimate, group = interaction(estimate, rep))) +
  geom_line() +
  scale_x_continuous(breaks = seq(0, t_max, 10000), labels = scales::label_comma()) +
  facet_wrap(~quantity, scales = "free_y", nrow = 1, labeller = label_parsed) +
  scale_y_log10(breaks = scales::trans_breaks("log10", function(x) 10^x), labels = scales::label_log()) +
  scale_colour_manual(values = c(mc = "steelblue", corrected = "darkorange", exact = "black"), labels = estimates) +
  scale_alpha_manual(values = c(mc = 0.5, corrected = 0.5, exact = 1), guide = "none") +
  guides(colour = guide_legend(override.aes = list(alpha = 1, linewidth = 1))) +
  labs(x = "t", y = NULL, colour = NULL) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.text = element_text(hjust = 0), strip.background = element_blank(),
        legend.key.height = unit(0.8, "lines"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/ar1_truncation.pdf", fig, width = 16, height = 5.5, units = "cm",
       device = if (Sys.info()[["sysname"]] == "Darwin") function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
       else grDevices::cairo_pdf)
