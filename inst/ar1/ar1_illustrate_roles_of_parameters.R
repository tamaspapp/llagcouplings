# Roles of the tuning parameters (L, B, T) of the time-averaged unbiased estimator H_{L, B:B+T-1}
# on the AR(1) target N(0,1), f(x) = x, started from independent X_{-L}, Y_0 ~ N(mu0, sig0^2).
#
# Two panels (run with working directory inst/ar1):
#   (left)  Var(F_{L,t}) of the single-term estimator, against t, for several lags L;
#   (right) relative inefficiency of the time-averaged estimator against the burn-in B,
#           for a grid of lags L (line type) and window lengths T (colour).
#
# Exact variances: see helpers_window_var.R.

library(llagcouplings)
library(ggplot2)
library(patchwork)
library(scales)
library(latex2exp)
source("helpers_misc.R")
source("helpers_moments.R")
source("helpers_window_var.R")

# --------------------------------------------------
# Settings
# --------------------------------------------------
rho <- 0.99
mu0 <- 0
sig0 <- sqrt(3)       # N(0, 3) starts
start <- "indep"      # independent X_{-L}, Y_0
Ls <- c(1, 20, 270)   # lags (270 is close to the fixed-point lag at this rho)
Ts <- c(300, 1000, 3000)  # window lengths of the time average
Bmax <- 1500          # largest burn-in / time index shown

# --------------------------------------------------
# Computation
# --------------------------------------------------

# Expected cost of F_{B:M}: L + 2 E[tau] + E[max(0, M - L - tau)] (depends on B only through M)
expected_cost <- function(L, M) {
  t_geo <- auto_geo_decay_t(function(t) surv_fun(t, mu0, sig0, L, rho, start), rho)
  surv <- surv_fun(0:max(M, t_geo), mu0, sig0, L, rho, start)
  tail_mean <- corrected_strided_suffix_series(surv, 1, rho)  # E[max(0, tau - t)], t = 0, 1, ...
  mean_tau <- tail_mean[1]
  mean_excess <- ifelse(L >= M, 0, (M - L) - mean_tau + tail_mean[pmax(M - L, 0) + 1])
  L + 2 * mean_tau + mean_excess
}

# Var(F_{L,t}) as L -> infinity: the terms Delta_{t+jL}, j >= 1, vanish, and X_{t-L} becomes independent
# of the coupled pair (X_s, Y_s)_{s >= 0}, whose X chain starts at stationarity. So
#   Var(F_{inf,t}) = Var(X_{t-L}) + Var(Delta_t),    E[Delta_t] = -mu0 rho^t.
var_singleterm_Linf <- function(t) {
  marginal_var(t, sig0, rho) + mean_diff_squared(t, mu0, sig0, Inf, rho, start) - (mu0 * rho^t)^2
}

compute_grid <- function() {
  asymptotic_var <- (1 + rho) / (1 - rho)  # inefficiency of standard MCMC
  single <- timeavg <- list()
  for (L in Ls) {
    single[[length(single) + 1]] <- data.frame(
      L = L, t = 0:Bmax, variance = var_singleterm_ar1_exact(L, Bmax, rho, mu0, sig0, start))
    for (T in Ts) {
      B <- 0:Bmax
      variance <- var_fixedT(L, Bmax, T, rho, mu0, sig0, start)
      cost <- expected_cost(L, B + T - 1)
      timeavg[[length(timeavg) + 1]] <- data.frame(
        L = L, T = T, B = B, variance = variance, cost = cost,
        relative_inefficiency = variance * cost / asymptotic_var)
      message(sprintf("L = %d, T = %d done", L, T))
    }
  }
  single[[length(single) + 1]] <- data.frame(L = Inf, t = 0:Bmax, variance = var_singleterm_Linf(0:Bmax))
  list(single = do.call(rbind, single), timeavg = do.call(rbind, timeavg))
}

grid <- compute_grid()
L_levels <- c(Ls, Inf)
grid$single$L_f <- factor(grid$single$L, levels = L_levels)
grid$timeavg$L_f <- factor(grid$timeavg$L, levels = L_levels)
grid$timeavg$T_f <- factor(grid$timeavg$T, levels = Ts)

# --------------------------------------------------
# Plot
# --------------------------------------------------
line_types <- setNames(c("solid", "dashed", "dotted", "solid"), L_levels)
L_colours <- setNames(c("grey20", "grey20", "grey20", "grey65"), L_levels)
L_labels <- setNames(TeX(c(Ls, "$\\infty$")), L_levels)
T_colours <- setNames(c("#D55E00", "#009E73", "#0072B2"), Ts)   # colour-blind-safe

# Left: single-term variance. Line type = lag L (this panel provides the L legend).
p_single <- ggplot(grid$single, aes(t, variance, linetype = L_f, colour = L_f)) +
  geom_line(linewidth = 0.4) +
  scale_linetype_manual(values = line_types, labels = L_labels, name = "L") +
  scale_colour_manual(values = L_colours, guide = "none") +
  guides(linetype = guide_legend(override.aes = list(colour = L_colours))) +
  scale_y_log10(breaks = 10^(0:5), labels = label_math(10^.x, format = log10)) +
  coord_cartesian(xlim = c(0, Bmax), ylim = c(0.9, 2e5)) +
  labs(x = "t", y = expression(Var(F[list(L, t)])))

# Right: relative inefficiency of the time-averaged estimator. Colour = window length T, line type = lag L.
p_timeavg <- ggplot(grid$timeavg, aes(B, relative_inefficiency, colour = T_f, linetype = L_f, group = interaction(L_f, T_f))) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(values = T_colours, labels = Ts, name = "T") +
  scale_linetype_manual(values = line_types, guide = "none") +
  scale_y_log10(breaks = c(1, 2, 5, 10)) +
  coord_cartesian(xlim = c(0, Bmax), ylim = c(0.95, 10)) +
  labs(x = "B", y = expression("Relative " * Ineff(F[list(L, B, T)])))

fig <- (p_single + p_timeavg) +
  plot_layout(guides = "collect") &
  theme_bw(base_size = 9) &
  theme(panel.grid.minor = element_blank(), legend.key.height = unit(0.8, "lines"))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/ar1_roles_of_parameters.pdf", fig, width = 16, height = 5.5, units = "cm",
       device = if (Sys.info()[["sysname"]] == "Darwin") function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
       else grDevices::cairo_pdf)
