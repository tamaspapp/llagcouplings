# Burn-in selection at lag L = 1: where do the quantile rule and the second-moment rule put B?
#
# For two initializations (point mass; Gaussian start coupled with correlation 0.9) and
# rho in {0.9, 0.99, 0.999}, plot the exact single-term variance Var(F_{1,t}) against t and mark the burn-in
# B = t selected by
#   - the quantile rule:       B = min{t : P(tau > t) <= eps_L / 4}
#   - the second-moment rule:  B = min{t : E[(tau - t)_+^2] <= eps_L / 4}      (L = 1)
# where tau is the L = 1 meeting time. Time is divided by the integrated autocorrelation time of the chain,
# IACT(rho) = (1 + rho) / (1 - rho), so that the values of rho are comparable.
# An OT-coupled start (start = "w2-optimal") can be added to `inits` below.
#
# Run with working directory inst/ar1.

library(llagcouplings)
library(ggplot2)
library(scales)
source("helpers_misc.R")
source("helpers_moments.R")

# --------------------------------------------------
# Settings
# --------------------------------------------------
L <- 1
eps_L <- 0.2
rhos <- c(0.9, 0.99, 0.999)
sig0 <- sqrt(0.9)   # marginal N(0, 0.9) for the coupled starts
inits <- list(   # labels are plotmath expressions (parsed in the facet strips)
  list(label = "'(a)'~~pi[0] == delta[0]",                         mu0 = 0, sig0 = 0,    start = "indep"),
  list(label = "'(b)'~~pi[0] == N(0, 0.9)*','~~rho[0] == 0.9",     mu0 = 0, sig0 = sig0, start = "corr:0.9"))

# --------------------------------------------------
# Computation
# --------------------------------------------------
curve_and_rules <- function(init, rho) {
  t_max <- ceiling(30 / (1 - rho))
  variance <- var_singleterm_ar1_exact(L, t_max, rho, init$mu0, init$sig0, init$start)
  surv_at <- function(ts) surv_fun(ts, init$mu0, init$sig0, L, rho, init$start)
  t_geo <- auto_geo_decay_t(surv_at, rho)
  surv <- surv_at(0:max(t_max, t_geo))
  second_moment <- corrected_weighted_strided_suffix_series(surv, L, rho)   # E[ceil((tau - t)_+ / L)^2], t = 0, 1, ...
  B <- c("Quantile" = which(surv <= eps_L / 4)[1] - 1,
         "Second moment" = which(second_moment <= eps_L / 4)[1] - 1)
  list(curve = data.frame(init = init$label, rho = rho, t = 0:t_max, variance = variance),
       rules = data.frame(init = init$label, rho = rho, rule = names(B), B = B, variance = variance[B + 1]))
}
res <- unlist(lapply(inits, function(init) lapply(rhos, function(rho) curve_and_rules(init, rho))), recursive = FALSE)
curves <- do.call(rbind, lapply(res, `[[`, "curve"))
rules <- do.call(rbind, lapply(res, `[[`, "rules"))
curves$init <- factor(curves$init, levels = vapply(inits, `[[`, "", "label"))
rules$init <- factor(rules$init, levels = vapply(inits, `[[`, "", "label"))
curves$rho_f <- factor(curves$rho, levels = rhos); rules$rho_f <- factor(rules$rho, levels = rhos)
iact <- function(rho) (1 + rho) / (1 - rho)
curves$s <- curves$t / iact(curves$rho); rules$s <- rules$B / iact(rules$rho)
print(rules[, c("init", "rho", "rule", "B", "variance")], row.names = FALSE, digits = 3)

# --------------------------------------------------
# Plot
# --------------------------------------------------
fig <- ggplot(curves, aes(s, variance, colour = rho_f)) +
  geom_line(linewidth = 0.4) +
  geom_point(data = rules, aes(shape = rule), size = 2.4) +
  facet_wrap(~init, nrow = 1, labeller = label_parsed) +
  scale_colour_manual(values = c("#9E9AC8", "#6A51A3", "#3F007D"), name = expression(rho)) +
  scale_shape_manual(values = c("Quantile" = 16, "Second moment" = 17), name = "Rule for B") +
  scale_y_log10(breaks = 10^(0:7), labels = label_math(10^.x, format = log10)) +
  coord_cartesian(xlim = c(0, 12.5), ylim = c(0.9, NA)) +
  guides(shape = guide_legend(order = 1), colour = guide_legend(order = 2)) +
  labs(x = expression(t ~ "/" ~ IACT(rho)), y = expression(Var(F[list(1, t)]))) +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(), legend.key.height = unit(0.8, "lines"),
        strip.text = element_text(hjust = 0))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/ar1_selection_rules.pdf", fig, width = 16, height = 5.5, units = "cm",
       device = if (Sys.info()[["sysname"]] == "Darwin") function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
       else grDevices::cairo_pdf)
