# Proposed fixed-point solver for the lag L (find_L_fixedpoint), started deliberately far from the fixed point at L0 = 1.
#
# Each solver run draws N meeting times at the current lag, sets the next lag to
#   L_{i+1} = min{t : mean(ceil((tau - t)_+ / L_i)^2) <= eps_L / 4},
# and repeats for I iterations. For each initialization we run the solver n_repeats times and plot, against the
# iteration, the median and 10-90% band of the iterates L_i and of the running path average
# ceil(mean(L_{b+1}, ..., L_i)), i > b (b the burn-in), together with the exact fixed point. Meeting times are drawn by
# inverting their exact distribution function (surv_fun), which has the same law as running the coupled chains.
#
# The solution paths are saved to results/ar1_fp_solver_paths.rds, so the burn-in can be changed without rerunning
# the solver; delete the file to rerun.
#
# Run with working directory inst/ar1.

library(llagcouplings)
library(ggplot2)
source("helpers_misc.R")
source("helpers_moments.R")

# --------------------------------------------------
# Settings
# --------------------------------------------------
N <- 100            # meeting times per iteration
I <- 10             # iterations
L0 <- 1
thresh <- 0.2 / 4   # eps_L / 4
n_repeats <- 1000
rho <- 0.999
inits <- list(      # pi_0 = N(mu0, sig0^2); start is the coupling of the two chains' initial states
  list(label = "'(a)'~~pi[0] == delta[3]",                      mu0 = 3, sig0 = 0,       start = "indep"),
  list(label = "'(b)'~~pi[0] == N(0, 3)*','~~rho[0] == 0",      mu0 = 0, sig0 = sqrt(3), start = "indep"),
  list(label = "'(c)'~~pi[0] == N(0, 3)*','~~rho[0] == 0.9",    mu0 = 0, sig0 = sqrt(3), start = "corr:0.9"))
burnin <- c(1, 1, 1)  # per panel
results_file <- "results/ar1_fp_solver_paths.rds"

# --------------------------------------------------
# Exact fixed point
# --------------------------------------------------
# Exact solver map L -> min{t >= 1 : E[ceil((tau - t)_+ / L)^2] <= thresh}, tau the lag-L meeting time
exact_map <- function(L, init) {
  surv_at <- function(ts) surv_fun(ts, init$mu0, init$sig0, L, rho, init$start)
  g <- corrected_weighted_strided_suffix_series(surv_at(0:max(auto_geo_decay_t(surv_at, rho), 2 * L)), L, rho)
  i <- which(g <= thresh)[1]
  if (is.na(i)) ceiling(length(g) - 1 + log(thresh / tail(g, 1)) / log(rho))  # beyond the grid: g ~ rho^t
  else max(1L, i - 1L)
}
# Iterate the exact map until it moves by at most 1 (a 2-cycle L <-> L + 1 is rounding)
exact_fixed_point <- function(init) {
  L <- L0
  repeat { L_next <- exact_map(L, init); if (abs(L_next - L) <= 1) return(L_next); L <- L_next }
}

# --------------------------------------------------
# Solver runs (cached)
# --------------------------------------------------
# Inverse-CDF sampler of N lag-L meeting times, on a lookup table that doubles as needed
tau_sampler <- function(init) function(L) {
  t_max <- ceiling(10 / (1 - rho)) + L
  repeat {
    taus <- findInterval(runif(N), c(0, 1 - surv_fun(0:t_max, init$mu0, init$sig0, L, rho, init$start))) - 1L
    if (all(taus <= t_max)) return(taus)
    t_max <- 2L * t_max
  }
}

if (!file.exists(results_file)) {
  set.seed(20261008)
  paths <- lapply(inits, function(init)   # n_repeats x (I + 1) matrix of L_0, ..., L_I per initialization
    t(replicate(n_repeats, find_L_fixedpoint(thresh, L0, n_iter = I, sample_taus = tau_sampler(init))$Ls)))
  dir.create("results", showWarnings = FALSE)
  saveRDS(paths, results_file)
}
paths <- readRDS(results_file)

# --------------------------------------------------
# Plot
# --------------------------------------------------
band <- function(M, iteration, what, panel) data.frame(iteration, what, panel,
  med = apply(M, 2, median), lo = apply(M, 2, quantile, 0.1), hi = apply(M, 2, quantile, 0.9))

labels <- vapply(inits, `[[`, "", "label")
bands <- do.call(rbind, lapply(seq_along(inits), function(j) {
  Ls <- paths[[j]]; post <- seq.int(burnin[j] + 1, I)
  avg <- sapply(post, function(i) ceiling(rowMeans(Ls[, (burnin[j] + 1):i + 1, drop = FALSE])))
  rbind(band(Ls, 0:I, "Iterate", labels[j]), band(avg, post, "Average", labels[j]))
}))
exact <- data.frame(panel = labels, L = vapply(inits, exact_fixed_point, 0))
bands$what <- factor(bands$what, levels = c("Iterate", "Average"))
bands$panel <- factor(bands$panel, levels = labels); exact$panel <- factor(exact$panel, levels = labels)

colours <- c("Iterate" = "#9E9AC8", "Average" = "#3F007D")
fig <- ggplot(bands, aes(iteration, med, colour = what, fill = what)) +
  geom_hline(data = exact, aes(yintercept = L), linetype = "dashed", linewidth = 0.4) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25, colour = NA) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 1.2) +
  facet_wrap(~panel, nrow = 1, labeller = label_parsed) +
  scale_x_continuous(breaks = seq(0, I, 2)) +
  scale_y_continuous(limits = c(0, NA), labels = scales::label_comma()) +
  scale_colour_manual(values = colours, name = NULL) +
  scale_fill_manual(values = colours, name = NULL) +
  labs(x = "Iteration", y = "Lag L") +
  theme_bw(base_size = 9) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(), legend.key.height = unit(0.8, "lines"),
        strip.text = element_text(hjust = 0))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/ar1_fp_solver.pdf", fig, width = 16, height = 5.5, units = "cm",
       device = if (Sys.info()[["sysname"]] == "Darwin") function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
       else grDevices::cairo_pdf)
