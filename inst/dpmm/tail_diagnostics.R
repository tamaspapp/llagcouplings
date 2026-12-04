# Tail-model diagnostics for the JOA2020 run (all_same init, LCP(1)) of analysis.R.
# Run from this directory.
rm(list=ls())
library(llagcouplings)
library(ggplot2)
library(patchwork)

select_lcp1 <- select_coordinate(1)
big_t <- 50 # as in analysis.R
big_t_surv <- 200

th <- theme_bw(base_size = 8)
log_y <- scale_y_log10(labels = scales::label_log())

survivor_panel <- function(taus, big_t_surv) {
  n <- length(taus); ts <- 0:(max(taus) - 1); sv <- vapply(ts, function(t) mean(taus > t), 0); se <- sqrt(sv * (1 - sv) / n)
  Sv <- data.frame(t = ts, emp = sv, lo = pmax(sv - 2 * se, min(sv) / 2), hi = sv + 2 * se)
  Sf <- data.frame(t = ts[ts >= big_t_surv], fit = surv_tau_geomtail(taus, ts[ts >= big_t_surv], big_t_surv))
  ggplot(Sv, aes(t)) +
    geom_ribbon(aes(ymin = lo, ymax = hi, linetype = "Empirical"), fill = "grey80", colour = NA) +
    geom_line(aes(y = emp, linetype = "Empirical")) + geom_line(data = Sf, aes(t, fit, linetype = "Fitted")) +
    geom_vline(aes(xintercept = big_t_surv, linetype = "Threshold"), key_glyph = "path") + log_y +
    scale_linetype_manual(NULL, values = c(Empirical = "solid", Fitted = "dashed", Threshold = "dotted")) +
    guides(linetype = guide_legend(nrow = 1, override.aes = list(fill = c("grey80", NA, NA), linewidth = 0.6))) +
    labs(x = "Time t", y = expression(P(tau > t))) + th +
    theme(legend.key.width = unit(1.2, "lines"), legend.key.height = unit(0.5, "lines"))
}

diagnostics <- function(res, big_t, big_t_surv) {
  taus <- get_taus(res)
  moments <- visualize_tail_fit(get_Deltas_list(res, select_lcp1), taus, big_t)
  cross <- moments[[1]] + log_y +
    guides(linetype = "none", fill = "none", colour = guide_legend(override.aes = list(linewidth = 0.8, linetype = "solid"))) + th +
    theme(legend.position = "inside", legend.position.inside = c(0.97, 0.97), legend.justification.inside = c(1, 1),
          legend.background = element_rect(fill = "white", colour = "black", linewidth = 0.3), legend.key = element_blank(),
          legend.key.width = unit(1.2, "lines"), legend.key.height = unit(0.7, "lines"), legend.margin = margin(2, 3, 2, 3),
          legend.title = element_text(size = rel(0.8)), legend.text = element_text(size = rel(0.8)))
  normalized <- moments[[2]] + guides(linetype = "none") + th
  (survivor_panel(taus, big_t_surv) | (cross + plot_layout(guides = "keep")) | normalized) + plot_layout(guides = "collect") +
    plot_annotation(theme = theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt")))
}

env <- new.env(); load("results/inference_all_same_JOA2020.RData", envir = env)
ggsave("figures/dpmm_tail_diagnostics.pdf", diagnostics(env$inference_res, big_t, big_t_surv), width = 16, height = 6, units = "cm",
       device = if (Sys.info()[["sysname"]] == "Darwin") function(filename, ...) grDevices::quartz(type = "pdf", file = filename, ...)
       else grDevices::cairo_pdf)
