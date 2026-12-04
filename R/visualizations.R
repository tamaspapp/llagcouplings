# ------------------------------------------------------------------------------
# Visual diagnostics for the geometric tail model (see stats_variance.R)
# ------------------------------------------------------------------------------

#' Visualize the fit P(tau > t) ~ C * rho^t for t>=big_t against Monte Carlo estimate.
#'
#' @export
visualize_surv_tau_fit <- function(taus, big_t = Inf, conf.int = 0.95) {
  import_packages(c("ggplot2", "ggsurvfit"))

  tau_max <- max(taus)

  # Get the empirical survivor with point-wise confidence intervals
  empirical_surv <- km_ci(taus, conf.int = conf.int)
  y_min <- min(empirical_surv$conf.low[empirical_surv$conf.low > 0], na.rm = TRUE)

  # Get the extrapolated geometric tail (only if MLE is non-trivial)
  fit_tail <- big_t < tau_max
  if (fit_tail) {
    ts <- seq(big_t, tau_max, by = 1)
    corrected_surv <- data.frame(time = ts, estimate = surv_tau_geomtail(taus, ts, big_t))
    y_min <- min(y_min, corrected_surv$estimate[corrected_surv$estimate > 0], na.rm = TRUE)
  }

  # Plot the empirical survivor and the fitted geometric tail, if applicable
  line_colors <- c("Empirical survivor" = "black")
  if (fit_tail) line_colors["Fitted geometric tail"] <- "tomato"

  plt <- ggplot() +
    geom_ribbon(data = empirical_surv, aes(x = time, ymin = conf.low, ymax = conf.high),
                alpha = 0.2, color = NA, stat = "stepribbon") +
    geom_step(data = empirical_surv, aes(x = time, y = estimate, color = "Empirical survivor")) +
    scale_color_manual(name = NULL, values = line_colors) +
    scale_x_continuous("Time t") +
    scale_y_log10(NULL, limits = c(y_min, 1)) +
    labs(title = expression("Visualization of fit P(" * tau * " > t) ~ " * C * rho^t)) +
    theme_bw() +
    theme(legend.position = "bottom")

  if (fit_tail)
    plt <- plt + geom_line(data = corrected_surv, aes(x = time, y = estimate, color = "Fitted geometric tail"),
                           linewidth = 0.9)

  print(plt)
}

#' Diagnostic plots for the tail model past `big_t`, fitted by [fit_geom_tail_params()].
#'
#' Left: cross moments \eqn{E[\Delta_t \Delta_{t+u}]} against t (log scale), empirical and fitted. Past `big_t`
#' (dotted) the fitted lines are straight (geometric decay of \eqn{E[\Delta_t^2]}) and parallel (separable
#' interaction). The lags u are 0 and those where the cumulative fitted interaction reaches
#' 25, 50 and 75\% of its total. Right: cross moments summed over t >= `big_t` and normalized by the lag-0 sum, against the
#' fitted interaction. Bands: 95\% pointwise.
#'
#' @param n_rates,r_min As in [fit_geom_tail_params()]; points need `r_min` replicates alive at `t + u`.
#' @param n_blocks Number of blocks of t averaged over in the left panel.
#' @export
visualize_tail_fit <- function(Deltas_list, taus, big_t, n_rates = "grid", r_min = 20, n_blocks = 80) {
  import_packages(c("ggplot2", "patchwork"))
  n <- length(taus); keep <- taus > big_t
  stats <- get_tail_stats(Deltas_list[keep], taus[keep], big_t, r_min)
  p <- fit_tail_from_stats(stats, n_rates, rep(1 / n, sum(keep)))
  fitted_ratio <- function(u) .mix(p, function(r) r^u)
  surv <- rev(cumsum(rev(tabulate(taus, max(taus)))))                               # surv[t + 1] = #{tau > t}
  alive <- function(t) ifelse(t >= 0 & t < max(taus), surv[pmin(pmax(t, 0), max(taus) - 1) + 1], 0)

  # Right: pooled ratio; se from each replicate's influence on the ratio
  S <- colSums(stats$Lag); u <- seq_len(length(S) - 1); ratio <- S[-1] / S[1]
  infl <- (stats$Lag[, -1, drop = FALSE] - stats$Lag[, 1] %o% ratio) / S[1]
  R <- data.frame(u = u, emp = ratio, se = sqrt(colSums(infl^2)), fit = fitted_ratio(u))

  # Left: lags carrying 25/50/75% of the fitted sum_u ratio_u = sum_i w_i lambda_i / (1 - lambda_i)
  cum <- cumsum(fitted_ratio(seq_len(ceiling(log(1e-4) / log(max(p$rho_1))))))
  lags <- unique(c(0, vapply(c(.25, .5, .75), function(a) which(cum >= a * .mix(p, function(r) r / (1 - r)))[1], 0L)))
  # block means of Delta_t Delta_{t+u} over all replicates (zero after meeting), with se
  tmax <- max(taus) - 1; bw <- max(1, ceiling((tmax + 1) / n_blocks)); nb <- tmax %/% bw + 1
  S1 <- S2 <- matrix(0, nb, length(lags))
  for (r in which(taus > 0)) {
    d <- Deltas_list[[r]][seq_len(min(taus[r], length(Deltas_list[[r]])))]; l <- length(d)
    for (j in seq_along(lags)) if (l > lags[j]) {
      i <- seq_len(l - lags[j]); s <- rowsum(d[i] * d[i + lags[j]], (i - 1) %/% bw)
      ix <- as.integer(rownames(s)) + 1; S1[ix, j] <- S1[ix, j] + s; S2[ix, j] <- S2[ix, j] + s^2
    }
  }
  tb <- (seq_len(nb) - 1) * bw; wid <- pmin(bw, tmax + 1 - tb)
  E <- do.call(rbind, lapply(seq_along(lags), function(j)
    data.frame(t = tb + (wid - 1) / 2, m = S1[, j] / n / wid, se = sqrt(pmax(0, S2[, j] - S1[, j]^2 / n) / (n - 1) / n) / wid,
               u = lags[j])[alive(tb + wid - 1 + lags[j]) >= r_min, ]))
  Fit <- do.call(rbind, lapply(lags, function(v) {
    t <- big_t:tmax; t <- t[alive(t + v) >= r_min]
    data.frame(t = t, m = p$C_2 * p$rho_2^(2 * t) * fitted_ratio(v), u = rep(v, length(t)))
  }))
  E$u <- factor(E$u, lags); Fit$u <- factor(Fit$u, lags); lo <- min(E$m[E$m > 0])

  lt <- scale_linetype_manual(NULL, values = c(Empirical = "solid", Fitted = "dashed"))
  left <- ggplot(E, aes(t)) +
    geom_ribbon(aes(ymin = pmax(m - 2 * se, lo), ymax = m + 2 * se, fill = u), alpha = 0.2) +
    geom_line(aes(y = ifelse(m > 0, m, NA), color = u, linetype = "Empirical")) +
    geom_line(data = Fit, aes(t, m, group = u, linetype = "Fitted")) +
    geom_vline(xintercept = big_t, linetype = 3) + scale_y_log10() + coord_cartesian(ylim = c(lo, NA)) + lt +
    scale_color_viridis_d("Lag u", end = 0.85) + scale_fill_viridis_d("Lag u", end = 0.85) +
    labs(x = "Time t", y = expression(E * "[" * Delta[t] * Delta[t + u] * "]")) + theme_bw()
  right <- ggplot(R, aes(u)) + geom_ribbon(aes(ymin = emp - 2 * se, ymax = emp + 2 * se), fill = "grey80") +
    geom_line(aes(y = emp, linetype = "Empirical")) + geom_line(aes(y = fit, linetype = "Fitted")) +
    geom_hline(yintercept = 0, color = "grey50") + scale_x_log10() + lt +
    labs(x = "Lag u", y = expression(sum(E * "[" * Delta[t] * Delta[t + u] * "]", t) / sum(E * "[" * Delta[t]^2 * "]", t))) + theme_bw()
  (left | right) + plot_layout(guides = "collect") & theme(legend.position = "bottom")
}

# ----------------------------------------------------------------
# Utilities (used only by the visualizations above)
# ----------------------------------------------------------------

import_packages <- function(packages) {
  for (package in packages) {
    if (!require(package, character.only = TRUE, quietly = TRUE)) {
      stop(paste0("Package '", package, "' is required but not installed."))
    }
  }
}

# Kaplan-Meier estimate of P(tau > t) with binomial proportion CIs
km_ci <- function(taus, conf.int = 0.95) {
  times <- sort(unique(taus))
  n     <- length(taus)

  surv <- sapply(times, function(t) mean(taus > t))
  ci   <- do.call(rbind, lapply(surv, function(p) {
    binom.test(round(p * n), n, conf.level = conf.int)$conf.int
  }))

  data.frame(time = times, estimate = surv, conf.low = ci[, 1], conf.high = ci[, 2])
}
