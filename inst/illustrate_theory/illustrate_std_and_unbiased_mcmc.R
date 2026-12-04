# Figure of the theory paper. Run with working directory inst/illustrate_theory.

library(llagcouplings)
library(tidyverse)
library(ggplot2)
library(ggh4x)

# ---------
# 1. Draw some data from the reflection-maximal coupled AR(1) process
# ---------

# AR(1) autocorrelation and initialization parameters
rho <- 0.95
mu_0 <- 1
sig_0 <- 3
init <- "indep"

# Parameters for standard and unbiased MCMC estimators (we share B, T)
bigB <- 30
bigT <- 71
bigL <- 20
m <- bigB + bigT - 1 # Number of iterations that we run for

set_seeds(160326)

chain <- l_lag_ar1_reflmax_gauss_init(mu_0, sig_0, bigL, m, rho, init)

tau <- chain$tau
xs <- chain$xs
ys <- c(chain$ys, chain$xs[tau+bigL+1]) ## Append so it's clear that we coalesced


# -------------------------------------------------------------------------
# 2. Define facet labels up-front
# -------------------------------------------------------------------------
label_a <- "(a) Standard MCMC"
label_b <- "(b) Unbiased MCMC"
facet_order <- c(label_a, label_b)

# -------------------------------------------------------------------------
# 3. Set up main plot data-frame
# -------------------------------------------------------------------------
std_mcmc_df <- data.frame(iter_x = 0:m, state = xs, chain = "x")
std_mcmc_df <- bind_rows(
  std_mcmc_df %>% filter(iter_x < bigB) %>% mutate(phase = "burnin"),
  std_mcmc_df %>% filter(iter_x >= bigB) %>% mutate(phase = "estimation")
) %>% 
  mutate(plot_type = label_a) # Map to label A

aux_chain_df <- data.frame(iter_x = 0:tau + bigL, state = ys, chain = "y")
aux_chain_df <- bind_rows(
  aux_chain_df %>% filter(iter_x < bigB + bigL) %>% mutate(phase = "burnin"),
  aux_chain_df %>% filter(iter_x >= bigB + bigL) %>% mutate(phase = "estimation")
)

coupled_mcmc_df <- bind_rows(
  std_mcmc_df %>% mutate(plot_type = label_b), # Map to label B
  aux_chain_df %>% mutate(plot_type = label_b)  # Map to label B
)

combined_df <- bind_rows(std_mcmc_df, coupled_mcmc_df) %>%
  mutate(plot_type = factor(plot_type, levels = facet_order)) # Enforces layout order

# -------------------------------------------------------------------------
# 4. Set up the annotation data-frames
# -------------------------------------------------------------------------
annotation_segments <- tibble(
  x =      c(0,         bigB + 0.25, 0,         bigB + 0.25, 0,          bigL + 0.25),
  xend =   c(bigB - 0.25, bigB + bigT, bigB - 0.25, bigB + bigT, bigL - 0.25, bigL + tau),
  y =      c(-2,        -2,          -2,        -2,          6,          6),
  yend =   c(-2,        -2,          -2,        -2,          6,          6),
  color =  c("black",   "black",     "black",   "black",     "red",      "red"),
  plot_type = factor(c(label_a, label_a, label_b, label_b, label_b, label_b), levels = facet_order)
)

annotation_labels <- tibble(
  x =      c(bigB / 2,  bigB + bigT / 2, bigB / 2,  bigB + bigT / 2, bigL / 2,  bigL + tau / 2),
  y =      c(-2.2,      -2.2,            -2.2,      -2.2,            6.2,       6.2),
  label =  c("italic(B)", "italic(T)-1", "italic(B)", "italic(T)-1", "italic(L)", "tau"),
  color =  c("black",   "black",     "black",   "black",     "red",      "red"),
  plot_type = factor(c(label_a, label_a, label_b, label_b, label_b, label_b), levels = facet_order)
)

# -------------------------------------------------------------------------
# 5. Generate the Visualization
# -------------------------------------------------------------------------
# Sized at the printed width (\textwidth = 6.14in), so font sizes are those on the page.
# Set FONTCONFIG_FILE to a config listing TeX Live's Latin Modern (lm, lm-math) fonts if they are not installed system-wide.
font <- "Latin Modern Roman"
txt <- 9 / .pt # annotation size matching the 9pt axis titles

fig <- ggplot() +
  # Burn-in (points)
  geom_point(data = combined_df %>% filter(phase == "burnin"),
             aes(x = iter_x, y = state, color = chain, group = interaction(chain, phase)),
             shape = 1, size = 0.9, stroke = 0.4) +
  
  # Estimation (lines)
  geom_line(data = combined_df %>% filter(phase == "estimation"),
            aes(x = iter_x, y = state, color = chain, group = interaction(chain, phase)), linewidth = 0.4) +
  
  # Facet-specific annotations
  geom_segment(data = annotation_segments,
               aes(x = x, xend = xend, y = y, yend = yend, color = color), linewidth = 0.35,
               arrow = arrow(length = unit(0.1, "cm"), ends = "both"), inherit.aes = FALSE) +
  
  geom_text(data = annotation_labels %>% filter(label != "tau"),
            aes(x = x, y = y + ifelse(y > 0, 0.25, -0.25), label = label, color = color),
            parse = TRUE, size = txt, family = font, inherit.aes = FALSE) +

  # Latin Modern Roman has no Greek, so take the math-italic tau (U+1D70F) from Latin Modern Math
  geom_text(data = annotation_labels %>% filter(label == "tau"),
            aes(x = x, y = y + 0.25, color = color), label = "\U0001D70F",
            size = txt, family = "Latin Modern Math", inherit.aes = FALSE) +

  # Set up the facets
  facet_grid2(~ plot_type, scales = "fixed", axes = "all", remove_labels = "y") +
  
  # Fiddle with the aesthetics
  scale_color_manual(values = c("x" = "black", "y" = "red", "black" = "black", "red" = "red")) + 
  scale_y_continuous(expand = expansion(mult = 0.07)) +
  labs(x = "Iteration", y = "State") +
  theme_classic(base_size = 9, base_family = font) +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 10, family = font),
        axis.text = element_text(size = 8, colour = "black"),
        plot.margin = margin(1, 2, 1, 1))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/std_and_unbiased_mcmc.pdf", fig, height = 2.6, width = 6.14, device = cairo_pdf)
