# Figure of the theory paper. Run with working directory inst/illustrate_theory.

library(llagcouplings)
library(ggplot2)

# AR(1) autocorrelation and initialization parameters
rho <- 0.95
mu_0 <- 1
sig_0 <- 3
init <- "indep"

# Sample a few replicates
contractivity_df <- data.frame("iter"=numeric(0), "dist"=numeric(0), "rep"=character(0), "obj"=character(0))

set_seeds(904)
for(r in 1:3){
  chain <- l_lag_ar1_reflmax_gauss_init(mu_0, sig_0, L=0, m=0, rho, init)
  tau <- chain$tau; xs <- chain$xs; ys <- c(chain$ys, chain$xs[chain$tau + 1])
  contractivity_df <- rbind(contractivity_df, 
                            data.frame("iter"=0:tau, "dist"=abs(xs - ys), "rep"=as.character(r), "obj"="trace"))
}

# Exact mean distance over time E[|Xt-Yt| | Xt,Yt] = rho^t * E|X0-Y0|.
# For initial distance, use that X0-Y0 ~ N(0, 2*sig0^2) and compute:
abs_moment_gaussian <- function(mu, sig)  sqrt(2/pi) * sig * exp(-0.5*mu^2/sig^2) + mu * (1 - 2 * pnorm(-mu/sig))
mean_dist0 <- abs_moment_gaussian(0, sqrt(2) * sig_0)

ts <- 0:50
mean_dist <- rho^ts * mean_dist0
contractivity_df <- rbind(contractivity_df, 
                          data.frame("iter"=ts, "dist"=mean_dist, "rep"="mean", "obj"="mean"))

# Sized at the printed width (0.7 \textwidth = 4.3in), so font sizes are those on the page.
font <- "Latin Modern Roman"

fig <- ggplot(contractivity_df, aes(x=iter, y=dist, group=rep, col=rep)) +
  geom_line(linewidth = 0.4) +
  scale_colour_manual(
    name = NULL,
    values = c("1"="grey80", "2"="grey50", "3"="grey20", "mean"="red"),
    breaks = c("2", "mean"),
    labels = c("Sample paths", "Expected distance")
  ) +
  labs(x="Time", y="Distance between chains") +
  theme_classic(base_size = 9, base_family = font) +
  theme(legend.position = "inside", legend.position.inside = c(0.8, 0.85),
        legend.text = element_text(size = 9), axis.text = element_text(size = 8, colour = "black"),
        plot.margin = margin(4, 2, 1, 1))

dir.create("figures", showWarnings = FALSE)
ggsave("figures/contractive_chains.pdf", fig, height=2.4, width=4.3, device = cairo_pdf)
