# Functional forms of the model terms.
# The figure is saved as figures/fig-functional-forms.pdf.
#
# The dynamics are built from three simple functions of mean body size: a
# downward parabola (intrinsic growth), a sigmoid function (fishing and hypoxic
# mortality), and a Gaussian (competition). The top row shows the terms of the
# per capita growth rate of the full model; the bottom row shows the
# corresponding selection terms. Each selection term equals sigma_i^2 times the
# derivative of the term in the panel directly above. In each column, the
# width parameter of the function is varied (colours); all other parameters
# are held fixed. Dashed vertical lines mark location parameters (z*, phi,
# zeta), and dotted horizontal lines mark height parameters (rho, eta, kappa).

library(tidyverse) # Efficient data manipulation and plotting
library(patchwork) # Joining plots in a grid
library(here)      # Paths relative to the project root

source(here("code", "model.R")) # Q()


# Curves -------------------------------------------------------------------

# Parameters held fixed in the figure:
v <- 0.5^2 # Trait variance sigma^2 (for both species)
rho <- 5   # Maximum intrinsic growth rate
zstar <- 1 # Optimal body size
eta <- 1   # Fishing effort (or kappa: maximum hypoxic mortality)
phi <- 1   # Midpoint of fishing (or zeta: of hypoxic) mortality

mu_range <- seq(-4, 6, l = 401)  # Range of mean body sizes
dmu_range <- seq(-5, 5, l = 401) # Range of body size differences

# Intrinsic growth, varying theta
d_growth <- crossing(mu = mu_range, par = c(3, 5, 8)) |>
  mutate(term = rho * (par^2 - (zstar - mu)^2 - v) / par^2,
         sel  = 2 * rho * v * (zstar - mu) / par^2)

# Fishing or hypoxic mortality, varying tau (or nu)
d_mort <- crossing(mu = mu_range, par = c(0.5, 2, 4)) |>
  mutate(s    = sqrt(2 * v + par^2),
         term = eta * Q((mu - phi) / s),
         sel  = eta * v * exp(-(mu - phi)^2 / s^2) / sqrt(pi * s^2))

# Resource competition per unit alpha_0 N_j (with alpha_I = 1), varying omega;
# the competitor's trait variance is set equal to that of the focal species
d_comp <- crossing(mu = dmu_range, par = c(0.5, 1, 2)) |>
  mutate(s2   = 2 * v + par^2,
         term = exp(-mu^2 / (2 * s2)) / sqrt(2 * pi * s2),
         sel  = mu * v / s2 * term)


# Plotting helpers ---------------------------------------------------------

cols <- c("steelblue", "goldenrod", "forestgreen") # Colours for the widths
font_size <- 12

# Plot one term (y) of the data d as a function of mu, coloured by width
plot_fn <- function(d, y, xlab, ylab, collab, legend = TRUE) {
  ggplot(d, aes(x = mu, y = {{y}}, colour = as_factor(par))) +
    geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_line(linewidth = 0.7) +
    scale_colour_manual(values = cols) +
    labs(x = xlab, y = ylab, colour = collab) +
    theme_bw(base_size = font_size) +
    theme(panel.grid = element_blank(),
          legend.position = if (legend) "top" else "none",
          legend.margin = margin(0, 0, -4, 0),
          legend.key.width = unit(1.2, "lines"))
}

# Dashed vertical line and label marking a location parameter
mark_location <- function(x, label, y, hjust = -0.15) {
  list(geom_vline(xintercept = x, linetype = "dashed", colour = "grey50"),
       annotate("text", x = x, y = y, label = label, parse = TRUE,
                hjust = hjust, colour = "grey30", size = font_size / .pt))
}

# Dotted horizontal line and label marking a height parameter
mark_height <- function(y, label, x, vjust = 1.4, parse = TRUE) {
  list(geom_hline(yintercept = y, linetype = "dotted", colour = "grey50"),
       annotate("text", x = x, y = y, label = label, parse = parse,
                hjust = 0, vjust = vjust, colour = "grey30",
                size = font_size / .pt))
}


# Panels -------------------------------------------------------------------

mu_lab <- expression("Mean body size," ~ mu[i])
dmu_lab <- expression("Body size difference," ~ mu[i] - mu[j])
mort_par <- expression("Width," ~ tau ~ "(or" ~ nu * ")")

p_growth <- d_growth |>
  plot_fn(term, mu_lab, "Intrinsic growth", expression("Width," ~ theta)) +
  mark_location(zstar, "italic(z) * \"*\"", y = -7.5) +
  mark_height(rho, "ϱ", x = min(mu_range), parse = FALSE)

p_mort <- d_mort |>
  plot_fn(term, mu_lab, "Fishing (or hypoxic) mortality", mort_par) +
  mark_location(phi, "phi ~ \"(or\" ~ zeta * \")\"", y = 0.08) +
  mark_height(eta, "eta ~ \"(or\" ~ kappa * \")\"", x = min(mu_range))

p_comp <- d_comp |>
  plot_fn(term, dmu_lab, expression("Resource competition," ~
                                      alpha[ij] / alpha[0]),
          expression("Width," ~ omega))

p_growth_sel <- d_growth |>
  plot_fn(sel, mu_lab, "Selection from growth", NULL, legend = FALSE) +
  mark_location(zstar, "italic(z) * \"*\"", y = -1.2)

p_mort_sel <- d_mort |>
  plot_fn(sel, mu_lab, "Selection from fishing (or hypoxia)", NULL,
          legend = FALSE) +
  mark_location(phi, "phi ~ \"(or\" ~ zeta * \")\"", y = 0.14, hjust = -0.6)

p_comp_sel <- d_comp |>
  plot_fn(sel, dmu_lab, "Selection from competition", NULL, legend = FALSE)


# Assembling and saving the figure -----------------------------------------

fig <-
  (p_growth + p_mort + p_comp) /
  (p_growth_sel + p_mort_sel + p_comp_sel) +
  plot_annotation(tag_levels = "A")

# cairo_pdf renders the Unicode rho correctly:
ggsave(here("figures", "fig-functional-forms.pdf"), fig,
       width = 9.5, height = 6, device = cairo_pdf)
