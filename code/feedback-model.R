# Figures S1 and S2 of the Supporting Information: trait overlap in a
# two-dimensional trait space, and bifurcation diagrams of the full model, with
# and without cod-to-flounder feedbacks.
# The figures are saved as figures/fig-SI-overlap.pdf and
# figures/fig-SI-bifurcation.pdf.
# Note: computing the bifurcation diagrams takes several minutes.

library(tidyverse) # Efficient data manipulation and plotting
library(deSolve)   # Integrating systems of differential equations
library(here)      # Paths relative to the project root

source(here("code", "model.R")) # eqs(), generate_params()


# Integrating the full model -----------------------------------------------

# Put integration results in a tidy table
organize_results <- function(sol, pars) {
  as_tibble(as.data.frame(sol)) |>
    # Rename density columns to n_1, n_2; trait mean columns to m_1, m_2:
    rename(n_1 = `1`, n_2 = `2`, m_1 = `3`, m_2 = `4`) |>
    pivot_longer(cols = !time,
                 names_to = "variable",
                 values_to = "value") |>
    separate(col = variable,
             into = c("type", "species"),
             sep = "_",
             convert = TRUE) |>
    # Separate columns for n (densities) and m (trait means):
    pivot_wider(names_from = type, values_from = value) |>
    # Recode species 1 to "cod", and species 2 to "flounder":
    mutate(species = case_when(species == 1 ~ "cod",
                               species == 2 ~ "flounder"))
}

# Integrate equations, where initial conditions are given in a table
# formatted just like the final output (makes repeated integration easier)
integrate_scenario <- function(pars, init_cond, tseq, model = eqs) {
  # Extract initial densities and traits from initial condition table:
  ic <- c(init_cond$n, init_cond$m)
  # Integrate equations and put results in tidy format:
  ode(y = ic, times = tseq, func = model, parms = pars, method = "bdf") |>
    organize_results(pars)
}

# Generate data for a sequence of fishing efforts, always using
# the final state of the previous run as initial conditions for the next
bifurcation_sim <- function(init_cond, fishing_efforts, pars,
                            tseq = seq(0, 1000, by = 1)) {
  state <- init_cond |> mutate(fishing_effort = fishing_efforts[1])
  last_state <- state
  for (eta in fishing_efforts) {
    pars_current <- pars
    pars_current$eta <- eta
    last_state <- integrate_scenario(pars_current, last_state, tseq) |>
      mutate(fishing_effort = eta) |>
      filter(time == max(time)) |>
      select(fishing_effort, species, n, m)
    state <- bind_rows(state, last_state)
  }
  state |> slice(-c(1, 2))
}


# Figure S1: trait overlap -------------------------------------------------

# The parameter alpha_I measures competition from trait overlap in other,
# unmodeled traits that are not body size and are therefore not evolving.
# This figure illustrates it for one such latent trait.

# Create data frame with points on the perimeter of an ellipse
# Input:
# - m: Two-component vector, with the means in the x- and y-direction
# - P: Covariance matrix (2x2)
# - p: What fraction of the distribution to show (0 < p < 1)
# - res: Resolution - how many points should the ellipse consist of
# Output:
# - A tibble with two columns (x and y) and res rows; each row
#   contains the coordinates of one point of the ellipse
ellipse_frame <- function(m = rep(0, 2), P = diag(2), p = 0.95, res = 101) {
  s <- -2*log(1 - p)
  eP <- eigen(P*s)
  sqrtP <- eP$vectors %*% diag(sqrt(eP$values)) %*% t(eP$vectors)
  tibble(phi = seq(0, 2*pi, l = res)) |>
    mutate(perim = map(phi, \(a) drop(sqrtP %*% c(cos(a), sin(a))))) |>
    mutate(x = map_dbl(perim, \(p) p[1]) + m[1],
           y = map_dbl(perim, \(p) p[2]) + m[2], .keep = "none")
}

fig_overlap <-
  tibble(cod_mean = list(c(2, -1), c(0, -1), c(-2, -1)),
         flounder_mean = list(c(0, 1), c(0, 1), c(0, 1))) |>
  mutate(cod_body = map_dbl(cod_mean, \(x) x[1])) |>
  mutate(Cod = map(cod_mean, ellipse_frame)) |>
  mutate(Flounder = map(flounder_mean, ellipse_frame)) |>
  select(!ends_with("_mean")) |>
  pivot_longer(Cod | Flounder,
               names_to = "Species",
               values_to = "value") |>
  unnest(value) |>
  mutate(cod_body = case_when(
    cod_body == max(cod_body) ~ "Cod larger than flounder",
    cod_body == min(cod_body) ~ "Flounder larger than cod",
    .default = "Equal body size"
  )) |>
  ggplot(aes(x = x, y = y, color = Species, fill = Species)) +
  geom_polygon(alpha = 0.2) +
  labs(x = "Body size", y = "Other trait") +
  scale_color_manual(
    name = NULL,
    values = c("cornflowerblue", "darkseagreen")
  ) +
  scale_fill_manual(
    name = NULL,
    values = c("cornflowerblue", "darkseagreen")
  ) +
  facet_grid(. ~ cod_body) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_blank())

ggsave(here("figures", "fig-SI-overlap.pdf"), fig_overlap,
       width = 7, height = 2, device = cairo_pdf)


# Figure S2: bifurcation diagrams ------------------------------------------

# Compute the bifurcation diagrams, both for the basic no-feedback model and
# the full model:
bifurcation_data <-
  crossing(
    # Initialize very first simulation with these initial conditions:
    init_cond = list(tibble(species = c("cod", "flounder"),
                            n = c(10, 10),
                            m = c(1, 0))),
    # Gradually increase, then decrease back the fishing effort:
    fishing_efforts = list(c(seq(0, 3, by = 0.01),
                             seq(3, 0, by = -0.01)[-1])),
    # Solve model both with- and without cod-to-flounder feedbacks:
    feedback = c("no feedback", "with feedback")
  ) |>
  # Generate model parameters for both model versions:
  mutate(pars = map(feedback, \(x) generate_params(feedback = x))) |>
  # Repeatedly integrate models while fishing effort is varied:
  mutate(sol = pmap(list(init_cond, fishing_efforts, pars), bifurcation_sim))

fig_bifurcation <-
  bifurcation_data |>
  unnest(sol) |>
  filter(species == "cod") |>
  mutate(species = case_when(
    feedback == "no feedback"   ~ "Cod, without feedback on flounder",
    feedback == "with feedback" ~ "Cod, with feedback on flounder"
  )) |>
  # Attach flounder dummy trait data (flounder mean trait is always zero):
  (\(x) bind_rows(x, tibble(
    fishing_effort = unique(x$fishing_effort),
    species = "Flounder", n = NA, m = 0, feedback = NA))
  )() |>
  mutate(species = as_factor(species)) |>
  # One panel for the mean body size and one for the biomass of cod:
  pivot_longer(c(m, n), names_to = "variable", values_to = "value") |>
  filter(!is.na(value)) |>
  mutate(variable = case_when(
    variable == "m" ~ "Mean~trait~value*','~mu",
    variable == "n" ~ "Cod~biomass*','~N[C]"
  )) |>
  mutate(variable = fct_relevel(variable, "Mean~trait~value*','~mu")) |>
  ggplot(aes(x = fishing_effort, y = value,
             colour = species, linetype = species)) +
  geom_path() +
  scale_colour_manual(
    name = NULL,
    values = c("goldenrod", "steelblue", "gray60")
  ) +
  scale_linetype_manual(
    name = NULL,
    values = c("solid", "solid", "dashed")
  ) +
  facet_wrap(~ variable, ncol = 1, scales = "free_y",
             strip.position = "left", labeller = label_parsed) +
  guides(colour = guide_legend(ncol = 2, byrow = TRUE),
         linetype = guide_legend(ncol = 2, byrow = TRUE)) +
  labs(x = expression(paste("Fishing effort, ", eta)), y = NULL) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        strip.placement = "outside", # Facet labels act as y-axis titles
        strip.background = element_blank(),
        strip.text = element_text(size = rel(1)),
        legend.position = "bottom",
        legend.box.spacing = unit(0, "pt"))

ggsave(here("figures", "fig-SI-bifurcation.pdf"), fig_bifurcation,
       width = 5, height = 6.39, device = cairo_pdf)
