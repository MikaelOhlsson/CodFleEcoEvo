# Figure 1 of the main text: body size distributions of cod and flounder (left
# column), and the rate of change of cod mean body size (right column), before
# fishing (A, B), under intense fishing (C, D), and after fishing has ended
# (E, F). The curves use the simplified model of markdown/cod-flounder-basic.qmd,
# with flounder density held constant and flounder body size not evolving.
#
# In the left column, cod sits at one of the computed equilibria (c in A and C,
# a in E). Arrows show the selection pressures acting on cod mean body size:
# from the environment (intrinsic growth plus hypoxia; yellow), from
# competition with flounder (green), and from fishing (red). Each arrow points
# in the direction it pushes cod mean body size, its tip is at the cod mean,
# and its length is proportional to the strength of the selection pressure, so
# without fishing the arrows balance exactly at equilibrium. The widths of the
# body size distributions are illustrative.
#
# The fish silhouettes are public domain images from PhyloPic; see
# figures/icons/README.md.
#
# Run from the repository root; the figure is saved to figures/.

library(tidyverse) # Efficient data manipulation and plotting
library(patchwork) # Joining plots in a grid
library(nleqslv)   # Nonlinear equation solver (for computing equilibria)


# Model --------------------------------------------------------------------

# Selection terms acting on cod body size (the terms within the square brackets
# of the cod body size equation), as a function of the mean body size m itself
# plus model parameters
selection <- function(m, mF = 0, rho = 5, s = 0.5, sF = 0.5, theta = 5,
                      zstar = 1, eta = 0, phi = 1, tau = 0.5, kappa = 2,
                      zeta = 1, nu = 1.5, Fpop = 12, w = 0.33,
                      alpha0 = 1/sqrt(2), alphaI = 0.5) {
  list(
    growth = (2*rho*s^2 / theta^2) * (zstar - m),
    fishing = -eta*s^2 / sqrt(pi*(2*s^2 + tau^2)) *
      exp(-(m - phi)^2 / (2*s^2 + tau^2)),
    hypoxia = -kappa*s^2 / sqrt(pi*(2*s^2 + nu^2)) *
      exp(-(m - zeta)^2 / (2*s^2 + nu^2)),
    competition = -s^2*Fpop*alpha0*alphaI*(mF - m) /
      sqrt(2*pi * (s^2 + sF^2 + w^2)^3) *
      exp(-(m - mF)^2 / (2 * (s^2 + sF^2 + w^2)))
  )
}

# Rate of change of cod body size: the heritability h2 times the sum of the
# selection terms. All other parameters (...) are passed on to selection()
dmdt <- function(m, h2 = 0.5, ...) h2 * reduce(selection(m, ...), `+`)


# Equilibria ---------------------------------------------------------------

# Without fishing (eta = 0)
equilib_nofish <-
  tibble(
    # Start searching for equilibria from these points:
    x_approx = c(-1, 0, 1),
    y = c(0, 0, 0),
    sh = as_factor(c("small cod", "flounder", "large cod")),
    lab = c("a", "b", "c")
  ) |>
  # Solve for exact equilibrium points:
  mutate(x = map_dbl(x_approx, \(x0) nleqslv(x0, dmdt)$x))

# With intense fishing (eta = 3)
equilib_fish <-
  tibble(
    # Start searching for equilibria from these points:
    x_approx = c(-1, 0),
    y = c(0, 0),
    sh = as_factor(1:2),
    lab = c("a", "b")
  ) |>
  # Solve for exact equilibrium points:
  mutate(x = case_when(
    # For label "a", we properly solve:
    lab == "a" ~ nleqslv(x_approx, \(m) dmdt(m, eta = 3))$x,
    # For label "b" there is no equilibrium point, so replace with
    # value from the no-fishing scenario:
    lab == "b" ~ equilib_nofish |> filter(lab == "b") |> pull(x)
  ))

# Cod mean body sizes at the large (c) and small (a) stable equilibria:
mu_large <- equilib_nofish |> filter(lab == "c") |> pull(x)
mu_small <- equilib_nofish |> filter(lab == "a") |> pull(x)


# Drawing elements ---------------------------------------------------------

col_cod <- "cornflowerblue"    # Cod distributions, curves, and points
col_flounder <- "darkseagreen" # Flounder distributions and points
col_cod_icon <- "#2E75B6"      # Cod silhouette
col_flounder_icon <- "#548235" # Flounder silhouette
col_arrow <- c(environment = "#FFD966", competition = "#93C47D",
               fishing = "#C00000")
col_net <- "#A00000"

# Read a silhouette (black on a transparent background) from a PNG file,
# recolour it, and optionally mirror it horizontally
read_icon <- function(file, colour, flip = FALSE) {
  img <- png::readPNG(file)
  rgb <- col2rgb(colour)[, 1] / 255
  for (k in 1:3) img[, , k] <- rgb[k]
  if (flip) img <- img[, ncol(img):1, ]
  img
}

icon_cod <- read_icon("figures/icons/cod.png", col_cod_icon)
icon_flounder <- read_icon("figures/icons/flounder.png", col_flounder_icon,
                           flip = TRUE) # Flip to face the same way as cod

# Place an image centred at (x, y), with a given width in data units; its
# height follows from the aspect ratio of the image
place_icon <- function(img, x, y, width) {
  annotation_custom(grid::rasterGrob(img, width = unit(1, "npc")),
                    xmin = x - width / 2, xmax = x + width / 2,
                    ymin = y, ymax = y)
}

# Outline of a horizontal block arrow from x0 to x1, at height y
block_arrow <- function(x0, x1, y, shaft = 0.035, head = 0.075,
                        head_len = 0.2) {
  d <- sign(x1 - x0) # Direction of the arrow
  xb <- x1 - d * min(head_len, abs(x1 - x0)) # Base of the arrowhead
  tibble(x = c(x0, xb, xb, x1, xb, xb, x0),
         y = y + c(-shaft, -shaft, -head, 0, head, shaft, shaft))
}

# Arrows for the selection pressures acting on cod at mean body size m, under
# fishing effort eta. The tip of each arrow is at m; its length is k times the
# selection pressure. Arrows are drawn at the heights given by y
selection_arrows <- function(m, eta = 0, k = 3,
                             y = c(environment = 0.6, competition = 0.6,
                                   fishing = 0.8)) {
  sel <- selection(m, eta = eta)
  forces <- c(environment = sel$growth + sel$hypoxia,
              competition = sel$competition,
              fishing = sel$fishing)
  forces <- forces[abs(forces) > 1e-6] # Drop absent pressures (no fishing)
  imap(forces, \(f, nm) geom_polygon(data = block_arrow(m - k * f, m, y[[nm]]),
                                     aes(x, y), fill = col_arrow[[nm]],
                                     colour = "grey20", linewidth = 0.3))
}

# Line drawing of a fishing net: hoop, bag with mesh, and handle. It is drawn
# in local coordinates (hoop of radius 1 centred at the origin), then rotated
# by angle (degrees) and scaled to data units: size is the hoop radius in x
# units, and aspect the number of y units corresponding to one x unit
fishing_net <- function(x0, y0, size, aspect, angle = -15) {
  t <- seq(0, 2 * pi, l = 73)
  tip <- c(-0.3, -1.7) # Bottom of the bag
  tilt <- 0.35         # Hoop seen in perspective: an ellipse
  radius <- function(s) cos(s * pi / 2)^0.6 # Bag profile; rounded at bottom
  bag <- function(s, t) tibble(u = s * tip[1] + radius(s) * cos(t),
                               v = s * tip[2] + radius(s) * tilt * sin(t))
  rings <- map(seq(0, 0.85, by = 0.17), \(s) bag(s, t))
  meridians <- map(seq(0, 2 * pi, l = 13)[-1],
                   \(tj) bag(seq(0, 1, l = 30), tj))
  handle <- list(tibble(u = c(1, 3.6), v = c(0, 1.6)))
  a <- angle * pi / 180
  c(rings, meridians, handle) |>
    imap(\(d, i) mutate(d, group = i)) |>
    bind_rows() |>
    mutate(part = if_else(group == max(group), "handle",
                          if_else(group == 1, "hoop", "mesh")),
           x = x0 + size * (u * cos(a) - v * sin(a)),
           y = y0 + size * aspect * (u * sin(a) + v * cos(a)))
}


# Left column: body size distributions -------------------------------------

# Panel with flounder at mu_F = 0 and cod at mean body size cod_mean, under
# fishing effort eta; sd is the (illustrative) width of the distributions
size_panel <- function(cod_mean, cod_label, cod_shape, eta = 0,
                       sd = 0.55^2) {
  densities <-
    tibble(body_size = seq(-2.4, 2.4, l = 401)) |>
    mutate(flounder = exp(-body_size^2 / (2 * sd^2)),
           cod = exp(-(body_size - cod_mean)^2 / (2 * sd^2))) |>
    pivot_longer(cols = c(flounder, cod),
                 names_to = "species",
                 values_to = "density") |>
    mutate(density = ifelse(density < 1e-4, NA, density))
  labels <- tibble(body_size = c(0, cod_mean),
                   density = c(1, 1),
                   species = c("flounder", "cod"),
                   lab = c("b", cod_label))
  ggplot(densities, aes(x = body_size)) +
    geom_ribbon(aes(ymin = 0, ymax = density, fill = species), alpha = 0.2,
                na.rm = TRUE) +
    geom_line(aes(y = density, colour = species), na.rm = TRUE) +
    geom_vline(xintercept = 1, linetype = "dashed") +
    place_icon(icon_flounder, x = 0, y = 0.3, width = 0.75) +
    place_icon(icon_cod, x = cod_mean, y = 0.3, width = 1.1) +
    selection_arrows(cod_mean, eta = eta) +
    geom_point(data = labels, aes(y = density, shape = species,
                                  fill = species),
               size = 3, colour = "black") +
    geom_text(data = labels, aes(y = density, label = lab),
              nudge_x = 0.2, nudge_y = 0.08, colour = "black") +
    scale_colour_manual(values = c(cod = col_cod, flounder = col_flounder)) +
    scale_fill_manual(values = c(cod = col_cod, flounder = col_flounder)) +
    scale_shape_manual(values = c(cod = cod_shape, flounder = 21)) +
    # Same x range in all panels; arrows may extend beyond it (and are then
    # clipped at the panel border):
    scale_x_continuous(limits = c(-2.4, 2.4), oob = scales::oob_keep) +
    scale_y_continuous(limits = c(0, 1.25)) +
    labs(x = expression(paste("mean body size ", mu)), y = "density") +
    guides(colour = "none", fill = "none", shape = "none") +
    theme_bw() +
    theme(panel.grid = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank())
}

body_sizes_before <- size_panel(mu_large, "c", 22)           # Panel A
body_sizes_fishing <- size_panel(mu_large, "c", 22, eta = 3) # Panel C
body_sizes_after <- size_panel(mu_small, "a", 23)            # Panel E


# Right column: rate of change of cod body size ----------------------------

# Without fishing (panels B and F)
bodysize_eqb_nofish <-
  tibble(m = seq(-2.0, 2.0, l = 2001)) |>
  mutate(value = dmdt(m, eta = 0)) |>
  ggplot(aes(x = m, y = value)) +
  geom_line(colour = col_cod) +
  scale_x_continuous(expand = expansion(0, 0)) +
  geom_hline(yintercept = 0, alpha = 0.4, linetype = "solid") +
  geom_vline(xintercept = 1, alpha = 1, linetype = "dashed") +
  geom_point(data = equilib_nofish, aes(x, y, shape = sh, fill = sh),
             size = 3) +
  scale_shape_manual(values = c(23, 21, 22)) +
  scale_fill_manual(values = c(col_cod, col_flounder, col_cod)) +
  geom_text(data = equilib_nofish, aes(x, y, label = lab),
            nudge_x = 0.25, nudge_y = 0.08, color = "black") +
  labs(x = expression(paste("mean body size ", mu)),
       y = expression(paste("d", mu/d, "t")),
       shape = NULL,
       fill = NULL) +
  scale_y_continuous(limits = c(-0.2, 0.2)) +
  theme_bw() +
  theme(legend.position = "bottom",
        panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())

# With intense fishing (panel D); a fishing net is drawn where the large-body
# size equilibrium used to be
net <- fishing_net(x0 = mu_large, y0 = 0.1, size = 0.3, aspect = 0.13)

bodysize_eqb_fish <-
  tibble(m = seq(-2.0, 2.0, l = 2001)) |>
  mutate(value = dmdt(m, eta = 3)) |>
  ggplot(aes(x = m, y = value)) +
  geom_line(colour = col_cod) +
  geom_hline(yintercept = 0, alpha = 0.4, linetype = "solid") +
  geom_vline(xintercept = 1, alpha = 1, linetype = "dashed") +
  geom_path(data = filter(net, part == "mesh"), aes(x, y, group = group),
            colour = col_net, linewidth = 0.25) +
  geom_path(data = filter(net, part != "mesh"), aes(x, y, group = group),
            colour = col_net, linewidth = 1, lineend = "round") +
  geom_point(data = equilib_fish, aes(x, y, shape = sh),
             size = 3, fill = c(col_cod, col_flounder)) +
  geom_text(data = equilib_fish, aes(x, y, label = lab),
            nudge_x = 0.25, nudge_y = 0.08, color = "black") +
  scale_shape_manual(values = c(23, 21), guide = "none") +
  # Keep the net's handle when it extends beyond the panel (it is clipped):
  scale_x_continuous(limits = c(-2, 2), expand = expansion(0, 0),
                     oob = scales::oob_keep) +
  scale_y_continuous(limits = c(-0.2, 0.2), oob = scales::oob_keep) +
  labs(x = expression(paste("mean body size ", mu)),
       y = expression(paste("d", mu/d, "t"))) +
  theme_bw() +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank())


# Assembling and saving the figure ------------------------------------------

fig1 <-
  body_sizes_before + bodysize_eqb_nofish +
  body_sizes_fishing + bodysize_eqb_fish +
  body_sizes_after + bodysize_eqb_nofish +
  plot_layout(widths = c(1, 0.8),
              heights = c(1, 1, 1),
              tag_level = "new",
              guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom") &
  theme(plot.tag.position = c(0.01, 0.98),
        plot.tag = element_text(hjust = 0, vjust = 1))

# cairo_pdf renders the semi-transparent silhouettes correctly:
ggsave("figures/fig1.pdf", fig1, width = 6.5, height = 7.8,
       device = cairo_pdf)
