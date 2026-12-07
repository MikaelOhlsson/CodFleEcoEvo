# The cod-flounder eco-evolutionary model: shared definitions.
# Sourced by the figure scripts.


# Sigmoid function: 0 at -inf, 1 at +inf, with inflection point = 1/2 at 0.
# This is the cumulative normal written via the error function,
# Q(z) = (erf(z) + 1) / 2, as in the manuscript.
Q <- function(z) pnorm(sqrt(2) * z)


# Simplified model ---------------------------------------------------------

# Flounder density is held constant (N_F = Fpop) and flounder body size does
# not evolve (mean mF), so the dynamics reduce to a single equation for cod
# mean body size m.

# List of parameters; the default values are those used in Fig. 1
basic_params <- function(
    mF     = 0,          # Flounder mean (scaled) body size
    h2     = 1/2,        # Heritability of cod body size
    rho    = 5,          # Intrinsic growth scaling parameter
    s      = 1/2,        # Cod body size standard deviation
    sF     = 1/2,        # Flounder body size standard deviation
    theta  = 5,          # Trait range where population growth is possible
    zstar  = 1,          # Body size where cod population growth is ideal
    eta    = 0,          # Fishing intensity
    phi    = 1,          # Fishing inflection point
    tau    = 1/2,        # Fishing transition width
    kappa  = 2,          # Hypoxic effect intensity
    zeta   = 1,          # Hypoxic effect inflection point
    nu     = 3/2,        # Hypoxic effect transition width
    Fpop   = 12,         # Flounder population density
    w      = 1/3,        # Competition width of body size
    alpha0 = 1/sqrt(2),  # Baseline competition from body size
    alphaI = 1/2         # Competition from traits other than body size
) {
  list(mF = mF, h2 = h2, rho = rho, s = s, sF = sF, theta = theta,
       zstar = zstar, eta = eta, phi = phi, tau = tau, kappa = kappa,
       zeta = zeta, nu = nu, Fpop = Fpop, w = w, alpha0 = alpha0,
       alphaI = alphaI)
}

# The separate sources of selection on cod mean body size m (without the
# heritability factor). Parameters are passed in ...; those not given take
# their default values from basic_params().
selection <- function(m, ...) {
  with(basic_params(...), list(
    growth = (2*rho*s^2 / theta^2) * (zstar - m),
    fishing = -eta*s^2 / sqrt(pi*(2*s^2 + tau^2)) *
      exp(-(m - phi)^2 / (2*s^2 + tau^2)),
    hypoxia = -kappa*s^2 / sqrt(pi*(2*s^2 + nu^2)) *
      exp(-(m - zeta)^2 / (2*s^2 + nu^2)),
    competition = -s^2*Fpop*alpha0*alphaI*(mF - m) /
      sqrt(2*pi * (s^2 + sF^2 + w^2)^3) *
      exp(-(m - mF)^2 / (2 * (s^2 + sF^2 + w^2)))
  ))
}

# Rate of change of cod mean body size, dmu/dt
dmdt <- function(m, ...) {
  basic_params(...)$h2 * Reduce(`+`, selection(m, ...))
}


# Full model, with cod-to-flounder feedbacks -------------------------------

# Both species have dynamic densities n and trait means m; trait standard
# deviations (sigma) and heritabilities (h2) are two-component vectors (cod
# first, flounder second). Default parameter values (used in Fig. S2):
generate_params <- function(h2 = c(1/2, 0), rho = 5, sigma = c(1/2, 1/2),
                            theta = 5, zstar = 1, eta = 0, phi = 1.1,
                            tau = 2, kappa = 1, zeta = 1, nu = 1.5,
                            Fpop = 10, w = 1, alpha0 = 1, alphaI = 1/2,
                            feedback = "with feedback") {
  list(
    h2       = h2, # Heritabilities; set 2nd entry to 0 for no flounder evo
    rho      = rho,
    sigma    = sigma, # Vector of trait standard deviations for cod & flounder
    theta    = theta,
    zstar    = zstar,
    eta      = eta,
    phi      = phi,
    tau      = tau,
    kappa    = kappa,
    zeta     = zeta,
    nu       = nu,
    Fpop     = Fpop, # Flounder population density in no-feedback model
    w        = w,
    alpha0   = alpha0,
    alphaI   = alphaI,
    feedback = feedback # Set to "no feedback" for no cod-to-flounder effects
  )
}

# Compute effective intrinsic growth rates from the mean traits (m)
# and the list of parameter values (pars)
effective_intr_growth <- function(m, pars) {
  v <- pars$sigma^2 # Trait variances
  # Components of effective intrinsic growth:
  growth <- pars$rho*(pars$theta^2 - (pars$zstar - m)^2 - v) / pars$theta^2
  fishing <- pars$eta*Q((m - pars$phi) / sqrt(2*v + pars$tau^2))
  hypoxia <- pars$kappa*Q((m - pars$zeta) / sqrt(2*v + pars$nu^2))
  growth - fishing - hypoxia
}

# Compute rate of trait change from growth, from the mean traits (m)
# and the list of parameter values (pars)
effective_evo_growth <- function(m, pars) {
  v <- pars$sigma^2 # Trait variances
  # Components of trait effects of (effective) intrinsic growth:
  growth_evo <- 2*pars$rho*v*(pars$zstar - m) / pars$theta^2
  fishing_evo <- pars$eta*v*exp(-(m-pars$phi)^2/(2*v + pars$tau^2)) /
    sqrt(pi*(2*v + pars$tau^2))
  hypoxia_evo <- pars$kappa*v*exp(-(m-pars$zeta)^2/(2*v + pars$nu^2)) /
    sqrt(pi*(2*v + pars$nu^2))
  growth_evo - fishing_evo - hypoxia_evo
}

# Competition & trait change matrices, from the mean traits (m)
# and the list of parameter values (pars)
competition <- function(m, pars) {
  dm <- outer(m, m, FUN = `-`) # Difference matrix of trait means
  v <- pars$sigma^2 # Trait variances
  sv <- outer(v, v, FUN = `+`) # Sum matrix of trait variances
  alpha_other_dim <- pars$alpha0 * # Competition from overlap in
    matrix(c(1, pars$alphaI, pars$alphaI, 1), 2, 2) # non-body size traits
  alpha <- alpha_other_dim * exp(-dm^2/(2*(sv + pars$w^2))) /
    sqrt(2*pi*(sv + pars$w^2))
  beta <- alpha*v*(-dm) / (sv + pars$w^2)
  list(alpha = alpha, beta = beta)
}

# Right hand side of dynamical equations (state: cod and flounder densities,
# then cod and flounder trait means), in the format required by deSolve
eqs <- function(time, state, pars) {
  n <- state[1:2] # Species densities
  # If no cod-to-flounder feedback, set flounder density to a constant:
  if (pars$feedback == "no feedback") n[2] <- pars$Fpop
  m <- state[3:4] # Species trait means
  b <- effective_intr_growth(m, pars) # (Effective) intrinsic growth
  g <- effective_evo_growth(m, pars) # Trait effects of intrinsic growth
  coeff <- competition(m, pars) # Ingredients for effects of competition
  # Dynamical equations:
  dndt <- n * (b - drop(coeff$alpha %*% n)) # Equations for abundances
  # If no cod-to-flounder feedback, flounder density does not change:
  if (pars$feedback == "no feedback") dndt[2] <- 0
  dmdt <- pars$h2 * drop(g - coeff$beta %*% n) # Equations for trait means
  list(c(dndt, dmdt))
}
