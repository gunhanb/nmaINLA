# Internal helpers shared by nma_inla() and meta_inla(). None of these is exported.

# Stop with an informative message unless INLA is installed and attached.
check_inla <- function() {
  if (!requireNamespace("INLA", quietly = TRUE)) {
    stop("INLA need to be installed and loaded!\n",
         "Please use the following command to install and load INLA,\n",
         "install.packages(\"INLA\", repos = c(getOption(\"repos\"), ",
         "INLA = \"https://inla.r-inla-download.org/R/stable\"), dep = TRUE)\n",
         "library(INLA)", call. = FALSE)
  }
  if (!"package:INLA" %in% search()) {
    stop("INLA need to be loaded!\n",
         "Please use the following command to load INLA,\n",
         "library(INLA)", call. = FALSE)
  }
}

# Stop unless `x` is exactly one of `choices`.
check_choice <- function(x, choices, arg) {
  if (length(x) != 1 || !x %in% choices) {
    stop("Function argument \"", arg, "\" must be equal to ",
         paste0("\"", choices, "\"", collapse = " or "), "!", call. = FALSE)
  }
}

# Uniform(par[1], par[2]) prior for a standard deviation, as an INLA "table"
# prior for the log-precision.
uniform_sd_prior <- function(par) {
  # Grid of log-precisions. Extend it if INLA crashes.
  lprec <- seq(from = -40, to = 40, len = 20000)
  sd <- exp(lprec)^-0.5
  inside <- sd < par[2] & sd > par[1]
  # Outside the bounds: a tiny density, since log(0) is not allowed
  logdens <- ifelse(inside, log(1 / (par[2] - par[1])), log(9.98012604599318e-322))
  # Jacobian of the transformation from standard deviation to log-precision
  logdens <- logdens + log(0.5 * exp(-lprec / 2))
  list(prior = paste(c("table:", cbind(lprec, logdens)), collapse = " "))
}

# Half-normal prior for a standard deviation. INLA expects mean and precision.
halfnormal_sd_prior <- function(mean, prec) {
  list(prior = "logtnormal", param = c(mean, prec))
}

# Penalised complexity (PC) prior for a standard deviation: P(sd > par[1]) = par[2].
# This is the prior that the developers of INLA recommend.
pc_sd_prior <- function(par, arg) {
  if (length(par) != 2 || par[1] <= 0 || par[2] <= 0 || par[2] >= 1) {
    stop("For the PC prior, \"", arg, "\" must be c(u, alpha) with u > 0 and ",
         "0 < alpha < 1, meaning P(standard deviation > u) = alpha!", call. = FALSE)
  }
  list(prior = "pc.prec", param = par)
}

# INLA's default (compact) mode can be inaccurate with a bounded uniform prior.
warn_uniform <- function() {
  warning("The uniform prior can give wrong estimates of the heterogeneity and ",
          "inconsistency standard deviations with current versions of INLA. ",
          "The developers of INLA recommend the PC prior instead, ",
          "e.g. tau.prior = \"pc\", tau.par = c(1, 0.1).", call. = FALSE)
}

# Call INLA with the settings shared by all models.
#   response: name of the response column in `data`
#   ...     : likelihood-specific arguments (Ntrials, E, scale, control.family)
run_inla <- function(formula, data, family, fixed.par, inla.strategy, verbose, ...) {
  fit <- INLA::inla(formula, data = data, family = family, verbose = verbose,
                    control.fixed = list(expand.factor.strategy = "inla",
                                         mean = fixed.par[1], prec = 1 / fixed.par[2]),
                    control.compute = list(dic = TRUE, waic = TRUE, cpo = TRUE,
                                           mlik = TRUE, config = TRUE),
                    control.inla = list(strategy = inla.strategy), ...)
  if (!fit$ok) {
    stop("Something wrong while running model with data! ",
         "Please set verbose = TRUE to check!", call. = FALSE)
  }
  fit
}

# Known standard errors: the residual precision is fixed at 1 and scaled.
known_variance <- function() {
  list(hyper = list(prec = list(fixed = TRUE, initial = 0)))
}

# Posterior summary of the standard deviation of random effect `term`.
summary_sd <- function(fit, term) {
  name <- paste("Precision for", term)
  marginal <- fit$marginals.hyperpar[[name]]
  # Quantiles of the precision, rounded as in INLA's summary(). The order is
  # reversed because the standard deviation decreases with the precision.
  prec <- round(as.numeric(fit$summary.hyperpar[name, 3:5]), 3)
  c(mean = INLA::inla.emarginal(function(x) 1 / sqrt(x), marginal),
    stats::setNames(rev(sqrt(1 / prec)), c("0.025quant", "0.5quant", "0.975quant")))
}
