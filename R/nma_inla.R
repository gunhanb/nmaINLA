#' Fitting a network meta-analysis model using INLA
#'
#' \code{nma_inla} fits a network meta-analysis model using INLA.
#'
#' The following likelihood types are supported
#' \itemize{
#'   \item \code{normal}: for continuous (mean difference) data.
#'
#'   Required coloumns: \code{[mean, std.err]}
#'
#'   Result: relative mean difference
#'   \item \code{binomial}: for dichotomous data.
#'
#'   Required coloumns: \code{[responders, sampleSize]}
#'
#'   Result: log odds ratio
#'   \item \code{normal}: for event-rate (survival) data.
#'
#'   Required coloumns: \code{[responders, exposure]}
#'
#'   Result: log hazard ratio
#'   }
#'
#' The following model types are supported
#' \itemize{
#'   \item \code{FE}, ordinary fixed effect model, assuming homogeneity between trials
#'   (Dias et al., 2013)
#'   \item \code{consistency}, ordinary consistency model, assuming consistency in the
#'   network. (Jackson et al., 2014)
#'   \item \code{jackson}, the design-by-treatment interaction model with random
#'   inconsistency parameters. (Jackson et al., 2014)
#'   }
#'
#' @param datINLA An object of \code{create_INLA_dat}
#' @param likelihood The likelihood to be used.
#' @param fixed.par A numerical vector specifying the parameter of the normal prior
#' density for basic parameters, first value is parameter for mean, second is for variance.
#' @param tau.prior A string specifying the prior density for the heterogeneity standard deviation,
#' options are 'uniform' for uniform prior, 'half-normal' for half-normal prior and 'pc' for
#' penalised complexity (PC) prior. See the section on priors.
#' @param tau.par A numerical vector specifying the parameter of the prior
#' density for heterogenety stdev.
#' \itemize{
#'   \item \code{var.par = c(u, l)}: \code{u} is lower bound and \code{l} is upper
#'   bound when \code{var.prior = 'uniform'}.
#'   \item \code{var.par = c(m, v)}: \code{m} is mean and \code{v} is variance
#'   when \code{var.prior = 'half-normal'}.
#'   \item \code{var.par = c(u, alpha)}: the probability that the standard deviation is
#'   larger than \code{u} is \code{alpha}, when \code{var.prior = 'pc'}, e.g. \code{c(1, 0.1)}.
#' }
#' @param kappa.prior A string specifying the prior density for the inconsistency standard deviation,
#' options are 'uniform', 'half-normal' and 'pc' as for \code{tau.prior}.
#' @param kappa.par A numerical vector specifying the parameter of the prior.
#' density for inconsistency stdev. The definition of the priors is the same as for \code{tau.par}.
#' @param mreg Logical indicating whether covariate(s) should be incorporated to fit a
#' network meta-regression model, default \code{FALSE}.
#' @param type A string indicating the type of the model, options are "FE", "consistency" and "jackson".
#' @param verbose Logical indicating whether the program should run in a verbose model, default \code{FALSE}.
#' @param inla.strategy A string specfying the strategy to use for the approximations of INLA;
#' one of 'gaussian', 'simplified.laplace' (default) or 'laplace', see \code{?INLA::control.inla}.
#' @param improve.hyperpar,improve.hyperpar.dz,correct,correct.factor Ignored. Kept
#' so that existing code still runs: current versions of INLA no longer use these settings.
#' @return \code{nma_inla} returns a \code{nma_inla} object.
#'
#' @section Priors for the standard deviations:
#' The developers of INLA advise against bounded uniform priors and recommend the PC prior
#' (Simpson et al., 2017). With current versions of INLA, the uniform prior can give wrong
#' estimates, in particular of the inconsistency standard deviation, so a warning is given.
#' The uniform prior is still the default, so that existing code runs as before. There is
#' often little information about the inconsistency standard deviation in the data. Its
#' estimate then depends strongly on the prior, and a sensitivity analysis is advisable.
#'
#' @references Simpson D, Rue H, Riebler A, Martins TG, Sorbye SH. Penalising model component
#' complexity: a principled, practical approach to constructing priors. \emph{Statistical
#' Science}. 2017;32(1):1-28. \doi{10.1214/16-STS576}
#'
#' @examples
#' SmokdatINLA <- create_INLA_dat(dat = Smokdat, armVars = c('treatment' = 't', 'responders' = 'r'
#' ,'sampleSize' = 'n'), nArmsVar = 'na')
#' \dontrun{
#' ## Fitting a consistency model
#' if(requireNamespace('INLA', quietly = TRUE)){
#'  require('INLA', quietly = TRUE)
#' fit.Smok.cons.INLA <- nma_inla(SmokdatINLA, likelihood = 'binomial', type = 'consistency',
#' tau.prior = 'uniform', tau.par = c(0, 5))
#' }
#' }
#'
#' @export
nma_inla <- function(datINLA, likelihood = NULL, fixed.par = c(0, 1000), tau.prior = "uniform",
                     tau.par = c(0, 5), kappa.prior = "uniform", kappa.par = c(0, 5), mreg = FALSE,
                     type = "consistency", verbose = FALSE, inla.strategy = "simplified.laplace",
                     improve.hyperpar.dz = 0.75,
                     correct = FALSE, correct.factor = 10, improve.hyperpar = TRUE) {
  check_inla()
  if (!is.data.frame(datINLA)) {
    stop("Data MUST be a data frame!")
  }
  check_choice(likelihood, c("binomial", "normal", "poisson"), "likelihood")
  check_choice(type, c("FE", "consistency", "jackson"), "type")
  check_choice(tau.prior, c("uniform", "half-normal", "pc"), "tau.prior")
  check_choice(kappa.prior, c("uniform", "half-normal", "pc"), "kappa.prior")

  random <- c(consistency = "het", jackson = "het", jackson = "inc")
  random <- unname(random[names(random) == type])

  # Priors. The uniform prior of both standard deviations uses tau.par, unless
  # tau.par holds the parameters of a PC prior.
  if ("uniform" %in% c(tau.prior, kappa.prior)) {
    uniform.prior <- uniform_sd_prior(if (tau.prior == "pc") kappa.par else tau.par)
  }
  if ("uniform" %in% c(het = tau.prior, inc = kappa.prior)[random]) {
    warn_uniform()
  }
  if (length(random) > 0 && tau.prior == "half-normal") {
    tau.par[2] <- 1 / tau.par[2]
  }
  if (type == "jackson" && kappa.prior == "half-normal") {
    kappa.par[2] <- 1 / kappa.par[2]
  }
  if ("het" %in% random) {
    het.prior <- switch(tau.prior,
                        "uniform" = uniform.prior,
                        "half-normal" = halfnormal_sd_prior(tau.par[1], tau.par[2]),
                        "pc" = pc_sd_prior(tau.par, "tau.par"))
  }
  if ("inc" %in% random) {
    inc.prior <- switch(kappa.prior,
                        "uniform" = uniform.prior,
                        "half-normal" = halfnormal_sd_prior(kappa.par[1], kappa.par[2]),
                        "pc" = pc_sd_prior(kappa.par, "kappa.par"))
  }

  # Treatment comparisons of the same multi-arm trial have correlation 0.5.
  # INLA needs it on the internal scale of the exchangeable model.
  cor <- 0.5
  ngroup <- max(datINLA$na) - 1
  multi.arm <- list(model = "exchangeable",
                    hyper = list(rho = list(fixed = TRUE,
                                            initial = log((1 + cor * (ngroup - 1)) / (1 - cor)))))

  # Model formula. INLA finds the prior objects in the environment of the formula,
  # which is the environment of this function.
  basic <- grep("d1", names(datINLA), value = TRUE)
  random.terms <- sprintf(paste0("f(%1$s, model = \"iid\", hyper = list(theta = %1$s.prior), ",
                                 "group = g, control.group = multi.arm)"), random)
  inla.form <- stats::reformulate(c("-1", "mu", basic, if (mreg) "cov", random.terms),
                                  response = "Y")

  # Likelihood
  datINLA$Y <- if (likelihood == "normal") datINLA$mean else datINLA$responders
  lik.args <- switch(likelihood,
                     binomial = list(Ntrials = datINLA$sampleSize),
                     poisson = list(E = datINLA$exposure),
                     normal = list(scale = 1 / datINLA$std.err^2,
                                   control.family = known_variance()))
  fit.inla <- do.call(run_inla,
                      c(list(inla.form, datINLA, likelihood, fixed.par, inla.strategy, verbose),
                        lik.args))

  # Fixed effects: study baselines, then basic parameters, then the covariate
  N <- max(datINLA$study)
  N_d_params <- length(basic)
  fit.inla$d_params <- as.matrix(fit.inla$summary.fixed[N + seq_len(N_d_params), 1:5])
  if (mreg) {
    fit.inla$cov <- as.matrix(fit.inla$summary.fixed[N + N_d_params + 1, 1:5])
  }
  # Heterogeneity and inconsistency standard deviations
  fit.inla$hyperpar <- NA
  if (length(random) > 0) {
    fit.inla$hyperpar <- do.call(rbind, lapply(random, summary_sd, fit = fit.inla))
    if (type == "consistency") rownames(fit.inla$hyperpar) <- "tau"
  }

  fit.inla$fixed.par <- fixed.par
  fit.inla$tau.prior <- tau.prior
  fit.inla$tau.par <- tau.par
  fit.inla$kappa.prior <- kappa.prior
  fit.inla$kappa.par <- kappa.par
  fit.inla$type <- type
  fit.inla$mreg <- mreg
  fit.inla$inla.strategy <- inla.strategy
  fit.inla$N <- N
  fit.inla$N_d_params <- N_d_params

  class(fit.inla) <- "nma_inla"
  fit.inla
}
