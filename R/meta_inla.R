#' Fitting a pairwise meta-analysis model using INLA.
#'
#' \code{meta_inla} fits a pairwise meta-analysis model using INLA
#'
#' The following model types are supported
#' \itemize{
#'   \item \code{FE}, fixed-effect model
#'   \item \code{RE}, random effects model
#'   }
#'
#' @param datINLA An object of \code{create_INLA_dat_pair}
#' @param fixed.par A numerical vector specifying the parameter of the normal prior
#' density for mean treatment effect, first value is parameter for mean, second is for variance.
#' @param tau.prior A string specifying the prior density for the heterogeneity standard deviation,
#' options are 'uniform' for uniform prior, 'half-normal' for half-normal prior and 'pc' for
#' penalised complexity (PC) prior. The developers of INLA recommend the PC prior, see
#' \code{\link{nma_inla}}. The uniform prior gives a warning.
#' @param tau.par A numerical vector specifying the parameter of the prior
#' density for heterogenety stdev.
#' \itemize{
#'   \item \code{var.par = c(u, l)}: \code{u} is lower bound and \code{l} is upper
#'   bound when \code{var.prior = 'uniform'}
#'   \item \code{var.par = c(m, v)}: \code{m} is mean and \code{v} is variance
#'   when \code{var.prior = 'uniform'}
#'   \item \code{var.par = c(u, alpha)}: the probability that the standard deviation is
#'   larger than \code{u} is \code{alpha}, when \code{var.prior = 'pc'}, e.g. \code{c(1, 0.1)}
#' }
#' @param mreg Logical indicating whether covariate(s) should be incorporated to fit a
#' meta-regression model, default \code{FALSE}
#' @param type A string indicating the type of the model, options are "FE", "RE".
#' @param approach A string indicating the approach of the model, options are "summary-level", "arm-level"
#' @param verbose Logical indicating whether the program should run in a verbose model, default \code{FALSE}.
#' @param inla.strategy A string specfying the strategy to use for the approximations of INLA;
#' one of 'gaussian', 'simplified.laplace' (default) or 'laplace', see \code{?INLA::control.inla}.
#' @param improve.hyperpar.dz,correct,correct.factor Ignored. Kept
#' so that existing code still runs: current versions of INLA no longer use these settings.
#' @return \code{meta_inla} returns a \code{meta_inla} object.
#'
#' @examples
#' data('TBdat')
#' ## Create the dataset suitable for INLA
#' TBdatINLA <- create_INLA_dat_pair(TBdat$TRT, TBdat$CON, TBdat$TRTTB, TBdat$CONTB)
#'
#' ## Fitting a random-effects model using arm-level approach
#' \dontrun{
#' if(requireNamespace('INLA', quietly = TRUE)){
#'  require('INLA', quietly = TRUE)
#' fit.TB.RE.INLA <- meta_inla(TBdatINLA, type = 'RE', approach = 'arm-level',
#' tau.prior = 'uniform', tau.par = c(0, 5))
#' }
#' }
#'
#' @export
meta_inla <- function(datINLA, fixed.par = c(0, 1000),
                      tau.prior = "uniform",
                      tau.par = c(0, 5),
                      type = "FE",
                      approach = "arm-level",
                      mreg = FALSE, verbose = FALSE, inla.strategy = "simplified.laplace",
                      improve.hyperpar.dz = 0.75,
                      correct = FALSE, correct.factor = 10) {
  check_inla()
  if (!is.data.frame(datINLA$data.arm)) {
    stop("Data MUST be a data frame!")
  }
  check_choice(type, c("FE", "RE"), "type")
  check_choice(approach, c("summary-level", "arm-level"), "approach")
  check_choice(tau.prior, c("uniform", "half-normal", "pc"), "tau.prior")
  if (mreg && is.null(datINLA$data.cont$cov)) {
    stop("Function argument \"cov\" must not be equal to \"NULL\"!")
  }
  arm.level <- approach == "arm-level"

  # Model formula. INLA finds het.prior in the environment of this function.
  # The second value of tau.par is passed to INLA as a precision.
  if (type == "RE") {
    if (tau.prior == "uniform") warn_uniform()
    het.prior <- switch(tau.prior,
                        "uniform" = uniform_sd_prior(tau.par),
                        "half-normal" = halfnormal_sd_prior(tau.par[1], tau.par[2]),
                        "pc" = pc_sd_prior(tau.par, "tau.par"))
  }
  inla.form <- stats::reformulate(
    c("-1", "d", if (mreg) "cov", if (arm.level) "mu",
      if (type == "RE") "f(het, model = \"iid\", hyper = list(theta = het.prior))"),
    response = "Y")

  if (arm.level) {
    fit.inla <- run_inla(inla.form, datINLA$data.arm, "binomial",
                         fixed.par, inla.strategy, verbose,
                         Ntrials = datINLA$data.arm$sampleSize)
  } else {
    fit.inla <- run_inla(inla.form, datINLA$data.cont, "normal",
                         fixed.par, inla.strategy, verbose,
                         scale = datINLA$data.cont$prec, control.family = known_variance())
  }

  fit.inla$nu <- as.matrix(fit.inla$summary.fixed[1, 1:5])
  if (mreg) {
    fit.inla$cov <- as.numeric(fit.inla$summary.fixed[2, 1:5])
  }
  fit.inla$tau <- NA
  if (type == "RE") {
    tau <- summary_sd(fit.inla, "het")
    marginal <- INLA::inla.tmarginal(function(x) 1 / sqrt(x),
                                     fit.inla$marginals.hyperpar[["Precision for het"]])
    tau.sd <- sqrt(INLA::inla.emarginal(function(x) x^2, marginal) -
                     INLA::inla.emarginal(function(x) x, marginal)^2)
    fit.inla$tau <- rbind(tau = c(tau[1], sd = tau.sd, tau[-1]))
  }

  fit.inla$fixed.par <- fixed.par
  fit.inla$tau.prior <- tau.prior
  fit.inla$tau.par <- tau.par
  fit.inla$type <- type
  fit.inla$approach <- approach
  fit.inla$mreg <- mreg
  fit.inla$inla.strategy <- inla.strategy

  class(fit.inla) <- "meta_inla"
  fit.inla
}

#' @export
print.meta_inla <- function (x, digits = 2, ...)
{
  if (!is.element("meta_inla", class(x)))
    stop("Argument 'x' must be an object of class \"meta.inla\".")
  cat("Time used: \n")
  print(x$cpu.used)
  if(x$mreg == FALSE){
    cat("Meta analysis using INLA\n")
    cat("Treatment effect\n")
    print(round(x$nu, digits))

  } else {
    cat("Meta regression using INLA\n")
    cat("Intercept\n")
    print(round(x$nu, digits))
    cat("Covariate\n")
    print(round(x$cov, digits))
  }
    if(x$type == "RE"){
      cat("Heterogeneity stdev\n")
      print(round(x$tau, digits))
    }

}
