#' Prepare pairwise meta-analysis dataset for INLA.
#'
#' \code{create_INLA_dat_pair} creates two dataframes, one to use in
#' a contrast based and the other in an arm-based pairwise meta-analysis.
#'
#' The resulting data.frame can be used as data argument in
#' \code{meta_inla}.
#'
#'
#' @param ntrt Number of subjects in treatment arm
#' @param nctrl Number of subjects in control arm
#' @param ptrt Number of events in treatment arm
#' @param pctrl Number of events in treatment arm
#' @param cov Optional argument to include a covariate in the model
#' @return A list of two dataframe objects
#' @examples
#' data('TBdat')
#' ## Create the dataset suitable for INLA
#' TBdatINLA <- create_INLA_dat_pair(TBdat$TRT, TBdat$CON, TBdat$TRTTB, TBdat$CONTB)
#'
#' ## Check that the data are correct
#' print(TBdatINLA)
#' @export
create_INLA_dat_pair <- function(ntrt, nctrl, ptrt, pctrl, cov = NULL) {
  N <- length(ptrt)

  # Dataset for summary-level meta-analysis: observed log odds ratios and precisions.
  # Continuity correction in case of zero events; both corrections increase ntrt.
  zero.trt <- ptrt == 0
  zero.ctrl <- pctrl == 0
  r1 <- ifelse(zero.trt, 0.5, ptrt)
  r0 <- ifelse(zero.ctrl, 0.5, pctrl)
  n1 <- ntrt + zero.trt + zero.ctrl
  n0 <- nctrl
  data.cont <- data.frame(cbind(d = 1,
                                Y = log((r1 * (n0 - r0)) / ((n1 - r1) * r0)),
                                prec = 1 / (1 / r1 + 1 / (n1 - r1) + 1 / r0 + 1 / (n0 - r0)),
                                het = seq_len(N),
                                cov = cov))

  # Dataset for arm-level meta-analysis: control and treatment arm of each study
  data.arm <- data.frame(cbind(Y = c(rbind(pctrl, ptrt)),
                               sampleSize = c(rbind(nctrl, ntrt)),
                               d = rep(0:1, times = N),
                               het = c(rbind(NA, seq_len(N))),
                               cov = if (!is.null(cov)) c(rbind(NA, cov))))
  data.arm$mu <- as.factor(rep(seq_len(N), each = 2))

  list(data.cont = data.cont, data.arm = data.arm)
}
