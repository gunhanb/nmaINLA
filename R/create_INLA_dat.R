#' Prepare network meta-analysis dataset for INLA.
#'
#' \code{create_INLA_dat} converts datasets in the one-study-per-row format to one-arm-per-row format
#', then adds indicator (dummy) variables for the basic contrasts,
#' heterogeneity random effects and design-specific inconsistency random effects and for
#' correlated multi-arm trials.
#'
#' The resulting data.frame can be used as data argument in \code{nma_inla}.
#'
#' @param dat Data in one-study-per-row format. Treatments must be coded 1, 2, ..., without
#' gaps, and the treatment with the smallest code must be in the first arm of each study.
#' @param armVars Vector of per-arm variables
#'  The name of each component will be the column name in the resulting dataset.
#' @param covariate Optional. Vector of study-specific covariate
#' @param design Optional. Vector of study-specific design. We refer design for
#' the set of treatments in each trial.
#' @param nArmsVar Variable holding the number of arms for each study.
#' @return A data frame with the generated coloumns.
#' @author Burak Kuersad Guenhan, \email{burak.gunhan@med.uni-goettingen.de},
#' Rafael Sauter and Gert van Valkenhoef
#' @seealso \code{gemtc::mtc.data.studyrow}
#' @examples
#' data('Smokdat')
#' ## Create the dataset suitable for INLA
#' SmokdatINLA <- create_INLA_dat(dat = Smokdat, armVars = c('treatment' = 't', 'responders' = 'r'
#' ,'sampleSize' = 'n'), nArmsVar = 'na')
#' ## Check that the data are correct
#' print(SmokdatINLA)
#' @export
create_INLA_dat <- function(dat = dat,
                            armVars = c(treatment = "t", responders = "r", sampleSize = "n"),
                            covariate = "cov",
                            design = "des",
                            nArmsVar = "na") {
  if (is.null(dat[[nArmsVar]])) {
    stop("Data has no column \"", nArmsVar, "\" with the number of arms (argument \"nArmsVar\")!")
  }
  nArms <- dat[[nArmsVar]]
  study <- rep(seq_len(nrow(dat)), times = nArms)
  arm <- sequence(nArms)
  N <- length(study)

  # One row per arm. Column j of a variable (e.g. "r2") holds the values of arm j.
  arm_values <- function(var) {
    unlist(lapply(seq_len(N), function(i) {
      value <- dat[[paste0(var, arm[i])]][study[i]]
      if (is.null(value)) NA else value
    }))
  }
  datINLA <- data.frame(c(list(study = study), lapply(armVars, arm_values)))
  datINLA$na <- rep(nArms, times = nArms)
  datINLA$baseline <- rep(dat[[paste0(armVars[[1]], 1)]], times = nArms)
  # Study must be a factor for INLA
  datINLA$mu <- as.factor(study)

  # Basic parameters (treatment effects relative to treatment 1).
  # An arm with treatment j in a trial with baseline k has effect d1j - d1k.
  labels <- sort(unique(datINLA$treatment))
  index <- seq_along(labels)
  if (!all(labels == index)) {
    stop("Treatments must be coded 1, 2, ..., without gaps! The codes in the data are: ",
         paste(labels, collapse = ", "), call. = FALSE)
  }
  unordered <- unique(study[which(datINLA$treatment < datINLA$baseline)])
  if (length(unordered) > 0) {
    stop("The treatment with the smallest code must be in the first arm of each study! ",
         "Please reorder the arms of the studies in these rows: ",
         paste(unordered, collapse = ", "), call. = FALSE)
  }
  for (k in index[-1]) {
    plus <- datINLA$treatment %in% k & datINLA$baseline %in% index[index < k]
    minus <- datINLA$baseline %in% k & datINLA$treatment %in% index[index > k]
    datINLA[[paste0("d1", labels[k])]] <- plus - minus
  }

  # Indicators are missing in the baseline arm of each trial
  first <- arm == 1
  not_first <- function(x) replace(x, first, NA)
  datINLA$g <- not_first(arm - 1L)     # correlation in multi-arm trials
  datINLA$het <- not_first(study)      # heterogeneity random effects
  if (!is.null(dat[[design]])) {       # inconsistency random effects
    datINLA$inc <- not_first(rep(dat[[design]], times = nArms))
  }
  if (!is.null(dat[[covariate]])) {
    datINLA$cov <- replace(rep(dat[[covariate]], times = nArms),
                           first & datINLA$baseline %in% 1, NA)
  }
  datINLA
}
