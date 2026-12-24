# Reference values: nmaINLA 1.1.0 with INLA 26.8.22

skip_if_no_inla <- function() {
  skip_on_cran()
  skip_if_not_installed("INLA")
  suppressPackageStartupMessages(require("INLA", quietly = TRUE))
}

# INLA is an approximation and changes slightly between versions
expect_close <- function(object, expected, tolerance = 0.02) {
  expect_lt(max(abs(unname(object) - expected)), tolerance)
}

binary <- c(treatment = "t", responders = "r", sampleSize = "n")
smoking <- create_INLA_dat(Smokdat, armVars = binary)
tb <- create_INLA_dat_pair(TBdat$TRT, TBdat$CON, TBdat$TRTTB, TBdat$CONTB,
                           cov = TBdat$Latitude - mean(TBdat$Latitude))

test_that("create_INLA_dat_pair() prepares both datasets", {
  expect_equal(tb$data.cont$Y[3], -1.386, tolerance = 1e-3)
  expect_equal(tb$data.arm$Y[3], 29)
  expect_equal(nrow(tb$data.arm), 2 * nrow(TBdat))
})

test_that("the continuity correction is applied to the arm without events", {
  # 5/100 vs 0/50, 0/100 vs 5/50, 0/100 vs 0/50 and 5/100 vs 5/50
  dat <- create_INLA_dat_pair(ntrt = rep(100, 4), nctrl = rep(50, 4),
                              ptrt = c(5, 0, 0, 5), pctrl = c(0, 5, 0, 5))$data.cont
  events <- cbind(c(5, 0.5, 0.5, 5), c(0.5, 5, 0.5, 5))
  no.events <- cbind(c(95, 100.5, 100.5, 95), c(50.5, 45, 50.5, 45))
  expect_equal(dat$Y, log(events[, 1] / no.events[, 1]) - log(events[, 2] / no.events[, 2]))
  expect_equal(dat$prec, 1 / rowSums(1 / cbind(events, no.events)))
})

test_that("create_INLA_dat() prepares one row per arm", {
  expect_equal(nrow(smoking), sum(Smokdat$na))
  expect_equal(smoking$responders[1:3], c(9, 23, 10))
  expect_equal(smoking$baseline[47:50], c(3, 3, 3, 3))
  # last trial compares treatments 3 and 4: effect d14 - d13
  expect_equal(unlist(smoking[50, c("d12", "d13", "d14")]), c(d12 = 0, d13 = -1, d14 = 1))
  expect_true(all(is.na(smoking$het[smoking$treatment == smoking$baseline])))
})

test_that("create_INLA_dat() rejects treatment codes that it cannot handle", {
  recode <- function(f) {
    dat <- Smokdat
    dat[c("t1", "t2", "t3")] <- lapply(dat[c("t1", "t2", "t3")], f)
    create_INLA_dat(dat, armVars = binary)
  }
  expect_error(recode(function(t) 10 * t), "10, 20, 30, 40")
  expect_error(recode(function(t) ifelse(t > 2, t + 1, t)), "without gaps")
  expect_error(recode(function(t) c("None", "Self", "Ind", "Group")[t]), "without gaps")

  # first two arms of study 5 swapped
  swapped <- Smokdat
  swapped[5, c("t1", "r1", "n1", "t2", "r2", "n2")] <-
    Smokdat[5, c("t2", "r2", "n2", "t1", "r1", "n1")]
  expect_error(create_INLA_dat(swapped, armVars = binary), "rows: 5")
})

test_that("invalid arguments are rejected", {
  expect_error(create_INLA_dat(Smokdat, armVars = binary, nArmsVar = "arms"), "nArmsVar")
  skip_if_no_inla()
  expect_error(nma_inla(smoking), "likelihood")
  expect_error(nma_inla(smoking, "binomial", type = "RE"), "type")
  expect_error(meta_inla(tb, approach = "arm"), "approach")
})

test_that("network meta-analysis: smoking cessation data", {
  skip_if_no_inla()
  fe <- nma_inla(smoking, likelihood = "binomial", type = "FE")
  expect_close(fe$d_params[, "mean"], c(0.228, 0.765, 0.841))

  expect_warning(cons <- nma_inla(smoking, likelihood = "binomial", type = "consistency"),
                 "uniform prior")
  expect_close(cons$d_params[, "mean"], c(0.492, 0.840, 1.099))
  expect_close(cons$hyperpar[1, ], c(0.838, 0.546, 0.814, 1.267))
  expect_output(print(cons), "Heterogeneity stdev")

  jackson <- nma_inla(smoking, likelihood = "binomial", type = "jackson",
                      tau.prior = "half-normal", tau.par = c(0, 1),
                      kappa.prior = "half-normal", kappa.par = c(0, 0.5))
  expect_close(jackson$d_params[, "mean"], c(0.559, 0.901, 1.177))
  expect_close(jackson$hyperpar[, "mean"], c(0.812, 0.377))
  expect_output(print(jackson), "Inconsistency stdev")
  # the result contains the prior parameters as given
  expect_equal(jackson$tau.par, c(0, 1))
  expect_equal(jackson$kappa.par, c(0, 0.5))
})

test_that("network meta-analysis: continuous and rate data", {
  skip_if_no_inla()
  diabetes <- create_INLA_dat(Diabetesdat,
                              armVars = c(treatment = "t", mean = "y", std.err = "se"))
  fit <- suppressWarnings(nma_inla(diabetes, likelihood = "normal"))
  expect_close(fit$d_params[1:3, "mean"], c(-1.125, -1.233, -1.128))
  expect_close(fit$hyperpar[1, "mean"], 0.345)

  fat <- create_INLA_dat(Dietaryfatdat,
                         armVars = c(treatment = "t", responders = "r", exposure = "E"))
  fit <- suppressWarnings(nma_inla(fat, likelihood = "poisson"))
  expect_close(fit$d_params[, "mean"], -0.015)
  expect_close(fit$hyperpar[1, "mean"], 0.132)
})

test_that("large standard deviations are not affected by rounding", {
  skip_if_no_inla()
  dat <- Diabetesdat
  columns <- grep("^(y|se)[0-9]$", names(dat))
  dat[columns] <- 100 * dat[columns]
  dat <- create_INLA_dat(dat, armVars = c(treatment = "t", mean = "y", std.err = "se"))
  fit <- nma_inla(dat, likelihood = "normal", fixed.par = c(0, 1e7),
                  tau.prior = "pc", tau.par = c(100, 0.1))
  expect_equal(unname(fit$hyperpar[1, -1]),
               rev(1 / sqrt(as.numeric(fit$summary.hyperpar[1, 3:5]))))
})

test_that("network meta-regression: stroke data", {
  skip_if_no_inla()
  stroke <- Strokedat[-13, ]
  stroke$age <- stroke$age - mean(stroke$age)
  stroke <- create_INLA_dat(stroke, armVars = binary, covariate = "age")
  fit <- suppressWarnings(nma_inla(stroke, likelihood = "binomial", mreg = TRUE))
  expect_equal(rownames(fit$cov), "cov")
  expect_equal(nrow(fit$d_params), 14)
  expect_output(print(fit), "Covariate")
})

test_that("pairwise meta-analysis: TB data", {
  skip_if_no_inla()
  expect_close(meta_inla(tb)$nu[1:2], c(-0.477, 0.041))

  expect_warning(re <- meta_inla(tb, type = "RE"), "uniform prior")
  expect_close(re$nu[1:2], c(-0.761, 0.215))
  expect_close(re$tau[1, ], c(0.679, 0.197, 0.389, 0.646, 1.161))

  mreg <- suppressWarnings(meta_inla(tb, type = "RE", approach = "summary-level", mreg = TRUE))
  expect_close(mreg$nu[1:2], c(-0.759, 0.131))
  expect_close(mreg$cov[1], -0.031, tolerance = 0.002)
  expect_output(print(mreg), "Meta regression")
})

test_that("each standard deviation uses its own prior parameters", {
  skip_if_no_inla()
  fit <- suppressWarnings(nma_inla(smoking, likelihood = "binomial", type = "jackson",
                                   tau.par = c(0, 5), kappa.par = c(0, 3)))
  # Upper bound of the uniform prior that INLA used. The prior is stored as
  # "table: <log-precisions> <log-densities>".
  upper_bound <- function(term) {
    values <- scan(text = sub("table:", "", term$hyper$theta$prior), quiet = TRUE)
    values <- matrix(values, ncol = 2)
    max(exp(-values[values[, 2] > -700, 1] / 2))
  }
  expect_equal(sapply(fit$all.hyper$random, upper_bound), c(5, 3), tolerance = 0.01)
})

test_that("half-normal prior: tau.par holds the mean and the variance", {
  skip_if_no_inla()
  # Reference medians: computed on a grid of fixed tau, as for the PC prior below
  for (prior in list(c(var = 0.25, median = 0.579), c(var = 0.01, median = 0.329))) {
    fit <- meta_inla(tb, type = "RE", tau.prior = "half-normal", tau.par = c(0, prior[["var"]]))
    expect_close(fit$tau[1, "0.5quant"], prior[["median"]])
  }
})

test_that("PC prior", {
  skip_if_no_inla()
  # Reference medians: marginal likelihood of INLA on a grid of fixed tau and
  # kappa, multiplied by the prior and integrated numerically
  expect_silent(fit <- nma_inla(smoking, likelihood = "binomial", type = "jackson",
                                tau.prior = "pc", tau.par = c(1, 0.1),
                                kappa.prior = "pc", kappa.par = c(1, 0.1)))
  expect_close(fit$hyperpar[, "0.5quant"], c(0.76, 0.19), tolerance = 0.03)

  re <- meta_inla(tb, type = "RE", tau.prior = "pc", tau.par = c(1, 0.1))
  expect_close(re$tau[1, "0.5quant"], 0.584)

  expect_error(nma_inla(smoking, "binomial", tau.prior = "pc"), "tau.par")
  expect_error(meta_inla(tb, type = "RE", tau.prior = "pc", tau.par = c(1, 2)), "tau.par")
})
