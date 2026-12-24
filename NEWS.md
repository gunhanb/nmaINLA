# nmaINLA (development version)

* `nma_inla()` and `meta_inla()` have a new option for the priors of the
  heterogeneity and inconsistency standard deviations: the penalised complexity
  (PC) prior, e.g. `tau.prior = "pc", tau.par = c(1, 0.1)` for P(tau > 1) = 0.1.
  The developers of INLA recommend it instead of a bounded uniform prior.
* The uniform prior now gives a warning, because it can lead to wrong estimates
  with current versions of INLA. It is still the default.
* Bug fix: with `kappa.prior = "uniform"`, `nma_inla()` ignored `kappa.par` and
  used `tau.par` for the inconsistency standard deviation. This changes the
  results of models with `type = "jackson"` if the two arguments differ, also if
  only `tau.par` was given and `kappa.par` was left at its default `c(0, 5)`.
* Bug fix: with `tau.prior = "half-normal"`, `meta_inla()` used the variance in
  `tau.par` as a precision. This changes the results of models with
  `type = "RE"`, unless the variance is 1.
* Bug fix: for studies without events in the control arm, `create_INLA_dat_pair()`
  added the patient of the continuity correction to the treatment arm instead of
  the control arm. This changes the results of `meta_inla()` slightly for such
  studies with `approach = "summary-level"`.
* Bug fix: the quantiles of the heterogeneity and inconsistency standard
  deviations were calculated from precisions rounded to three digits. They change
  noticeably only for large standard deviations.
* Bug fix: with half-normal priors, the elements `tau.par` and `kappa.par` of an
  `nma_inla` object contain the variance given by the user, not its inverse.
* `create_INLA_dat()` now stops if the treatments are not coded 1, 2, ..., or if the
  treatment with the smallest code is not in the first arm of a study. Before, it
  returned wrong contrasts without a message.
* Apart from these bug fixes, existing code runs as before and gives the same results.
* The internals of `nma_inla()`, `meta_inla()`, `create_INLA_dat()` and
  `create_INLA_dat_pair()` were simplified, and shared code was moved to helper
  functions.
* `INLA::inla.hyperpar()` is no longer called, since current versions of INLA
  skip it. The arguments `improve.hyperpar`, `improve.hyperpar.dz`, `correct` and
  `correct.factor` are still accepted, but they are ignored.
* `meta_inla()` now uses its argument `verbose`.
* Invalid arguments give clearer error messages.
* The tests cover all model types and compare results with a tolerance.
* `CITATION` uses `bibentry()`.

# nmaINLA 1.1.0

* Update for changes in INLA.
