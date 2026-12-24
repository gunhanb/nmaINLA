# nmaINLA (development version)

* `nma_inla()` and `meta_inla()` have a new option for the priors of the
  heterogeneity and inconsistency standard deviations: the penalised complexity
  (PC) prior, e.g. `tau.prior = "pc", tau.par = c(1, 0.1)` for P(tau > 1) = 0.1.
  The developers of INLA recommend it instead of a bounded uniform prior.
* The uniform prior now gives a warning, because it can lead to wrong estimates
  with current versions of INLA. It is still the default.
* Existing code runs as before and gives the same results.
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
