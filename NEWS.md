# nmaINLA (development version)

* No change to the interface or to the results: existing code runs as before.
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
