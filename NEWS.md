# HMMHSMM 0.2.0

## New features

* Fitted models are now S3 objects of class `HMMHSMM_HMM` or `HMMHSMM_HSMM`,
  with `print`, `summary`, `logLik`, `coef` and `nobs` methods. As a result
  `AIC()` and `BIC()` work directly on fitted models. `IC()` gives further
  information criteria.
* Users can add their own observation and dwell-time distributions with
  `register_obsdist()` and `register_dwelldist()`. Registered distributions
  work with every function in the package, including the parallel functions.
  `get_obsdist()`, `list_obsdists()`, `get_dwelldist()` and
  `list_dwelldists()` inspect the registries.
* `findmleHMMnostarting()`, `findmleHSMMnostarting()`, `confintHMM()`,
  `confintHSMM()` and the plotting functions that call them now run in
  parallel through the `future` framework. The number of worker processes is
  set with `num.workers`, and by default is one less than the number of
  available cores.
* Added the `daily_maxima` dataset (daily maxima of geomagnetic variation at
  Eskdalemuir, 2002-2005).

## Improvements

* Functions now check their arguments on entry and stop with messages that
  name the problem, for example a missing observation parameter, an
  unregistered distribution, or missing values in the data.

## Dependencies

* New imports: `future`, `future.apply` and `parallelly`.

# HMMHSMM 0.1.0

* First CRAN release.
