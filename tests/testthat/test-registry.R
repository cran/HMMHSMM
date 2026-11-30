test_that("built-in distributions are registered", {
  obs <- list_obsdists()
  expect_true(all(c("norm", "gamma", "pois", "gev") %in% obs))
  expect_true(all(c("pois", "nbinom", "geom") %in% list_dwelldists()))
})

test_that("register_obsdist checks its arguments", {
  expect_error(register_obsdist(name = 1, params = list(mu = "identity"),
                                dfun = dnorm, rfun = rnorm,
                                init_fun = function(x, J) list()))
  expect_error(register_obsdist(name = "bad_params", params = list(mu = "cube"),
                                dfun = dnorm, rfun = rnorm,
                                init_fun = function(x, J) list()))
})

test_that("a user-defined distribution can be registered and used for estimation", {
  dlaplace <- function(x, mu, b, log = FALSE) {
    d <- -log(2 * b) - abs(x - mu) / b
    if (log) d else exp(d)
  }
  register_obsdist(
    name = "laplace_test",
    params = list(mu = "identity", b = "log"),
    dfun = function(x, par, log = TRUE) {
      dlaplace(x, par$mu, par$b, log = log)
    },
    rfun = function(n, par) {
      par$mu + par$b * (log(runif(n)) - log(runif(n)))
    },
    init_fun = function(cluster_x) {
      list(mu = median(cluster_x),
           b = max(mean(abs(cluster_x - median(cluster_x))), 0.1))
    }
  )
  expect_true("laplace_test" %in% list_obsdists())

  Pi <- matrix(c(0.9, 0.1, 0.2, 0.8), nrow = 2, byrow = TRUE)
  sim <- generateHMM(n = 300, J = 2, obsdist = "laplace_test",
                     obspar = list(mu = c(0, 5), b = c(1, 1)),
                     Pi = Pi, seed = 3)
  expect_length(sim$x, 300)

  fit <- findmleHMMnostarting(J = 2, x = sim$x, obsdist = "laplace_test",
                              no.initials = 3, seed = 1, verbose = FALSE,
                              num.workers = 1)
  expect_s3_class(fit, "HMMHSMM_HMM")
  expect_true(is.finite(fit$loglik))
  expect_equal(sort(fit$estimate$mu), c(0, 5), tolerance = 1)
})
