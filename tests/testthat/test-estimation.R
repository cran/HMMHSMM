test_that("findmleHMM returns a fitted model with the S3 methods", {
  x <- make_hmm_data()
  fit <- findmleHMM(J = 2, x = x, obsdist = "norm", obspar = test_obspar,
                    Pi = test_Pi, verbose = FALSE)
  expect_s3_class(fit, "HMMHSMM_HMM")
  expect_true(is.finite(logLik(fit)))
  expect_equal(nobs(fit), length(x))
  expect_true(is.finite(AIC(fit)))
  expect_true(is.finite(BIC(fit)))
  expect_gt(BIC(fit), AIC(fit))
  expect_type(coef(fit), "list")
  expect_output(print(fit))
  expect_output(print(summary(fit)))
  # rows of the estimated transition matrix sum to one
  expect_equal(rowSums(fit$estimate$Pi), c(1, 1), tolerance = 1e-8)
})

test_that("findmleHMM recovers well-separated means", {
  x <- make_hmm_data(n = 500)
  fit <- findmleHMM(J = 2, x = x, obsdist = "norm", obspar = test_obspar,
                    Pi = test_Pi, verbose = FALSE)
  expect_equal(sort(fit$estimate$mean), c(0, 4), tolerance = 0.5)
})

test_that("a transition matrix with identical rows does not crash the fit", {
  x <- make_hmm_data()
  expect_no_error(
    fit <- findmleHMM(J = 2, x = x, obsdist = "norm", obspar = test_obspar,
                      Pi = matrix(0.5, 2, 2), verbose = FALSE)
  )
  expect_s3_class(fit, "HMMHSMM_HMM")
  expect_true(is.finite(fit$loglik))
})

test_that("findmleHSMM returns a fitted HSMM with the S3 methods", {
  x <- make_hsmm_data()
  fit <- findmleHSMM(x = x, J = 2, obsdist = "norm", dwelldist = "pois",
                     obspar = test_obspar, dwellpar = list(lambda = c(5, 8)),
                     Pi = matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE),
                     verbose = FALSE)
  expect_s3_class(fit, "HMMHSMM_HSMM")
  expect_true(is.finite(logLik(fit)))
  expect_equal(nobs(fit), length(x))
  expect_true(is.finite(AIC(fit)))
  expect_output(print(summary(fit)))
})

test_that("a fixed seed gives reproducible non-initialised estimation", {
  x <- make_hmm_data()
  a <- findmleHMMnostarting(J = 2, x = x, obsdist = "norm", no.initials = 3,
                            verbose = FALSE, seed = 7, num.workers = 1)
  b <- findmleHMMnostarting(J = 2, x = x, obsdist = "norm", no.initials = 3,
                            verbose = FALSE, seed = 7, num.workers = 1)
  expect_equal(a$loglik, b$loglik)
})

test_that("residuals can be computed for a fitted HMM", {
  skip_on_cran()
  x <- make_hmm_data()
  fit <- findmleHMM(J = 2, x = x, obsdist = "norm", obspar = test_obspar,
                    Pi = test_Pi, verbose = FALSE)
  res <- residualsHMM(x = x, HMM = fit, obsdist = "norm", verbose = FALSE)
  expect_false(is.null(res))
})
