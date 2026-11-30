test_that("missing observation parameters give a clear error", {
  x <- make_hmm_data()
  expect_error(
    findmleHMM(J = 2, x = x, obsdist = "norm", Pi = test_Pi,
               obspar = list(mean = c(0, 4)), verbose = FALSE),
    "sd"
  )
})

test_that("an unregistered distribution gives a clear error", {
  x <- make_hmm_data()
  expect_error(
    findmleHMM(J = 2, x = x, obsdist = "not_a_distribution", Pi = test_Pi,
               obspar = test_obspar, verbose = FALSE),
    "not registered"
  )
})

test_that("missing values in the data give a clear error", {
  x <- make_hmm_data()
  x[3] <- NA
  expect_error(
    findmleHMM(J = 2, x = x, obsdist = "norm", Pi = test_Pi,
               obspar = test_obspar, verbose = FALSE),
    "missing"
  )
})

test_that("a transition matrix whose rows do not sum to one is rejected", {
  x <- make_hmm_data()
  expect_error(
    findmleHMM(J = 2, x = x, obsdist = "norm", obspar = test_obspar,
               Pi = matrix(c(0.9, 0.1, 0.1, 0.8), 2, byrow = TRUE),
               verbose = FALSE)
  )
})

test_that("an invalid number of states is rejected", {
  x <- make_hmm_data()
  expect_error(
    findmleHMMnostarting(J = 0, x = x, obsdist = "norm", verbose = FALSE)
  )
})
