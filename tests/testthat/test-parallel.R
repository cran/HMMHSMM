test_that("the user's future plan is left unchanged", {
  skip_on_cran()
  skip_if_not_installed("future")
  x <- make_hmm_data()
  oplan <- future::plan(future::multisession, workers = 2)
  on.exit(future::plan(oplan), add = TRUE)
  before <- class(future::plan())

  findmleHMMnostarting(J = 2, x = x, obsdist = "norm", no.initials = 3,
                       verbose = FALSE, seed = 1, num.workers = 2)

  expect_equal(class(future::plan()), before)
})
