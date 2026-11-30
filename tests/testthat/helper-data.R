# Small simulated data sets shared by the tests
test_Pi <- matrix(c(0.9, 0.1,
                    0.2, 0.8), nrow = 2, byrow = TRUE)
test_obspar <- list(mean = c(0, 4), sd = c(1, 1))

make_hmm_data <- function(n = 200, seed = 1) {
  set.seed(seed)
  generateHMM(n = n, J = 2, obsdist = "norm",
              obspar = test_obspar, Pi = test_Pi)$x
}

make_hsmm_data <- function(n = 200, seed = 1) {
  set.seed(seed)
  generateHSMM(n = n, J = 2, obsdist = "norm", dwelldist = "pois",
               obspar = test_obspar, dwellpar = list(lambda = c(5, 8)),
               Pi = matrix(c(0, 1, 1, 0), nrow = 2, byrow = TRUE))$x
}
