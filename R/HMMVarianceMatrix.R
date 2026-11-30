HMMVarianceMatrix <- function(x, HMM, obsdist, h = 1e-5, method = "central", verbose = TRUE) {
  entry <- get_obsdist(obsdist)
  
  # Check the model supplied is of HMM class
  check_HMM_object(HMM)
  check_data(x)
  # Finite-difference step size for the numerical Hessian
  check_positive_numeric(h, "h")
  # Finite-difference scheme for the numerical Hessian
  if (!is.character(method) || length(method) != 1 || !method %in% c("central", "forward")) {
    stop("'method' must be either \"central\" or \"forward\".")
  }
  
  # Convert HMM to equivalent HSMM structure
  HSMM <- list()
  # Extract observation parameters (excludes Pi and delta)
  HSMM$observationparameters <- HMM$estimate[names(entry$params)]
  # Set geometric dwell parameters from transition probabilities
  HSMM$dwellparameters <- list()
  HSMM$dwellparameters$prob <- 1 - diag(HMM$estimate$Pi)  # P(leave state)
  HSMM$dwellparameters$shift <- rep(1, length(HSMM$dwellparameters$prob))
  # Create HSMM transition matrix (no self-transitions)
  HSMM$Pi <- HMM$estimate$Pi
  diag(HSMM$Pi) <- 0
  # Copy initial state probabilities
  HSMM$delta <- HMM$estimate$delta
  J <- length(HSMM$delta)
  # Class it so it passes HSMMVarianceMatrix()'s own validation
  class(HSMM) <- "HMMHSMM_HSMM"
  # Compute full variance-covariance matrix using HSMM framework
  var_cov <- HSMMVarianceMatrix(x, HSMM, obsdist = obsdist, dwelldist = "geom",
                                h = h, method = method, verbose = verbose)
  # Extract only observation parameter portion
  obs_param_count <- length(HSMM$observationparameters)
  var_cov <- var_cov[1:(J * obs_param_count), 1:(J * obs_param_count)]
  return(var_cov)
}