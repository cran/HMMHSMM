localdecodeHSMM <- function(x, M = NA, HSMM, obsdist, dwelldist){
  get_obsdist(obsdist)
  get_dwelldist(dwelldist)
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_data(x)
  # Maximum dwell time to consider
  check_na_or_positive_integer(M, "M")
  
  # Extract model parameters
  J <- length(HSMM$delta)
  obspar <- HSMM$observationparameters
  dwellpar <- HSMM$dwellparameters
  Pi <- HSMM$Pi
  # Use stationary distribution if delta not available
  delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  # Setup algorithm parameters
  tau <- length(x)
  if(is.na(M)){
    M <- min(1000, tau)  # Set maximum dwell time
  }
  # Compute dwell-time probabilities and survival functions
  dwell <- dwellprobs(M, J, dwelldist, dwellpar)
  dwellprobs_mat <- dwell$dwellprobs
  surv <- dwell$surv
  # Compute observation probabilities
  obsprobs_mat <- obsprobs(x, J, obsdist, obspar)
  # HSMM forward-backward algorithm
  # Computes posterior state probabilities accounting for dwell times
  fb_result <- backwards(
    transProb = as.matrix(Pi),
    initDist = as.numeric(delta),
    obsProb = as.matrix(obsprobs_mat),
    durProb = as.matrix(dwellprobs_mat),  # Dwell-time probabilities
    survProb = as.matrix(surv),       # Survival probabilities
    seqLen = as.integer(tau),
    numStates = as.integer(J),
    maxDur = as.integer(rep(M,J)),
    backwardProb = matrix(0, nrow = tau, ncol=J),
    normConst = numeric(tau),
    eta = numeric(M*J),
    forwardVars = matrix(0, nrow=tau, ncol=J),
    stateProb = numeric(J*tau),
    xi = matrix(0, nrow=tau, ncol=J),    # Posterior state probabilities
    totalLen = as.integer(tau),
    backwardVars = matrix(0, nrow=tau, ncol=J)
  )
  # Extract smoothed state probabilities
  smoothedprobs <- as.vector(fb_result$xi)
  # Local decoding: most likely state at each time point
  states <- apply(matrix(smoothedprobs, ncol=J), 1, which.max)
  return(states)
}