globaldecodeHSMM <- function(x, M = NA, HSMM, obsdist, dwelldist, shift=FALSE) {
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_flag(shift, "shift")
  check_data(x)
  # Maximum dwell time to consider
  check_na_or_positive_integer(M, "M")
  
  # Extract model parameters
  J <- length(HSMM$delta)
  dwellpar <- HSMM$dwellparameters
  obspar <- HSMM$observationparameters
  Pi <- HSMM$Pi
  # dwellpar$shift already reflects how the model was fit, so it is used as-is
  # Use stationary distribution if delta not available
  delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  # Setup algorithm parameters
  tau <- length(x)
  M <- if(is.na(M)) min(tau, 1000) else M
  min_log_prob <- -1e300  # Log of very small probability
  safe_log <- function(p) {
    lp <- log(p)
    lp[!is.finite(lp)] <- min_log_prob
    lp
  }
  # Compute dwelltime probabilities
  dwellProbabilities <- dwellprobs(M, J, dwelldist, dwellpar)
  # Convert transition probabilities to log scale
  transitionLogProbs <- safe_log(Pi)
  # Convert initial probabilities to log scale
  initialLogProbs <- safe_log(delta)
  # Convert dwelltime and survival probabilities to log scale
  flatDwellLogProbs <- safe_log(as.vector(dwellProbabilities$dwellprobs))
  flatSurvLogProbs <- safe_log(as.vector(dwellProbabilities$surv))
  # Convert observation probabilities to log scale
  observationProbabilities <- obsprobs(x, J, obsdist, obspar)
  obsLogProbs <- safe_log(as.vector(observationProbabilities))
  # Initialize arrays for Viterbi algorithm
  forwardProbsArray <- numeric(tau * J)
  prevStatesArray <- integer(tau * J)
  durationsArray <- integer(tau * J)
  pathArray <- integer(tau)
  maxDurations <- rep(M, J)
  # Call HSMM Viterbi algorithm (implemented in C++)
  # Finds optimal state sequence considering dwell times
  viterbi(
    as.numeric(t(transitionLogProbs)),
    as.numeric(initialLogProbs),
    as.numeric(obsLogProbs),
    as.numeric(flatDwellLogProbs),
    as.numeric(flatSurvLogProbs),
    as.integer(tau),
    as.integer(J),
    as.integer(maxDurations),
    forwardProbsArray,
    pathArray,
    prevStatesArray,
    durationsArray
  )
  # Extract optimal state sequence
  stateSequence <- pathArray + 1  # Convert from 0-indexed to 1-indexed
  return(stateSequence)
}