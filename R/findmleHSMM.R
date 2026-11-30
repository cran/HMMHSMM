findmleHSMM <- function(x, J, M = NA, obsdist, dwelldist, obspar, dwellpar, Pi, delta = NULL, maxiter = 100, tol = 1e-05, shift = FALSE, verbose = TRUE, seed = NULL) {
  
  mc <- match.call()
  
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  if (!is.numeric(J) || length(J) != 1 || is.na(J) || floor(J) != J || J < 2) {
    stop("J must be an integer strictly greater than 1")
  }
  check_data(x)
  check_flag(shift, "shift")
  obs_entry_check <- get_obsdist(obsdist)
  dwell_entry_check <- get_dwelldist(dwelldist)
  check_transition_matrix(Pi, J, zero_diagonal = TRUE)
  check_delta(delta, J)
  check_par_list(obspar, obs_entry_check$params, J, "obspar", obsdist)
  check_par_list(dwellpar, dwell_entry_check$params, J, "dwellpar", dwelldist)
  if (isTRUE(shift)) {
    if (is.null(dwellpar$shift)) stop("dwellpar must include 'shift' when shift = TRUE.")
    check_shift_par(dwellpar$shift, J)
  }
  check_obs_support(x, obs_entry_check, obspar, J, obsdist)
  
  # Compute the stationary distribution via the transition probability matrix
  if(is.null(delta)){
    delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  }
  
  # Input validation
  if(!is.numeric(J) || floor(J) != J || J < 2) {
    stop("J must be an integer strictly greater than 1")
  }
  if(length(delta)!=J || nrow(Pi)!= J|| ncol(Pi)!=J) {
    stop("initial distribution must be vector of length J, transition matrix must be J x J")
  }
  # Maximum dwell time, EM iteration limit, and convergence tolerance
  check_na_or_positive_integer(M, "M")
  check_positive_integer(maxiter, "maxiter")
  check_positive_numeric(tol, "tol")
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  # Setup parameters
  if(!isTRUE(shift)){
    dwellpar$shift<- rep(1, J)
  }
  
  # Initialize EM algorithm
  Pi2 <- unserialize(serialize(Pi, NULL))  # Deep copy
  tau <- length(x)
  if(is.na(M)) M <- min(tau, 1000)
  loglik <- c()
  
  # Compute initial dwell-time probabilities
  dwell <- dwellprobs(M, J, dwelldist, dwellpar)
  dwellprobs_mat <- dwell$dwellprobs
  surv <- dwell$surv
  delta_preserved <- as.numeric(unlist(delta))
  
  # EM algorithm main loop
  for(iter in 1:maxiter) {
    current_delta <- delta_preserved
    
    # E-step: compute observation probabilities
    obsprobs_mat <- obsprobs(x, J, obsdist, obspar)
    
    # Null checks
    if (is.null(Pi)) stop("Pi is NULL")
    if (is.null(current_delta)) stop("delta is NULL")
    if (is.null(obsprobs_mat)) stop("obsprobs is NULL")
    if (is.null(dwellprobs_mat)) stop("dwellprobs is NULL")
    if (is.null(surv)) stop("surv is NULL")
    
    # Forward-backward algorithm for HSMMs
    forback <- backwards(
      transProb = as.matrix(Pi2),
      initDist = as.numeric(current_delta),
      obsProb = as.matrix(obsprobs_mat),
      durProb = as.matrix(dwellprobs_mat),
      survProb = as.matrix(surv),
      seqLen = as.integer(tau),
      numStates = as.integer(J),
      maxDur = as.integer(rep(M,J)),
      backwardProb = matrix(0, nrow = tau, ncol=J),
      normConst = numeric(tau),
      eta = numeric(M*J),
      forwardVars = matrix(0, nrow=tau, ncol=J),
      stateProb = numeric(J*tau),
      xi = matrix(0, nrow=tau, ncol=J),
      totalLen = as.integer(tau),
      backwardVars = matrix(0, nrow=tau, ncol=J)
    )
    
    # Extract posterior probabilities and transition matrix
    Pi <- forback$transProb
    delta_preserved <- if(is.null(forback$init)) current_delta else as.numeric(forback$init)
    eta <- forback$eta  # Dwell-time posteriors
    xi <- as.vector(forback$xi)  # State posteriors
    N <- forback$normConst  # Normalization constants
    
    # Handle numerical precision issues
    if(any(xi<0)) xi <- zapsmall(xi)
    if(any(eta<0)) eta <- zapsmall(eta)
    if(any(N<0)) N <- zapsmall(N)
    
    # M-step: re-estimate parameters
    weight <- matrix(xi, ncol=J)
    reestimates <- reestimate(x, weight, obsdist, eta, J, dwelldist, dwellpar, shift = shift)
    obspar <- reestimates$obspar
    dwellpar <- reestimates$dwellpar
    dwellprobs_mat <- reestimates$dwellprobs
    surv <- reestimates$surv
    
    # Compute log-likelihood
    loglik[iter] <- sum(log(N))
    if (verbose) message("loglik at iter ", iter, " : ", loglik[iter])
    
    # Check convergence
    if(iter > 2) {
      if(abs(loglik[iter] - loglik[iter - 1]) < tol) break()
    }
  }
  
  # Parameter counts, derived from the registries rather than list lengths:
  # get_*dist()$params already excludes "shift" by construction, so shift's
  # contribution to the count is added explicitly, only when it is actually
  # being estimated
  n_dwell_params <- length(dwell_entry$params) + as.integer(isTRUE(shift))
  n_obs_params <- length(obs_entry$params)
  p <- J * (J - 2) + (n_dwell_params + n_obs_params) * J
  
  AIC <- -2 * loglik[iter] + 2 * p
  BIC <- p * log(length(x)) - 2 * loglik[iter]
  
  # Prepare output
  dim(Pi) <- c(J, J)
  
  outcome <- list()
  outcome$loglikelihoods <- loglik[1:iter]
  outcome$AIC <- AIC
  outcome$BIC <- BIC
  outcome$delta <- delta_preserved
  outcome$Pi <- Pi
  outcome$dwellparameters <- dwellpar
  outcome$observationparameters <- obspar
  outcome$obsdist <- obsdist
  outcome$dwelldist <- dwelldist
  outcome$J <- J
  outcome$n <- tau
  outcome$shift <- shift
  outcome$M <- M
  outcome$converged <- (iter < maxiter)
  outcome$call <- mc
  class(outcome) <- "HMMHSMM_HSMM"
  
  # Report convergence status
  if(iter == maxiter) {
    if (verbose) message("function did not converge")
    return(outcome)
  } else {
    if (verbose) message("function converged at iteration ", iter)
    return(outcome)
  }
}