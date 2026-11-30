findmleHMM <- function(J, x, obsdist, obspar, Pi, EM = FALSE, verbose = TRUE, seed = NULL, ...) {
  
  mc <- match.call()
  
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Validate input parameters
  if (!is.numeric(J) || floor(J) != J || J < 2) {
    stop("J must be an integer strictly greater than 1")
  }
  
  entry <- get_obsdist(obsdist)
  
  # Validate Pi
  if (!is.matrix(Pi) || nrow(Pi) != J || ncol(Pi) != J) {
    stop("Pi must be a J x J matrix")
  }
  if (any(Pi < 0) || any(Pi > 1) || any(abs(rowSums(Pi) - 1) > 1e-6)) {
    stop("Pi must be a valid stochastic matrix (entries in [0,1], rows summing to 1)")
  }
  
  check_data(x)
  check_flag(EM, "EM")
  check_par_list(obspar, entry$params, J, "obspar", obsdist)
  check_obs_support(x, entry, obspar, J, obsdist)
  
  # Validate obspar against the registered distribution's parameters
  missing_par <- setdiff(names(entry$params), names(obspar))
  if (length(missing_par) > 0) {
    stop("obspar is missing required parameter(s): ", paste(missing_par, collapse = ", "))
  }
  for (pname in names(entry$params)) {
    if (length(obspar[[pname]]) != J) {
      stop(sprintf("obspar$%s must have length J (%d), got length %d",
                   pname, J, length(obspar[[pname]])))
    }
  }
  
  if (EM == TRUE) {
    # EM algorithm approach via HSMM definition with geometric dwelltimes
    
    # Extract self-transition probabilities from Pi
    self_probs <- diag(Pi)
    
    # Create off-diagonal transition matrix for HSMM
    Pi_hsmm <- Pi
    diag(Pi_hsmm) <- 0
    
    # Normalize rows to create proper transition matrix
    row_sums <- rowSums(Pi_hsmm)
    for (i in 1:J) {
      if (row_sums[i] > 0) {
        Pi_hsmm[i, ] <- Pi_hsmm[i, ] / row_sums[i]
      } else {
        # If row sum is 0, create uniform distribution over other states
        Pi_hsmm[i, -i] <- 1 / (J - 1)
      }
    }
    
    # Convert self-transition probabilities to geometric dwell parameters
    dwellpar <- list()
    dwellpar$prob <- numeric(J)
    dwellpar$shift <- rep(1, J)
    
    for (j in 1:J) {
      # Geometric parameter: probability of leaving state
      p_geom <- 1 - self_probs[j]
      # Constrain to reasonable bounds to avoid numerical issues
      p_geom <- max(min(p_geom, 0.99), 0.01)
      dwellpar$prob[j] <- p_geom
    }
    
    # Fit HSMM with geometric dwell times
    HMM <- findmleHSMM(
      x = x,
      J = J,  # Maximum dwell time
      obsdist = obsdist,
      dwelldist = "geom",
      obspar = obspar,
      dwellpar = dwellpar,
      Pi = Pi_hsmm,
      shift = FALSE,
      verbose = verbose,
      seed = seed,  # Pass seed to findmleHSMM
      ...
    )
    
    # Extract observation parameters from HSMM results
    estimate <- HMM$observationparameters[names(entry$params)]
    
    # Reconstruct HMM transition matrix from HSMM results
    Pi_result <- HMM$Pi
    geom_probs <- HMM$dwellparameters$prob
    
    # Convert geometric probabilities back to self-transition probabilities
    self_trans <- 1 - geom_probs
    
    for (j in 1:J) {
      # Scale off-diagonal elements by probability of leaving state
      Pi_result[j, ] <- Pi_result[j, ] * (1 - self_trans[j])
      # Set diagonal element to self-transition probability
      Pi_result[j, j] <- self_trans[j]
    }
    
    estimate$Pi <- Pi_result
    estimate$delta <- HMM$delta
    
    # Extract final log-likelihood
    loglik <- HMM$loglikelihoods[length(HMM$loglikelihoods)]
    
    # Extract Information Criterion
    AIC <- HMM$AIC
    BIC <- HMM$BIC
    
  } else if (EM == FALSE) {
    # Direct numerical optimization approach
    
    # Convert initial parameters to working parameters for unconstrained optimizer
    wparams <- params.n2w(J = J , obsdist = obsdist, Pi=Pi, obspar = obspar)
    
    # Minimize negative log-likelihood using nlm
    # nlm probes extreme parameter values during line searches and warns each
    # time the likelihood is infinite there; that message is expected and muffled
    minimise <- withCallingHandlers(
      nlm(negloglikHMM, wparams, x = x, J = J, obsdist = obsdist, hessian = TRUE),
      warning = function(w) {
        if (grepl("NA/Inf replaced by maximum positive value|NA/NaN replaced by maximum positive value", conditionMessage(w))) {
          invokeRestart("muffleWarning")
        }
      }
    )
    
    # Convert optimized parameters back to natural scale
    estimate <- params.w2n(J, minimise$estimate, obsdist = obsdist)
    minnegloglik <- minimise$minimum
    
    # Calculate number of parameters and AIC
    n_obs_params <- length(entry$params)
    p <- J * (J - 1) + J * n_obs_params
    AIC <- 2 * (minnegloglik + p)
    BIC <- (p*log(length(x))) + (2 * minnegloglik)
    loglik <- -minnegloglik
  }
  
  result <- list(
    estimate = estimate,
    loglik = loglik,
    AIC = AIC,
    BIC = BIC,
    obsdist = obsdist,
    J = J,
    n = length(x),
    EM = EM,
    call = mc
  )
  class(result) <- "HMMHSMM_HMM"
  return(result)
}