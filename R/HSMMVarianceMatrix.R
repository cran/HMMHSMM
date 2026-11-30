NumericalHessianHSMM <- function(x, M = NA, obsdist, dwelldist, HSMM, h = 1e-5, method = "central", verbose = TRUE) {
  # Extract model parameters from fitted HSMM object
  obspar <- HSMM$observationparameters
  dwellpar <- HSMM$dwellparameters
  Pi <- HSMM$Pi
  delta <- HSMM$delta
  J <- length(delta)
  
  # Set default maximum dwell time if not specified
  if (is.na(M)) M <- min(length(x), 1000)
  
  # Transform parameters to unconstrained space for numerical stability
  param_vector <- createParamVector(obspar, dwellpar, obsdist, dwelldist, J)
  n_params <- length(param_vector)
  
  if (verbose) message("Computing numerical Hessian with ", n_params, " parameters...")
  
  # Define log-likelihood function for optimization
  loglik_function <- function(params) {
    tryCatch({
      # Reconstruct parameter lists from vector
      param_lists <- reconstructParams(params, obspar, dwellpar, obsdist, dwelldist, J)
      
      # Compute log-likelihood using forward-backward algorithm
      loglik <- computeLogLikHSMM(x, J, M, obsdist, dwelldist,
                                  param_lists$obspar, param_lists$dwellpar, Pi, delta)
      
      # Return finite log-likelihood or penalty value
      if (is.finite(loglik)) return(loglik) else return(-1e10)
    }, error = function(e) {
      return(-1e10) # Return penalty for parameter combinations causing errors
    })
  }
  
  # Compute Hessian using specified finite difference method
  if (method == "central") {
    hessian <- computeCentralDifferenceHessian(loglik_function, param_vector, h, verbose)
  } else {
    hessian <- computeForwardDifferenceHessian(loglik_function, param_vector, h, verbose)
  }
  
  # Add parameter names for interpretability
  param_names <- createParamNames(obspar, dwellpar, obsdist, dwelldist, J)
  rownames(hessian) <- param_names
  colnames(hessian) <- param_names
  
  if (verbose) message("Hessian computation complete.")
  
  # Return negative Hessian (for minimization context)
  return(-hessian)
}

createParamVector <- function(obspar, dwellpar, obsdist, dwelldist, J) {
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  obs_w <- unlist(lapply(names(obs_entry$params), function(p) {
    vapply(obspar[[p]], function(v) transform_to_w(v, obs_entry$params[[p]]), numeric(1))
  }))
  dwell_w <- unlist(lapply(names(dwell_entry$params), function(p) {
    vapply(dwellpar[[p]], function(v) transform_to_w(v, dwell_entry$params[[p]]), numeric(1))
  }))
  
  c(obs_w, dwell_w)
}

createParamNames <- function(obspar, dwellpar, obsdist, dwelldist, J) {
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  obs_names <- unlist(lapply(names(obs_entry$params), function(p) {
    prefix <- switch(obs_entry$params[[p]],
                     log = paste0("log_", p),
                     logit = paste0("logit_", p),
                     identity = p)
    paste0(prefix, "_", 1:J)
  }))
  dwell_names <- unlist(lapply(names(dwell_entry$params), function(p) {
    prefix <- switch(dwell_entry$params[[p]],
                     log = paste0("dwell_log_", p),
                     logit = paste0("dwell_logit_", p),
                     identity = paste0("dwell_", p))
    paste0(prefix, "_", 1:J)
  }))
  
  c(obs_names, dwell_names)
}

reconstructParams <- function(params, obspar_template, dwellpar_template, obsdist, dwelldist, J) {
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  idx <- 1
  new_obspar <- obspar_template
  for (p in names(obs_entry$params)) {
    new_obspar[[p]] <- vapply(params[idx:(idx + J - 1)],
                              function(w) transform_to_n(w, obs_entry$params[[p]]), numeric(1))
    idx <- idx + J
  }
  
  new_dwellpar <- dwellpar_template
  for (p in names(dwell_entry$params)) {
    new_dwellpar[[p]] <- vapply(params[idx:(idx + J - 1)],
                                function(w) transform_to_n(w, dwell_entry$params[[p]]), numeric(1))
    idx <- idx + J
  }
  
  return(list(obspar = new_obspar, dwellpar = new_dwellpar))
}

computeLogLikHSMM <- function(x, J, M, obsdist, dwelldist, obspar, dwellpar, Pi, delta) {
  # Compute dwell time probabilities and survival functions
  dwell <- dwellprobs(M, J, dwelldist, dwellpar)
  dwellprobs_mat <- dwell$dwellprobs
  surv <- dwell$surv
  
  # Compute observation probabilities
  obsprobs_mat <- obsprobs(x, J, obsdist, obspar)
  
  tau <- length(x)
  
  # Call compiled forward-backward algorithm
  forback <- backwards(
    transProb = as.matrix(Pi),
    initDist = as.numeric(delta),
    obsProb = as.matrix(obsprobs_mat),
    durProb = as.matrix(dwellprobs_mat),
    survProb = as.matrix(surv),
    seqLen = as.integer(tau),
    numStates = as.integer(J),
    maxDur = as.integer(rep(M, J)),
    backwardProb = matrix(0, nrow = tau, ncol = J),
    normConst = numeric(tau),
    eta = numeric(M * J),
    forwardVars = matrix(0, nrow = tau, ncol = J),
    stateProb = numeric(J * tau),
    xi = matrix(0, nrow = tau, ncol = J),
    totalLen = as.integer(tau),
    backwardVars = matrix(0, nrow = tau, ncol = J)
  )
  
  # Return sum of log normalization constants
  return(sum(log(forback$normConst)))
}

computeCentralDifferenceHessian <- function(func, params, h, verbose = TRUE) {
  n <- length(params)
  hessian <- matrix(0, n, n)
  
  # Compute upper triangle of Hessian (symmetric matrix)
  for (i in 1:n) {
    for (j in 1:n) {
      if (i <= j) {
        # Create parameter vectors for central difference approximation
        params_pp <- params_pm <- params_mp <- params_mm <- params
        
        # Four-point stencil for mixed partial derivatives
        params_pp[i] <- params_pp[i] + h
        params_pp[j] <- params_pp[j] + h
        
        params_pm[i] <- params_pm[i] + h
        params_pm[j] <- params_pm[j] - h
        
        params_mp[i] <- params_mp[i] - h
        params_mp[j] <- params_mp[j] + h
        
        params_mm[i] <- params_mm[i] - h
        params_mm[j] <- params_mm[j] - h
        
        # Evaluate function at four points
        f_pp <- func(params_pp)
        f_pm <- func(params_pm)
        f_mp <- func(params_mp)
        f_mm <- func(params_mm)
        
        # Central difference approximation for second mixed partial
        hessian[i, j] <- (f_pp - f_pm - f_mp + f_mm) / (4 * h^2)
        hessian[j, i] <- hessian[i, j] # Exploit symmetry
      }
    }
    
    # Progress indicator for long computations
    if (verbose && i %% max(1, n %/% 10) == 0) {
      message("Hessian progress: ", round(100 * i / n, 1), "%")
    }
  }
  
  return(hessian)
}

computeForwardDifferenceHessian <- function(func, params, h, verbose = TRUE) {
  n <- length(params)
  hessian <- matrix(0, n, n)
  
  # Evaluate function at base point
  f0 <- func(params)
  
  # Compute gradient using forward differences
  grad <- numeric(n)
  for (i in 1:n) {
    params_h <- params
    params_h[i] <- params_h[i] + h
    grad[i] <- (func(params_h) - f0) / h
  }
  
  # Compute Hessian as gradient of gradient
  for (i in 1:n) {
    params_h <- params
    params_h[i] <- params_h[i] + h
    
    # Compute gradient
    grad_h <- numeric(n)
    for (j in 1:n) {
      params_hh <- params_h
      params_hh[j] <- params_hh[j] + h
      grad_h[j] <- (func(params_hh) - func(params_h)) / h
    }
    
    # Forward difference approximation for Hessian row
    hessian[i, ] <- (grad_h - grad) / h
    
    # Progress indicator
    if (verbose && i %% max(1, n %/% 10) == 0) {
      message("Hessian progress: ", round(100 * i / n, 1), "%")
    }
  }
  
  # Symmetrize the matrix (average with transpose)
  hessian <- (hessian + t(hessian)) / 2
  
  return(hessian)
}

make_positive_definite <- function(mat, min_eigenvalue = 1e-8) {
  # Eigenvalue decomposition
  eigen_decomp <- eigen(mat)
  eigenvalues <- eigen_decomp$values
  eigenvectors <- eigen_decomp$vectors
  
  # Adjust negative or small eigenvalues
  eigenvalues[eigenvalues < min_eigenvalue] <- min_eigenvalue
  
  # Reconstruct matrix with adjusted eigenvalues
  return(eigenvectors %*% diag(eigenvalues) %*% t(eigenvectors))
}

HSMMVarianceMatrix <- function(x, HSMM, M = NA, obsdist, dwelldist, h = 1e-5, method = "central", verbose = TRUE) {
  if (verbose) message("Computing numerical Hessian for HSMM model...")
  J <- length(HSMM$delta)
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_data(x)
  # Max dwell time and finite-difference step size for the numerical Hessian
  check_na_or_positive_integer(M, "M")
  check_positive_numeric(h, "h")
  # Finite-difference scheme for the numerical Hessian
  if (!is.character(method) || length(method) != 1 || !method %in% c("central", "forward")) {
    stop("'method' must be either \"central\" or \"forward\".")
  }
  
  # Compute negative Hessian (Fisher Information Matrix)
  neg_hessian <- NumericalHessianHSMM(
    x = x,
    M = M,
    obsdist = obsdist,
    dwelldist = dwelldist,
    HSMM = HSMM,
    h = h,
    method = method,
    verbose = verbose
  )
  
  # Attempt to invert Hessian for variance-covariance matrix
  var_cov <- tryCatch({
    solve(neg_hessian)
  }, error = function(e) {
    if (verbose) message("Warning: Hessian inversion failed, using pseudo-inverse")
    ginv(neg_hessian) # Generalized inverse as fallback
  })
  
  # Ensure positive definiteness for numerical stability
  var_cov <- make_positive_definite(var_cov)
  
  return(var_cov)
}