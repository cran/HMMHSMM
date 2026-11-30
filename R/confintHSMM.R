confintHSMM <- function(x, HSMM, obsdist, dwelldist, level = 0.95, B = 100, M = NA,
                        shift = FALSE, maxiter = 100, tol = 1e-5, verbose = TRUE, seed = NULL,
                        num.workers = NULL) {
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Ensure .Random.seed exists even if this is the first RNG call in the session
  if (!exists(".Random.seed", envir = .GlobalEnv)) {
    invisible(runif(1))
  }
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_flag(shift, "shift")
  check_data(x)
  # Confidence level, bootstrap replicate count, max dwell time, and EM settings
  check_level(level)
  check_positive_integer(B, "B")
  check_na_or_positive_integer(M, "M")
  check_positive_integer(maxiter, "maxiter")
  check_positive_numeric(tol, "tol")
  
  # Validate distributions immediately, rather than letting every bootstrap
  # attempt fail silently on a typo
  get_obsdist(obsdist)
  get_dwelldist(dwelldist)
  
  # Infer the number of workers only if the user did not specify one
  if (is.null(num.workers)) {
    # Caution: all available cores on this platform
    num.cores <- parallelly::availableCores()
    # Manager requires one core
    num.workers <- max(1, num.cores - 1)
  }
  
  # Extract model dimensions and parameters
  n <- length(x)
  J <- nrow(HSMM$Pi)
  Pi <- HSMM$Pi
  obspar <- HSMM$observationparameters
  dwellpar <- HSMM$dwellparameters
  
  # Get parameter names for labeling bootstrap results
  obs_names <- names(unlist(obspar))
  dwell_names <- names(unlist(dwellpar))
  
  # Pre-capture RNG states for exact reproducibility with sequential version
  if (verbose) message("Capturing RNG states for reproducibility...")
  rng_states <- vector("list", B)
  for (b in 1:B) {
    rng_states[[b]] <- .Random.seed
    # Deep copy transition matrix to avoid modification
    Pi2 <- unserialize(serialize(Pi, NULL))
    invisible(generateHSMM(
      n = n, J = J, obsdist = obsdist, dwelldist = dwelldist,
      obspar = obspar, dwellpar = dwellpar, Pi = Pi2, shift = shift
    ))
  }
  
  # Reset to original seed to start fresh
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Capture the registry entries here, in the main session, so each parallel
  # worker (a separate R process with its own fresh registry) can
  # re-register a user-defined distribution before generateHSMM() and
  # findmleHSMM() look it up by name
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  # Define the worker function for a single bootstrap iteration
  fit_one_bootstrap <- function(b, rng_state, n, J, M, obsdist, dwelldist, obspar,
                                dwellpar, Pi, shift, maxiter, tol, verbose,
                                obs_entry, dwell_entry) {
    # Built-in distributions are always present, so these only do anything
    # for a custom distribution registered in the calling session
    if (!obsdist %in% list_obsdists()) {
      register_obsdist(obsdist, params = obs_entry$params, dfun = obs_entry$dfun,
                       rfun = obs_entry$rfun, init_fun = obs_entry$init_fun,
                       restart_sampler = obs_entry$restart_sampler,
                       reest_fun = obs_entry$reest_fun, pfun = obs_entry$pfun)
    }
    if (!dwelldist %in% list_dwelldists()) {
      register_dwelldist(dwelldist, params = dwell_entry$params, dfun = dwell_entry$dfun,
                         rfun = dwell_entry$rfun, init_fun = dwell_entry$init_fun,
                         reest_fun = dwell_entry$reest_fun,
                         survivor_fun = dwell_entry$survivor_fun)
    }
    
    # Restore the exact RNG state for this iteration
    .Random.seed <<- rng_state
    
    success <- FALSE
    local_result <- NULL
    max_attempts <- 100
    attempt_count <- 0
    
    while (!success && attempt_count < max_attempts) {
      attempt_count <- attempt_count + 1
      
      # A failed attempt leaves the RNG at the state the next replicate starts
      # from, so a plain retry would redraw that replicate's sample. Retries
      # are therefore re-seeded from this replicate's own state.
      if (attempt_count > 1) {
        set.seed(as.integer((sum(as.numeric(rng_state[3:12]) %% 1e6) +
                               7919 * (b + attempt_count)) %% 2147483000))
      }
      
      tryCatch({
        # Deep copy transition matrix to avoid modification
        Pi2 <- unserialize(serialize(Pi, NULL))
        
        # Generate bootstrap sample using restored RNG state
        sim <- generateHSMM(
          n = n, J = J, obsdist = obsdist, dwelldist = dwelldist,
          obspar = obspar, dwellpar = dwellpar, Pi = Pi2, shift = shift
        )
        x_boot <- sim$x
        
        # Deep copy transition matrix again for fitting
        Pi2 <- unserialize(serialize(Pi, NULL))
        
        # Fit HSMM to bootstrap sample
        fit <- findmleHSMM(
          x = x_boot, J = J, M = M, obsdist = obsdist, dwelldist = dwelldist,
          obspar = obspar, dwellpar = dwellpar, Pi = Pi2,
          maxiter = maxiter, tol = tol, shift = shift, verbose = FALSE
        )
        
        # Validate the fit
        if (!is.null(fit) &&
            !is.null(fit$observationparameters) &&
            !is.null(fit$dwellparameters) &&
            !is.null(fit$Pi)) {
          
          obs_params <- unlist(fit$observationparameters)
          dwell_params <- unlist(fit$dwellparameters)
          
          # Check for finite parameter estimates
          if (all(is.finite(obs_params)) &&
              all(is.finite(dwell_params)) &&
              all(is.finite(fit$Pi))) {
            local_result <- list(
              obs_params = obs_params,
              dwell_params = dwell_params,
              Pi = fit$Pi
            )
            success <- TRUE
          }
        }
      }, error = function(e) {
        if (verbose) message(sprintf("Bootstrap %d: Attempt %d failed", b, attempt_count))
      })
    }
    
    return(local_result)
  }
  
  # Parallel execution with manual RNG state management
  if (verbose) message("Running bootstrap iterations in parallel...")
  
  oplan <- suppressWarnings(future::plan(future::multisession, workers = num.workers))
  on.exit(suppressWarnings(future::plan(oplan)), add = TRUE)
  
  # Manual RNG management makes reproducibility our responsibility rather
  # than future's, so disable its "unreliable RNG" warning specifically
  # instead of suppressing all warnings from the block
  old_opts <- options(future.rng.onMisuse = "ignore")
  on.exit(options(old_opts), add = TRUE)
  
  all_results <- future.apply::future_lapply(
    1:B,
    function(b) {
      fit_one_bootstrap(b, rng_states[[b]], n, J, M, obsdist, dwelldist,
                        obspar, dwellpar, Pi, shift, maxiter, tol, verbose,
                        obs_entry, dwell_entry)
    },
    future.seed = NULL
  )
  
  # Post-process to extract valid bootstrap samples
  valid_results <- Filter(Negate(is.null), all_results)
  
  successful_iter <- length(valid_results)
  
  if (successful_iter == 0) {
    stop("All bootstrap iterations failed to converge.")
  }
  
  if (successful_iter < B) {
    warning(sprintf("Only obtained %d valid bootstrap replicates out of %d requested.",
                    successful_iter, B))
  }
  
  if (verbose) {
    message(sprintf("Bootstrap completed: %d / %d successful replicates",
                    successful_iter, B))
  }
  
  # Extract observation parameters, dwell parameters, and transition matrices
  obs_boot <- t(sapply(valid_results, function(r) r$obs_params))
  colnames(obs_boot) <- obs_names
  
  dwell_boot <- t(sapply(valid_results, function(r) r$dwell_params))
  colnames(dwell_boot) <- dwell_names
  
  Pi_boot <- array(NA, dim = c(successful_iter, J, J))
  for (i in 1:successful_iter) {
    Pi_boot[i, , ] <- valid_results[[i]]$Pi
  }
  
  # Compute confidence intervals using bootstrap quantiles
  alpha <- 1 - level
  
  # Observation parameter confidence intervals
  obs_ci <- t(apply(obs_boot, 2, quantile, probs = c(alpha / 2, 1 - alpha / 2)))
  colnames(obs_ci) <- c("Lower", "Upper")
  
  # Dwell parameter confidence intervals
  dwell_ci <- t(apply(dwell_boot, 2, quantile, probs = c(alpha / 2, 1 - alpha / 2)))
  colnames(dwell_ci) <- c("Lower", "Upper")
  
  # Transition matrix confidence intervals (element-wise)
  Pi_lower <- matrix(NA, J, J)
  Pi_upper <- matrix(NA, J, J)
  for (j in 1:J) {
    for (k in 1:J) {
      Pi_vals <- Pi_boot[, j, k]
      Pi_lower[j, k] <- quantile(Pi_vals, probs = alpha / 2)
      Pi_upper[j, k] <- quantile(Pi_vals, probs = 1 - alpha / 2)
    }
  }
  
  # Format output for observation and dwell parameters
  obspar_CI <- data.frame(
    Parameter = colnames(obs_boot),
    Estimate = as.numeric(unlist(obspar)),
    Lower = obs_ci[, 1],
    Upper = obs_ci[, 2],
    row.names = NULL
  )
  
  dwellpar_CI <- data.frame(
    Parameter = colnames(dwell_boot),
    Estimate = as.numeric(unlist(dwellpar)),
    Lower = dwell_ci[, 1],
    Upper = dwell_ci[, 2],
    row.names = NULL
  )
  
  # Return confidence intervals
  return(list(
    obspar_CI = obspar_CI,
    dwellpar_CI = dwellpar_CI,
    Pi_CI = list(
      Estimate = Pi,
      Lower = Pi_lower,
      Upper = Pi_upper
    ),
    bootstrap_samples = list(
      obspar = obs_boot,
      dwellpar = dwell_boot,
      Pi = Pi_boot,
      n_successful = successful_iter,
      n_attempts = B
    )
  ))
}