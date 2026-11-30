confintHMM <- function(x, HMM, obsdist, level = 0.95, B = 100, EM = FALSE, verbose = TRUE, seed = NULL,
                       num.workers = NULL, ...) {
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  # Ensure .Random.seed exists even if this is the first RNG call in the session
  if (!exists(".Random.seed", envir = .GlobalEnv)) {
    invisible(runif(1))
  }
  
  # Check the model supplied is of HMM class
  check_HMM_object(HMM)
  check_data(x)
  # Confidence level and bootstrap replicate count
  check_level(level)
  check_positive_integer(B, "B")
  
  # Infer the number of workers only if the user did not specify one
  if (is.null(num.workers)) {
    # Caution: all available cores on platform
    num.cores <- parallelly::availableCores()
    # Manager requires one core
    num.workers <- max(1, num.cores - 1)
  }
  
  # Extract model parameters
  n <- length(x)
  J <- length(HMM$estimate$delta)
  Pi <- HMM$estimate$Pi
  delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  obspar <- HMM$estimate[names(get_obsdist(obsdist)$params)]
  obs_names <- names(unlist(obspar))
  
  # Pre-capture RNG states for exact reproducibility with sequential version
  if (verbose) message("Capturing RNG states for reproducibility...")
  rng_states <- vector("list", B)
  for (b in 1:B) {
    rng_states[[b]] <- .Random.seed
    invisible(generateHMM(n = n, J = J, obsdist = obsdist, obspar = obspar, Pi = Pi))
  }
  
  # Reset to original seed to start fresh
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Capture the registry entry here, in the main session, so each parallel
  # worker (a separate R process with its own fresh registry) can
  # re-register a user-defined distribution before generateHMM() and
  # findmleHMM() look it up by name
  obs_entry <- get_obsdist(obsdist)
  
  # Define the worker function for a single bootstrap iteration
  fit_one_bootstrap <- function(b, rng_state, n, J, obsdist, obspar, Pi, EM, verbose,
                                obs_entry, ...) {
    # Built-in distributions are always present, so this only does anything
    # for a custom distribution registered in the calling session
    if (!obsdist %in% list_obsdists()) {
      register_obsdist(obsdist, params = obs_entry$params, dfun = obs_entry$dfun,
                       rfun = obs_entry$rfun, init_fun = obs_entry$init_fun,
                       restart_sampler = obs_entry$restart_sampler,
                       reest_fun = obs_entry$reest_fun, pfun = obs_entry$pfun)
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
        # Generate bootstrap sample using restored RNG state
        sim <- generateHMM(n = n, J = J, obsdist = obsdist, obspar = obspar, Pi = Pi)
        x_boot <- sim$x
        
        # Fit HMM to bootstrap sample
        fit <- findmleHMM(J = J, x = x_boot, obsdist = obsdist,
                          obspar = obspar, Pi = Pi, EM = EM,
                          verbose = FALSE, ...)
        
        # Validate the fit
        if (!is.null(fit) &&
            !is.null(fit$estimate) &&
            length(fit$estimate) >= 2 &&
            !is.null(fit$estimate$Pi)) {
          
          obs_params <- unlist(fit$estimate[names(get_obsdist(obsdist)$params)])
          
          # Check for finite parameter estimates
          if (all(is.finite(obs_params)) && all(is.finite(fit$estimate$Pi))) {
            local_result <- list(
              obs_params = obs_params,
              Pi = fit$estimate$Pi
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
  
  oplan <- future::plan(future::multisession, workers = num.workers)
  on.exit(future::plan(oplan), add = TRUE)
  
  # Manual RNG management makes reproducibility our responsibility rather
  # than future's, so disable its "unreliable RNG" warning specifically
  # instead of suppressing all warnings from the block
  old_opts <- options(future.rng.onMisuse = "ignore")
  on.exit(options(old_opts), add = TRUE)
  
  all_results <- future.apply::future_lapply(
    1:B,
    function(b) {
      fit_one_bootstrap(b, rng_states[[b]], n, J, obsdist, obspar, Pi, EM, verbose,
                        obs_entry = obs_entry, ...)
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
  
  # Extract observation parameters and transition matrices
  obs_boot <- t(sapply(valid_results, function(r) r$obs_params))
  colnames(obs_boot) <- obs_names
  
  Pi_boot <- array(NA, dim = c(successful_iter, J, J))
  for (i in 1:successful_iter) {
    Pi_boot[i, , ] <- valid_results[[i]]$Pi
  }
  
  # Compute confidence intervals using bootstrap quantiles
  alpha <- 1 - level
  
  # Observation parameter confidence intervals
  obs_ci <- t(apply(obs_boot, 2, quantile, probs = c(alpha / 2, 1 - alpha / 2)))
  colnames(obs_ci) <- c("Lower", "Upper")
  
  # Transition matrix confidence intervals
  Pi_lower <- matrix(NA, J, J)
  Pi_upper <- matrix(NA, J, J)
  for (j in 1:J) {
    for (k in 1:J) {
      Pi_vals <- Pi_boot[, j, k]
      Pi_lower[j, k] <- quantile(Pi_vals, probs = alpha / 2)
      Pi_upper[j, k] <- quantile(Pi_vals, probs = 1 - alpha / 2)
    }
  }
  
  # Format output for observation parameters
  obspar_CI <- data.frame(
    Parameter = colnames(obs_boot),
    Estimate = as.numeric(unlist(obspar)),
    Lower = obs_ci[, 1],
    Upper = obs_ci[, 2],
    row.names = NULL
  )
  
  # Return confidence intervals
  return(list(
    obspar_CI = obspar_CI,
    Pi_CI = list(
      Estimate = Pi,
      Lower = Pi_lower,
      Upper = Pi_upper
    ),
    bootstrap_samples = list(
      obspar = obs_boot,
      Pi = Pi_boot,
      n_successful = successful_iter,
      n_attempts = B
    )
  ))
}