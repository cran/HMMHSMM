findmleHSMMnostarting <- function(J, x, obsdist, dwelldist, M = NA, no.initials = 50,
                                  verbose = TRUE, seed = NULL, num.workers = NULL, shift = FALSE, ...) {
  
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Input validation
  if (!is.numeric(J) || floor(J) != J || J < 2) {
    stop("J must be an integer strictly greater than 1")
  }
  if (!is.numeric(no.initials) || floor(no.initials) != no.initials || no.initials < 1) {
    stop("no.initials must be a positive integer")
  }
  
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  check_data(x)
  if (length(unique(x)) < J) {
    stop("x has fewer distinct values (", length(unique(x)), ") than states (J = ", J,
         "); starting values cannot be found automatically, use findmleHSMM() with starting values.")
  }
  check_flag(shift, "shift")
  check_na_or_positive_integer(M, "M")
  
  # Infer the number of workers only if the user did not specify one
  if (is.null(num.workers)) {
    # Caution: all the cores on this platform
    num.cores <- parallelly::availableCores()
    # Manager requires one core
    num.workers <- max(1, num.cores - 1)
  }
  
  n <- length(x)
  
  # For distributions with a registered restart_sampler (currently gev):
  # build the bootstrap pool once, up front, rather than clustering
  if (!is.null(obs_entry$restart_sampler)) {
    draw_obs <- obs_entry$restart_sampler(x, J)
  }
  
  # Helper function to generate new parameters for each attempt
  generate_new_parameters <- function() {
    start <- list(obspar = list(), dwellpar = list())
    
    if (is.null(obs_entry$restart_sampler)) {
      # Clustering-based initialisation: derives both obspar and dwellpar
      # together from the same state segmentation of x
      room <- rpois(1, 3)  # Random minimum consecutive observations
      cluster_result <- tryCatch({
        clusterHSMM(J, x, obsdist, dwelldist, min_consecutive = room, shift = shift, seed = seed)
      }, error = function(e) {
        if (verbose) message(paste("clusterHSMM error:", e$message))
        NULL
      })
      
      if (is.null(cluster_result) || any(sapply(cluster_result, function(param_list) any(is.na(param_list))))) {
        return(NULL)
      }
      
      start <- cluster_result
    } else {
      # Bootstrap-sampled obspar (e.g. gev)
      start$obspar <- draw_obs(J)
      
      per_state_dwellpar <- lapply(seq_len(J), function(j) {
        synthetic_durations <- rpois(200, sample(5:20, 1)) + 1
        dwell_entry$init_fun(synthetic_durations, shift = shift)
      })
      param_names <- names(per_state_dwellpar[[1]])
      start$dwellpar <- setNames(
        lapply(param_names, function(nm) sapply(per_state_dwellpar, function(p) p[[nm]])),
        param_names
      )
    }
    
    # Generate random transition matrix (off-diagonal elements only)
    Pi <- matrix(runif(J * J, 0, 1), ncol = J)
    diag(Pi) <- 0  # No self-transitions in semi-Markov models
    Pi <- Pi / apply(Pi, 1, sum)  # Row normalize
    
    # Generate random initial distribution
    delta <- runif(J, 0, 1)
    delta <- delta / sum(delta)
    
    # Add noise to observation parameters, using each parameter's
    # registered transform type to keep it in a valid range
    if (!is.null(start$obspar)) {
      for (param_name in names(start$obspar)) {
        param_vector <- start$obspar[[param_name]]
        ttype <- obs_entry$params[[param_name]]
        for (j in seq_along(param_vector)) {
          if (abs(param_vector[j]) > 1e-10) {
            range_j <- abs(param_vector[j]) / 4
            param_vector[j] <- param_vector[j] + runif(1, -range_j, range_j)
            
            if (identical(ttype, "log") && param_vector[j] <= 0) {
              param_vector[j] <- abs(param_vector[j])
            }
            if (identical(ttype, "logit") && (param_vector[j] < 0 || param_vector[j] > 1)) {
              # keep probabilities strictly inside (0, 1)
              param_vector[j] <- max(1e-6, min(1 - 1e-6, param_vector[j]))
            }
          }
        }
        start$obspar[[param_name]] <- param_vector
      }
    }
    
    # Add noise to dwell-time parameters (shift is left untouched --
    # it's estimated separately via discrete search in the EM M-step,
    # not perturbed here)
    if (!is.null(start$dwellpar)) {
      for (param_name in names(start$dwellpar)) {
        if (identical(param_name, "shift")) next
        param_vector <- start$dwellpar[[param_name]]
        ttype <- dwell_entry$params[[param_name]]
        for (j in seq_along(param_vector)) {
          if (abs(param_vector[j]) > 1e-10) {
            range_j <- abs(param_vector[j]) / 4
            param_vector[j] <- param_vector[j] + runif(1, -range_j, range_j)
            
            if (identical(ttype, "log") && param_vector[j] <= 0) {
              param_vector[j] <- abs(param_vector[j])
            }
            if (identical(ttype, "logit") && (param_vector[j] < 0 || param_vector[j] > 1)) {
              # keep probabilities strictly inside (0, 1)
              param_vector[j] <- max(1e-6, min(1 - 1e-6, param_vector[j]))
            }
          }
        }
        start$dwellpar[[param_name]] <- param_vector
      }
    }
    
    return(list(obspar = start$obspar, dwellpar = start$dwellpar, Pi = Pi, delta = delta))
  }
  
  # Worker function for a single iteration. obs_entry/dwell_entry are
  # passed explicitly so each multisession worker (a separate process
  # with its own fresh registry) can self-heal for a user-registered
  # custom distribution before findmleHSMM() does its own by-name lookup.
  .fit_one_iteration <- function(iter, seed, J, x, obsdist, dwelldist, verbose,
                                 gen_func, obs_entry, dwell_entry, M, ...) {
    if (!obsdist %in% list_obsdists()) {
      register_obsdist(obsdist, params = obs_entry$params, dfun = obs_entry$dfun,
                       rfun = obs_entry$rfun, init_fun = obs_entry$init_fun,
                       restart_sampler = obs_entry$restart_sampler,
                       reest_fun = obs_entry$reest_fun)
    }
    if (!dwelldist %in% list_dwelldists()) {
      register_dwelldist(dwelldist, params = dwell_entry$params, dfun = dwell_entry$dfun,
                         rfun = dwell_entry$rfun, init_fun = dwell_entry$init_fun,
                         reest_fun = dwell_entry$reest_fun)
    }
    
    # EXACT REPLICATION: Matches the original seeding logic
    if (!is.null(seed)) set.seed(seed + iter)
    
    success <- FALSE
    attempt_count <- 0
    max_attempts_per_iter <- 100
    best_local <- list(loglik = -1e300, HSMM = NULL)
    
    while (!success && attempt_count < max_attempts_per_iter) {
      attempt_count <- attempt_count + 1
      new_params <- gen_func()
      if (is.null(new_params)) next
      
      obspar <- new_params$obspar
      dwellpar <- new_params$dwellpar
      Pi <- new_params$Pi
      delta <- new_params$delta
      
      tryCatch({
        HSMM <- findmleHSMM(x = x, J = J, M = M, obsdist = obsdist, dwelldist = dwelldist,
                            obspar = obspar, dwellpar = dwellpar,
                            Pi = Pi, delta = delta, verbose = FALSE,
                            seed = seed, ...)
        current_loglik <- HSMM$loglikelihoods[length(HSMM$loglikelihoods)]
        if (current_loglik > best_local$loglik) {
          best_local$loglik <- current_loglik
          best_local$HSMM <- HSMM
        }
        success <- TRUE
      }, error = function(e){})
    }
    if (!success) warning(paste("Iteration", iter, "failed after max attempts"))
    return(best_local)
  }
  
  # Parallel execution
  oplan <- future::plan(future::multisession, workers = num.workers)
  on.exit(future::plan(oplan), add = TRUE)
  
  results <- future.apply::future_lapply(
    1:no.initials,
    .fit_one_iteration,
    seed = seed, J = J, x = x, obsdist = obsdist, dwelldist = dwelldist,
    verbose = verbose, gen_func = generate_new_parameters,
    obs_entry = obs_entry, dwell_entry = dwell_entry, M = M, shift = shift,
    future.seed = TRUE,
    ...)
  
  # Find the best HSMM among all iterations
  valid_results <- Filter(function(r) !is.null(r$HSMM), results)
  if (length(valid_results) == 0) {
    stop("All iterations failed to converge.")
  }
  logliks <- sapply(valid_results, function(r) r$loglik)
  best_HSMM <- valid_results[[which.max(logliks)]]$HSMM
  
  return(best_HSMM)
}