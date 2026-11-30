findmleHMMnostarting <- function(J, x, obsdist, no.initials = 50, EM = FALSE,
                                 verbose = TRUE, seed = NULL, num.workers = NULL, ...) {
  
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Validate input parameters
  if (!is.numeric(J) || floor(J) != J || J < 2) {
    stop("J must be an integer strictly greater than 1")
  }
  if (!is.numeric(no.initials) || floor(no.initials) != no.initials || no.initials < 1) {
    stop("no.initials must be a positive integer")
  }
  
  entry <- get_obsdist(obsdist)
  check_data(x)
  if (length(unique(x)) < J) {
    stop("x has fewer distinct values (", length(unique(x)), ") than states (J = ", J,
         "); starting values cannot be found automatically, use findmleHMM() with starting values.")
  }
  check_flag(EM, "EM")
  
  # Infer the number of workers only if the user did not specify one
  if (is.null(num.workers)) {
    # Caution: all the cores on this platform
    num.cores <- parallelly::availableCores()
    # Manager requires one core
    num.workers <- max(1, num.cores - 1)
  }
  
  # Warning for GEV distribution with direct optimization
  if (obsdist == "gev" && EM == FALSE) {
    old_warn <- getOption("warn")
    options(warn = 1)
    on.exit(options(warn = old_warn), add = TRUE)
    warning("Suggested to use the EM algorithm for the generalised extreme value distribution, this will take awhile")
  }
  
  n <- length(x)
  
  # Generate initial parameter estimates: via the distribution's
  # restart_sampler (a bootstrap-based resampler) when registered, or
  # via clustering otherwise
  if (!is.null(entry$restart_sampler)) {
    draw <- entry$restart_sampler(x, J)
    start <- list(obspar = draw(J))
  } else {
    start <- clusterHMM(J, x, obsdist, seed = seed)
  }
  
  # Helper function to generate new parameters
  generate_new_parameters <- function() {
    
    if (!is.null(entry$restart_sampler)) {
      # Fresh random draw from the bootstrap pool
      current_obspar <- draw(J)
    } else {
      current_obspar <- start$obspar
    }
    
    # Generate random transition matrix with enhanced diagonal elements
    Pi <- matrix(runif(J * J, 0, 1), ncol = J)
    diag(Pi) <- diag(Pi) + rpois(1, 6) * apply(Pi, 1, sum)
    Pi <- Pi / apply(Pi, 1, sum)
    
    # Generate random initial state distribution
    delta <- runif(J, 0, 1)
    delta <- delta / sum(delta)
    
    # Add random perturbations to initial parameter estimates, using
    # each parameter's registered transform type to keep it in a valid
    # range ("log" -> stay positive, "logit" -> stay in [0,1])
    if (!is.null(current_obspar)) {
      for (param_name in names(current_obspar)) {
        param_vector <- current_obspar[[param_name]]
        ttype <- entry$params[[param_name]]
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
        current_obspar[[param_name]] <- param_vector
      }
    }
    
    return(list(obspar = current_obspar, Pi = Pi, delta = delta))
  }
  
  # Worker function for a single iteration. entry is passed explicitly
  # (rather than relying only on future's automatic global export) so
  # each multisession worker -- a separate R process with its own fresh
  # registry -- can self-heal: a user-registered custom distribution
  # from the main session needs to be re-registered here before
  # findmleHMM() does its own by-name lookup. Built-in distributions are
  # always already present, so this is a no-op in the common case.
  fit_one_iteration <- function(iter, seed, J, x, obsdist, EM, verbose, start, gen_func, entry, ...) {
    if (!obsdist %in% list_obsdists()) {
      register_obsdist(obsdist, params = entry$params, dfun = entry$dfun,
                       rfun = entry$rfun, init_fun = entry$init_fun,
                       restart_sampler = entry$restart_sampler,
                       reest_fun = entry$reest_fun, pfun = entry$pfun)
    }
    
    # EXACT REPLICATION: Matches the original seeding logic
    if (!is.null(seed)) set.seed(seed + iter)
    
    success <- FALSE
    attempt_count <- 0
    max_attempts_per_iter <- 100
    local_best <- NULL
    
    while (!success && attempt_count < max_attempts_per_iter) {
      attempt_count <- attempt_count + 1
      
      params <- gen_func()
      
      tryCatch({
        HMM <- findmleHMM(J = J, x = x, obsdist = obsdist,
                          obspar = params$obspar, Pi = params$Pi, EM = EM,
                          verbose = FALSE, seed = seed, ...)
        
        local_best <- HMM
        success <- TRUE
      }, error = function(e) {
        if (verbose) message(sprintf("Iter %d: Attempt %d failed", iter, attempt_count))
      })
    }
    return(local_best)
  }
  
  # Parallel execution
  oplan <- future::plan(future::multisession, workers = num.workers)
  on.exit(future::plan(oplan), add = TRUE)
  
  all_results <- future.apply::future_lapply(
    1:no.initials,
    fit_one_iteration,
    seed = seed, J = J, x = x, obsdist = obsdist,
    EM = EM, verbose = verbose, start = start,
    gen_func = generate_new_parameters,
    entry = entry,
    future.seed = TRUE,
    ...
  )
  
  # Post-process to find the overall best result
  valid_results <- Filter(Negate(is.null), all_results)
  
  if (length(valid_results) == 0) {
    stop("All iterations failed to converge.")
  }
  
  logliks <- sapply(valid_results, function(h) h$loglik)
  best_HMM <- valid_results[[which.max(logliks)]]
  
  return(best_HMM)
}