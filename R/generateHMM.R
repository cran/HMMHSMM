generateHMM <- function(n, J, obsdist, obspar, Pi, delta = NULL, seed = NULL) {
  # Set seed if provided (but don't overwrite if already set at higher level)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Number of observations to simulate, and number of states
  check_positive_integer(n, "n")
  check_positive_integer(J, "J")
  if (J < 2) stop("J must be an integer strictly greater than 1")
  
  entry <- get_obsdist(obsdist)
  check_transition_matrix(Pi, J)
  check_delta(delta, J)
  check_par_list(obspar, entry$params, J, "obspar", obsdist)
  
  # Check all required parameters are supplied
  missing_par <- setdiff(names(entry$params), names(obspar))
  if (length(missing_par) > 0) {
    stop("Missing parameter(s) '", paste(missing_par, collapse = "', '"),
         "' for the ", obsdist, " distribution.")
  }
  
  # Calculate stationary distribution if initial probabilities not provided
  if (is.null(delta)) {
    delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  }
  
  # Initialize state vector and sample first state
  mvect <- 1:J
  state <- numeric(n)
  state[1] <- sample(mvect, 1, prob = delta)
  
  # Generate state sequence using transition probabilities
  for (i in 2:n) {
    state[i] <- sample(mvect, 1, prob = Pi[state[i - 1], ])
  }
  
  # Generate observations via the registered distribution's rfun, using
  # each observation's own state to index into the parameter vectors
  par_by_obs <- lapply(obspar, function(p) p[state])
  x <- entry$rfun(n, par_by_obs)
  
  return(list(x = x, state = state))
}