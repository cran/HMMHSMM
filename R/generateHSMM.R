generateHSMM <- function(n, J, obsdist, dwelldist, obspar, dwellpar, Pi, delta = NULL, simtype = "nobs", shift = FALSE, seed = NULL) {
  
  # Set seed if provided
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Number of observations to simulate, and number of states
  check_positive_integer(n, "n")
  check_positive_integer(J, "J")
  if (J < 2) stop("J must be an integer strictly greater than 1")
  
  check_flag(shift, "shift")
  check_transition_matrix(Pi, J, zero_diagonal = TRUE)
  check_delta(delta, J)
  check_par_list(obspar, get_obsdist(obsdist)$params, J, "obspar", obsdist)
  check_par_list(dwellpar, get_dwelldist(dwelldist)$params, J, "dwellpar", dwelldist)
  if (isTRUE(shift)) {
    if (is.null(dwellpar$shift)) stop("dwellpar must include 'shift' when shift = TRUE.")
    check_shift_par(dwellpar$shift, J)
  }
  
  # Calculate stationary distribution if initial probabilities not provided
  if (is.null(delta)) {
    delta <- solve(t(diag(J) - Pi + 1), rep(1, J))
  }
  
  # Validate simulation type
  if (!(simtype %in% c("nseq", "nobs"))) {
    stop("simtype must be either 'nseq' or 'nobs'")
  }
  
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  # Check all required parameters are supplied
  missing_obs <- setdiff(names(obs_entry$params), names(obspar))
  if (length(missing_obs) > 0) {
    stop("Please supply '", paste(missing_obs, collapse = "', '"), "' for observation parameters")
  }
  missing_dwell <- setdiff(names(dwell_entry$params), names(dwellpar))
  if (length(missing_dwell) > 0) {
    stop("Please supply '", paste(missing_dwell, collapse = "', '"), "' for dwell parameters")
  }
  
  # Set default shift parameters if not using provided shifts
  if (!shift) {
    if (is.null(dwellpar$shift)) {
      dwellpar$shift <- rep(1, J)
    }
  }
  
  # Generate state sequence using transition probabilities
  simulate_states <- function(delta, Pi, n) {
    states <- numeric(n)
    states[1] <- sample(1:length(delta), 1, prob = delta)
    for (t in 2:n) {
      states[t] <- sample(1:ncol(Pi), 1, prob = Pi[states[t - 1], ])
    }
    return(states)
  }
  
  # Generate dwell times for a vector of states, via the registered
  # dwelldist's rfun (already includes the shift internally)
  generate_dwells <- function(states) {
    if (any(states < 1 | states > J)) {
      stop(paste0("State index out of bounds: expected between 1 and ", J))
    }
    
    par_by_state <- lapply(dwellpar, function(p) p[states])
    vals <- floor(dwell_entry$rfun(length(states), par_by_state))
    
    if (any(is.na(vals)) || any(!is.finite(vals)) || any(vals < 1)) {
      stop("Invalid dwell time(s) generated")
    }
    
    return(vals)
  }
  
  # Generate initial state sequence based on simulation type
  if (simtype == "nseq") {
    # Generate exactly n state transitions
    s0 <- simulate_states(delta, Pi, n)
  } else {
    # Generate enough states to reach n observations
    total_length <- 0
    s0 <- numeric(0)
    while (total_length < n) {
      new_seq <- simulate_states(delta, Pi, ceiling(n / 5))
      u_temp <- generate_dwells(new_seq)
      s0 <- c(s0, new_seq)
      total_length <- total_length + sum(u_temp)
    }
  }
  
  # Generate dwell times for state sequence
  u <- generate_dwells(s0)
  
  # Expand states according to their dwell times
  s1 <- rep(s0, u)
  
  # Adjust sequence length for observation-based simulation
  if (simtype == "nobs") {
    if (length(s1) > n) {
      s1 <- s1[1:n]
    } else if (length(s1) < n) {
      while (length(s1) < n) {
        extra_states <- simulate_states(delta, Pi, max(10, ceiling((n - length(s1)) / 3)))
        extra_u <- generate_dwells(extra_states)
        s1 <- c(s1, rep(extra_states, extra_u))
      }
      s1 <- s1[1:n]
    }
  }
  
  # Generate observations via the registered obsdist's rfun, using each
  # observation's own state to index into the parameter vectors
  par_by_obs <- lapply(obspar, function(p) p[s1])
  x <- obs_entry$rfun(length(s1), par_by_obs)
  
  # Return results
  result <- list(
    states = s1,
    x = x,
    N = length(x)
  )
  return(result)
}