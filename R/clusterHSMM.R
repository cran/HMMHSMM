clusterHSMM <- function(J, x, obsdist, dwelldist, min_consecutive = 2,
                        shift = FALSE, seed = NULL) {
  
  # Set seed if provided for reproducibility
  if (!is.null(seed)) {
    set.seed(seed)
  }
  
  # Input validation: ensure sufficient distinct data points for clustering
  if (length(unique(x)) < J) {
    stop("Number of distinct data points must be greater than or ",
         "equal to number of clusters")
  }
  
  obs_entry <- get_obsdist(obsdist)
  dwell_entry <- get_dwelldist(dwelldist)
  
  # --- Step 1-2: observation clustering + parameter initialisation ---
  clustering <- kmeans(x, centers = J)
  
  init_list <- lapply(
    seq_len(J),
    function(j) obs_entry$init_fun(x[clustering$cluster == j])
  )
  
  # Order clusters for identifiability, using the first registered
  # observation parameter as the sort key
  sort_param <- names(obs_entry$params)[1]
  ordering <- order(vapply(init_list, function(p) p[[sort_param]], numeric(1)))
  init_list <- init_list[ordering]
  
  obspar <- lapply(names(obs_entry$params), function(pname) {
    vapply(init_list, function(p) p[[pname]], numeric(1))
  })
  names(obspar) <- names(obs_entry$params)
  
  # Map original kmeans cluster labels to the new ordered state labels,
  # so the state sequence used for dwell-time extraction below is
  # consistent with the ordered obspar
  original_to_ordered <- integer(J)
  original_to_ordered[ordering] <- seq_len(J)
  state_seq <- original_to_ordered[clustering$cluster]
  
  # --- Step 3: extract dwell times from the ordered state sequence ---
  # (distribution-agnostic: buffers brief, possibly noisy state flips of
  # length < min_consecutive rather than treating them as real transitions)
  dwelltimes <- vector("list", J)
  current_state <- state_seq[1]
  current_duration <- 1
  buffer <- numeric(0)
  
  for (i in 2:length(x)) {
    if (state_seq[i] == current_state) {
      current_duration <- current_duration + length(buffer) + 1
      buffer <- numeric(0)
    } else if (length(buffer) == 0) {
      buffer <- state_seq[i]
    } else if (state_seq[i] == buffer[length(buffer)]) {
      buffer <- c(buffer, state_seq[i])
      if (length(buffer) >= min_consecutive) {
        dwelltimes[[current_state]] <- c(dwelltimes[[current_state]], current_duration)
        current_state <- state_seq[i]
        current_duration <- length(buffer)
        buffer <- numeric(0)
      }
    } else {
      current_duration <- current_duration + length(buffer)
      buffer <- state_seq[i]
    }
  }
  
  current_duration <- current_duration + length(buffer)
  dwelltimes[[current_state]] <- c(dwelltimes[[current_state]], current_duration)
  dwelltimes2 <- unlist(dwelltimes[1:J])
  
  # --- Step 4: dwell-time parameter initialisation via the registry ---
  # each dwell init_fun handles its own outlier removal and shift logic
  dwellpar_list <- vector("list", J)
  for (j in seq_len(J)) {
    if (length(dwelltimes[[j]]) > 0) {
      dwellpar_list[[j]] <- dwell_entry$init_fun(dwelltimes[[j]], shift)
    }
  }
  
  dwell_param_names <- c(names(dwell_entry$params), "shift")
  dwellpar <- lapply(dwell_param_names, function(pname) {
    vapply(seq_len(J), function(j) {
      if (!is.null(dwellpar_list[[j]])) dwellpar_list[[j]][[pname]] else 0
    }, numeric(1))
  })
  names(dwellpar) <- dwell_param_names
  
  # --- Step 5: remaining HSMM parameters ---
  delta <- rep(1 / J, J)
  
  Pi <- matrix(1 / J, J, J)
  diag(Pi) <- 0
  Pi <- Pi / apply(Pi, 1, sum)
  
  list(
    obspar = obspar,
    dwellpar = dwellpar,
    Pi = Pi,
    delta = delta,
    durations = dwelltimes2
  )
}