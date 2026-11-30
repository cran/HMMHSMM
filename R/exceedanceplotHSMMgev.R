exceedanceplotHSMMgev <- function(x, HSMM, threshold, dwelldist, M = NA,
                                  varcov = NULL, B = 10000, level = 0.95,
                                  time_structure = NULL, shift = FALSE,
                                  plot_title = "Exceedance Probabilities Over Time",
                                  save_plot = FALSE, filename = NULL,
                                  width = 12, height = 8, dpi = 300,
                                  verbose = TRUE) {
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_data(x)
  check_flag(shift, "shift")
  # Confidence level, bootstrap replicate count, exceedance threshold, and max dwell time
  check_level(level)
  check_positive_integer(B, "B")
  check_numeric_scalar(threshold, "threshold")
  check_na_or_positive_integer(M, "M")
  
  # Validate model is a fitted GEV model
  if (is.null(HSMM$observationparameters$loc) || is.null(HSMM$observationparameters$scale) ||
      is.null(HSMM$observationparameters$shape)) {
    stop("HSMM does not appear to be a fitted GEV model (missing loc/scale/shape).")
  }
  
  nk <- length(HSMM$delta)
  
  # Extract GEV parameters from HSMM structure with log transformation for scale
  gev.param <- c(
    HSMM$observationparameters$loc,
    log(HSMM$observationparameters$scale),
    HSMM$observationparameters$shape
  )
  
  # Compute or use provided variance-covariance matrix (observation parameters only)
  if (is.null(varcov)) {
    if (verbose) message("Computing numerical variance-covariance matrix...")
    gev.varc <- HSMMVarianceMatrix(
      x = x, HSMM = HSMM, M = M, obsdist = "gev", dwelldist = dwelldist, verbose=verbose
    )
    # Extract only observation parameter portion of variance-covariance matrix
    gev.varc <- gev.varc[1:(nk*length(HSMM$observationparameters)), 1:(nk*length(HSMM$observationparameters))]
  } else {
    # A user-supplied matrix from HSMMVarianceMatrix() also holds the dwell
    # parameters, so keep only the observation-parameter block
    n_obs <- nk * length(HSMM$observationparameters)
    if (!is.matrix(varcov) || nrow(varcov) != ncol(varcov) || nrow(varcov) < n_obs) {
      stop("'varcov' must be a square matrix with at least ", n_obs, " rows and columns.")
    }
    gev.varc <- varcov[1:n_obs, 1:n_obs]
  }
  
  # Decode most likely state sequence using HSMM global decoding
  vky <- globaldecodeHSMM(
    x = x, M = M, HSMM=HSMM, obsdist = "gev", dwelldist = dwelldist, shift = shift
  )
  
  if (verbose) message("Computing exceedance probabilities by state...")
  # Initialize storage for exceedance probabilities: [estimate, lower CI, upper CI] x states
  pe.wk.state <- matrix(0, 3, nk)
  
  # Compute exceedance probabilities for each state
  for (jj in 1:nk) {
    if (verbose && (jj == 1 || jj %% max(1, nk %/% 5) == 0)) {
      message(sprintf("Processing state %d / %d", jj, nk))
    }
    
    # Compute P(X <= threshold) for current state using GEV distribution
    pe.wk.state[1, jj] <- pevd(
      threshold,
      loc   = HSMM$observationparameters$loc[jj],
      scale = HSMM$observationparameters$scale[jj],
      shape = HSMM$observationparameters$shape[jj],
      type = "GEV",
      lower.tail = TRUE
    )
    
    # Bootstrap confidence intervals
    pe.wk.bt <- rep(0, B)
    for (b in 1:B) {
      if (verbose && b %% max(1, B %/% 10) == 0) {
        message(sprintf("State %d: Bootstrap sample %d / %d", jj, b, B))
      }
      
      # Generate bootstrap parameter sample from multivariate normal
      gev.param.bt <- rmnorm(n = 1, mean = gev.param, varcov = gev.varc)
      loc.bt   <- gev.param.bt[1:nk]
      scale.bt <- exp(gev.param.bt[(nk+1):(2*nk)])
      shape.bt <- gev.param.bt[(2*nk+1):(3*nk)]
      
      # Compute exceedance probability for bootstrap sample
      pe.wk.bt[b] <- pevd(
        threshold,
        loc   = loc.bt[jj],
        scale = scale.bt[jj],
        shape = shape.bt[jj],
        type = "GEV",
        lower.tail = TRUE
      )
    }
    
    # Store confidence interval bounds
    alpha <- (1 - level) / 2
    pe.wk.state[2:3, jj] <- quantile(pe.wk.bt, probs = c(alpha, 1 - alpha))
  }
  
  # Map state-specific exceedance probabilities to observation time series
  pe.wk.all <- matrix(0, 3, length(x))
  for (k in seq_along(x)) {
    pe.wk.all[, k] <- pe.wk.state[, vky[k]]
  }
  
  # Set default time structure if not provided
  if (is.null(time_structure)) {
    time_structure <- list(
      unit = "year",
      observations_per_unit = 52,
      start_point = 1
    )
  }
  time_unit <- time_structure$observations_per_unit
  
  # Aggregate weekly probabilities to annual exceedance probabilities.
  # Period boundaries are computed via cumulative floor() rather than a
  # ':' sequence over fractional values, since time_unit is often
  # non-integer (e.g. 52.18): building the index range directly from
  # fractional endpoints leaves gaps once R silently truncates the
  # non-integer indices during subsetting.
  n_periods <- floor(length(x) / time_unit)
  pe.yr.all <- matrix(0, 3, n_periods)
  
  for (j in seq_len(n_periods)) {
    start_idx <- floor((j - 1) * time_unit) + 1
    end_idx <- floor(j * time_unit)
    
    # Compute annual non-exceedance probability as product of weekly probabilities
    tem <- 1
    for (i in start_idx:end_idx) {
      tem <- tem * pe.wk.state[, vky[i]]
    }
    # Convert to annual exceedance probability. Rows 2 and 3 of tem are the lower and upper
    # non-exceedance bounds, so they swap when subtracted from 1
    pe.yr.all[, j] <- 1 - tem[c(1, 3, 2)]  # rows 2 and 3 are lower and upper non-exceedance bounds, so they swap
  }
  
  # Create enhanced time information for plotting
  time_info <- createEnhancedTimeInfo(n_periods, time_structure)
  
  # Set up plot output
  if (save_plot) {
    if (is.null(filename)) {
      stop("filename must be specified when save_plot = TRUE")
    }
    png(filename, width = width, height = height, units = "in", res = dpi)
    on.exit(dev.off(), add = TRUE)
  }
  
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE)
  
  par(mar = c(4.5, 4.5, 3, 1))
  
  # Create main exceedance probability plot with confidence intervals
  plot(time_info$labels, pe.yr.all[1, ], type = "l",
       ylim = c(min(pe.yr.all), max(pe.yr.all)),
       xlab = time_info$x_label,
       ylab = paste("Prob exceeding", threshold),
       cex.lab = 1.5, cex.axis = 1.5,
       main = plot_title, cex.main = 1.2)
  
  # Add confidence interval lines (dashed)
  lines(time_info$labels, pe.yr.all[2, ], lty = "dashed", col = "black")
  lines(time_info$labels, pe.yr.all[3, ], lty = "dashed", col = "black")
  
  if (save_plot && verbose) {
    message("Plot saved to: ", filename)
  }
  
  # Return computed results for further analysis
  invisible(list(
    exceedance_probs = pe.yr.all,
    time_info = time_info,
    decoded_states = vky,
    time_unit = time_structure$observations_per_unit,
    threshold = threshold
  ))
}