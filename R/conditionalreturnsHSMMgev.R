conditionalreturnsHSMMgev <- function(x, HSMM, dwelldist, M = NA, return_periods = c(50, 100, 200, 500),
                                      varcov = NULL, B = 10000, level = 0.95,
                                      time_structure = NULL, shift = FALSE,
                                      plot_title = "Return Levels Over Time", ylab = NULL,
                                      save_plot = FALSE, filename = NULL,
                                      width = 12, height = 8, dpi = 300,
                                      verbose = TRUE) {
  
  # Suppress scientific notation for cleaner output
  old_scipen <- options(scipen = 999)
  on.exit(options(old_scipen), add = TRUE)
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_data(x)
  check_flag(shift, "shift")
  # Confidence level, bootstrap replicate count, return periods, and max dwell time
  check_level(level)
  check_positive_integer(B, "B")
  check_positive_numeric(return_periods, "return_periods", allow_multiple = TRUE)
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
  
  # Compute or use provided variance-covariance matrix for observation parameters only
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
  
  n_periods <- length(return_periods)
  
  # Observations per year, derived from time_structure when available
  # (falls back to weekly for backward compatibility)
  npy <- if (!is.null(time_structure) && identical(time_structure$unit, "year")) {
    time_structure$observations_per_unit
  } else {
    365.25 / 7
  }
  
  # Convert return periods to exceedance probabilities
  return_probs <- 1 / (return_periods * npy)
  
  if (verbose) message("Computing return levels by state...")
  
  # Initialize storage for return levels: [estimate, lower CI, upper CI] x states
  rl_states <- list()
  for (i in 1:n_periods) {
    rl_states[[i]] <- matrix(0, 3, nk)
  }
  
  # Compute return levels for each state and return period
  for (jj in 1:nk) {
    if (verbose && (jj == 1 || jj %% max(1, nk %/% 5) == 0)) {
      message(sprintf("Processing state %d / %d", jj, nk))
    }
    
    for (rp_idx in 1:n_periods) {
      rp <- return_periods[rp_idx]
      p <- return_probs[rp_idx]
      
      # Return level for this state: the value exceeded with probability p
      rl_states[[rp_idx]][1, jj] <- qevd(p, loc = gev.param[jj], scale = exp(gev.param[nk + jj]),
                                         shape = gev.param[2 * nk + jj], type = "GEV",
                                         lower.tail = FALSE)
      
      # Bootstrap confidence intervals
      ret_levels_bt <- rep(0, B)
      for (b in 1:B) {
        if (verbose && b %% max(1, B %/% 10) == 0) {
          message(sprintf("State %d: Bootstrap sample %d / %d", jj, b, B))
        }
        
        # Generate bootstrap parameter sample from multivariate normal
        gev.param.bt <- rmnorm(n = 1, mean = gev.param, varcov = gev.varc)
        ret_levels_bt[b] <- qevd(p, loc = gev.param.bt[jj], scale = exp(gev.param.bt[nk + jj]),
                                 shape = gev.param.bt[2 * nk + jj], type = "GEV",
                                 lower.tail = FALSE)
      }
      
      # Store 95% confidence interval bounds
      alpha <- (1 - level) / 2
      rl_states[[rp_idx]][2:3, jj] <- quantile(ret_levels_bt, probs = c(alpha, 1 - alpha))
    }
  }
  
  # Map state-specific return levels to observation time series
  rl_all <- list()
  for (rp_idx in 1:n_periods) {
    rl_all[[rp_idx]] <- matrix(0, 3, length(x))
    for (k in 1:length(x)) {
      rl_all[[rp_idx]][, k] <- rl_states[[rp_idx]][, vky[k]]
    }
  }
  
  # Create time information for plotting using flexible time structure
  time_info <- createTimeInfo(length(x), time_structure)
  
  # Set up plot output device
  if (save_plot) {
    if (is.null(filename)) {
      stop("filename must be specified when save_plot = TRUE")
    }
    
    if (grepl("\\.eps$", filename)) {
      postscript(filename, paper = "special",
                 height = 2.25 * 4.5 / 1.25,
                 width = 4 * 4.5 / 1.25)
    } else if (grepl("\\.png$", filename)) {
      png(filename, width = width, height = height, units = "in", res = dpi)
    } else {
      pdf(filename, width = width, height = height)
    }
    on.exit(dev.off(), add = TRUE)
  }
  
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE)
  
  # Create 2x2 panel layout for up to 4 return periods
  par(mfrow = c(2, 2))
  par(mar = c(4.5, 7, 1.5, 1), oma = c(0, 0, 2, 0))
  
  # Plot return levels for each return period (up to 4 panels)
  for (rp_idx in 1:min(4, n_periods)) {
    rp <- return_periods[rp_idx]
    
    # Create log-scale plot with return level estimates
    plot(time_info$labels, rl_all[[rp_idx]][1,], type = "l",
         ylim = c(min(rl_all[[rp_idx]]) * 0.8, max(rl_all[[rp_idx]]) * 7.0),
         xlab = time_info$x_label, ylab = if (is.null(ylab)) "Return level" else ylab,
         axes = FALSE, log = "y", cex.lab = 1.3)
    
    box()
    
    # Add x-axis
    axis(1, cex.axis = 1.2)
    
    # Add y-axis with horizontal labels and no scientific notation
    y_ticks <- axTicks(2)
    y_labels <- formatC(y_ticks, format = "f", digits = 0, big.mark = "")
    axis(2, at = y_ticks, labels = y_labels, cex.axis = 0.7, las = 1)
    
    # Add additional y-axis tick for very high return levels
    if (rp >= 200 && max(rl_all[[rp_idx]]) >= 15000) {
      axis(2, at = 20000, labels = "20000", cex.axis = 0.7, las = 1)
    }
    
    # Add confidence interval lines (dashed)
    lines(time_info$labels, rl_all[[rp_idx]][2,], lty = "dashed", col = "black")
    lines(time_info$labels, rl_all[[rp_idx]][3,], lty = "dashed", col = "black")
    
    # Add panel label indicating HSMM model and return period
    legend_text <- paste0("(", letters[rp_idx], ") HSMM ", rp, "-year")
    
    legend("topleft", legend = legend_text, bty = "n", cex = 0.9,
           x.intersp = 0.1, y.intersp = 0.1, inset = c(0.005, 0.005))
  }
  
  # Main title in the outer margin
  mtext(plot_title, outer = TRUE, cex = 1, font = 1)
  
  if (save_plot && verbose) {
    message("Plot saved to: ", filename)
  }
  
  invisible(list(
    return_levels_states = rl_states,
    return_levels_time = rl_all,
    return_periods = return_periods,
    time_info = time_info
  ))
}