plotHMMParameters <- function(x, HMM, obsdist, confint_result = NULL,
                              level = 0.95, B = 100,
                              time_structure = NULL,
                              plot_title = "HMM Parameters Over Time",
                              overlay_data = NULL, overlay_label = "Data",
                              colors = c("black", "red", "blue", "green"),
                              save_plot = FALSE, filename = NULL,
                              width = 12, height = 8, dpi = 300,
                              verbose = TRUE, seed = NULL, num.workers = NULL) {
  
  entry <- get_obsdist(obsdist)
  
  # Check the model supplied is of HMM class
  check_HMM_object(HMM)
  check_data(x)
  
  # Extract basic dimensions
  n <- length(x)
  J <- length(HMM$estimate$delta)
  
  # Decode most likely state sequence using Viterbi algorithm
  decoded_states <- globaldecodeHMM(
    x = x,
    HMM = HMM,
    obsdist = obsdist
  )
  
  # Extract observation parameters and get distribution-specific info
  obspar <- HMM$estimate[names(entry$params)]
  param_info <- getParameterInfo(obsdist, J)
  
  # Compute confidence intervals if not provided
  if (is.null(confint_result)) {
    if (verbose) message("Computing confidence intervals...")
    confint_result <- confintHMM(x, HMM, obsdist, level = level, B = B,
                                 verbose = verbose, seed = seed, num.workers = num.workers)
  }
  
  # Set up time axis information
  time_info <- createTimeInfo(n, time_structure)
  
  # Create parameter time series based on decoded states
  param_series <- createParameterTimeSeries(obspar, decoded_states, param_info, n, J)
  
  # Create confidence interval time series
  ci_series <- createCITimeSeries(confint_result, decoded_states, param_info, n, J)
  
  # Initialize graphics device for saving if requested
  if (save_plot) {
    if (is.null(filename)) {
      stop("filename must be specified when save_plot = TRUE")
    }
    png(filename, width = width, height = height, units = "in", res = dpi)
    on.exit(dev.off(), add = TRUE)
  }
  
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE)
  
  # Generate the parameter plots
  createParameterPlots(
    param_series = param_series,
    ci_series = ci_series,
    param_info = param_info,
    time_info = time_info,
    plot_title = plot_title,
    overlay_data = overlay_data,
    overlay_label = overlay_label,
    colors = colors
  )
  
  if (save_plot && verbose) {
    message("Plot saved to: ", filename)
  }
  
  invisible(list(
    param_series = param_series,
    ci_series = ci_series,
    time_info = time_info,
    decoded_states = decoded_states
  ))
}


createCITimeSeries <- function(confint_result, decoded_states, param_info, n, J) {
  ci_series <- list()
  
  # Create CI time series for each parameter
  for (p in 1:param_info$count) {
    param_name <- param_info$names[p]
    
    # Find parameter rows in confidence interval results
    param_rows <- grep(paste0("^", param_name, "[0-9]+$"), confint_result$obspar_CI$Parameter)
    
    if (length(param_rows) == J) {
      lower_values <- confint_result$obspar_CI$Lower[param_rows]
      upper_values <- confint_result$obspar_CI$Upper[param_rows]
      
      # Map state-specific CIs to time points
      ci_series[[param_name]] <- list(
        lower = lower_values[decoded_states],
        upper = upper_values[decoded_states]
      )
    }
  }
  
  return(ci_series)
}


createParameterPlots <- function(param_series, ci_series, param_info, time_info,
                                 plot_title, overlay_data, overlay_label, colors) {
  
  n_params <- param_info$count
  time_labels <- time_info$labels
  n <- length(time_labels)
  
  # Set up panel layout based on number of parameters
  if (n_params <= 3) {
    par(mfrow = c(1, n_params), mar = c(4.5, 4.5, 4.5, 3.5), oma = c(0, 0, 2, 0))
  } else {
    par(mfrow = c(2, ceiling(n_params/2)), mar = c(4.5, 4.5, 4.5, 3.5), oma = c(0, 0, 2, 0))
  }
  
  # Create subplot for each parameter
  for (p in 1:n_params) {
    param_name <- param_info$names[p]
    param_label <- param_info$labels[p]
    
    series <- param_series[[param_name]]
    
    # Set y-axis limits to accommodate parameter values and CIs
    if (param_name %in% names(ci_series)) {
      ylim <- range(c(series, ci_series[[param_name]]$lower, ci_series[[param_name]]$upper), na.rm = TRUE)
    } else {
      ylim <- range(series, na.rm = TRUE)
    }
    
    # Adjust y-axis limits for overlay data if present
    if (!is.null(overlay_data) && length(overlay_data) == length(time_labels)) {
      ylim_range <- diff(ylim)
      ylim[1] <- ylim[1] - 0.5 * ylim_range
      ylim[2] <- ylim[2] + 0.05 * ylim_range
    } else {
      ylim_range <- diff(ylim)
      ylim[1] <- ylim[1] - 0.05 * ylim_range
      ylim[2] <- ylim[2] + 0.05 * ylim_range
    }
    
    # Plot main parameter time series
    plot(time_labels, series, type = "l", lwd = 2, col = colors[1],
         xlab = time_info$x_label, ylab = param_label,
         main = paste("(", letters[p], ") ", param_label, sep = ""),
         ylim = ylim, cex.lab = 1.3, cex.axis = 1.2)
    
    # Add confidence intervals if available
    if (param_name %in% names(ci_series)) {
      lines(time_labels, ci_series[[param_name]]$lower, lty = "dashed", col = colors[2])
      lines(time_labels, ci_series[[param_name]]$upper, lty = "dashed", col = colors[2])
    }
    
    # Add overlay data if provided
    if (!is.null(overlay_data) && length(overlay_data) == length(time_labels)) {
      addOverlayData(time_labels, overlay_data, overlay_label, param_name,
                     param_label, ylim, p, n_params)
    }
  }
  
  # Add main title
  mtext(plot_title, outer = TRUE, cex = 1, font = 1)
}


scale_to_range <- function(x, target_range) {
  x_range <- range(x, na.rm = TRUE)
  x_scaled <- (x - x_range[1]) / diff(x_range) * diff(target_range) + target_range[1]
  return(x_scaled)
}