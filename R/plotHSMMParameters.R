plotHSMMParameters <- function(x, HSMM, obsdist, dwelldist, confint_result = NULL,
                               level = 0.95, B = 100, M = NA, include_dwell = FALSE,
                               shift = FALSE, time_structure = NULL,
                               plot_title = "HSMM Parameters Over Time",
                               overlay_data = NULL, overlay_label = "Data",
                               colors = c("black", "red", "blue", "darkgreen"),
                               save_plot = FALSE, filename = NULL,
                               width = 12, height = 8, dpi = 300,
                               verbose = TRUE, seed = NULL, num.workers = NULL) {
  
  get_obsdist(obsdist)
  get_dwelldist(dwelldist)
  
  # Check the model supplied is of HSMM class
  check_HSMM_object(HSMM)
  check_flag(shift, "shift")
  check_data(x)
  
  # Extract basic dimensions
  n <- length(x)
  J <- nrow(HSMM$Pi)
  
  include_shift_detected <- shiftVaries(HSMM$dwellparameters)
  
  # Decode most likely state sequence
  decoded_states <- globaldecodeHSMM(
    x = x,
    M = M,
    HSMM = HSMM,
    obsdist = obsdist,
    dwelldist = dwelldist,
    shift = shift
  )
  
  # Extract parameters and get distribution-specific info
  obspar <- HSMM$observationparameters
  dwellpar <- HSMM$dwellparameters
  obs_param_info <- getParameterInfo(obsdist, J)
  
  # Get dwell parameter info if needed
  if (include_dwell) {
    dwell_param_info <- getDwellParameterInfo(dwelldist, J, include_shift = include_shift_detected)
  } else {
    dwell_param_info <- list(count = 0, names = character(0), labels = character(0))
  }
  
  # Compute confidence intervals if not provided
  if (is.null(confint_result)) {
    if (verbose) message("Computing confidence intervals...")
    confint_result <- confintHSMM(x, HSMM, obsdist, dwelldist,
                                  level = level, B = B, M = M, shift = shift,
                                  verbose = verbose, seed = seed, num.workers = num.workers)
  }
  
  # Set up time axis information
  time_info <- createTimeInfo(n, time_structure)
  
  # Create parameter time series based on decoded states
  obs_param_series <- createParameterTimeSeries(obspar, decoded_states, obs_param_info, n, J)
  
  if (include_dwell) {
    dwell_param_series <- createParameterTimeSeries(dwellpar, decoded_states, dwell_param_info, n, J)
    dwell_ci_series <- createCITimeSeriesHSMM(confint_result$dwellpar_CI, decoded_states, dwell_param_info, n, J)
  } else {
    dwell_param_series <- list()
    dwell_ci_series <- list()
  }
  
  # Create confidence interval time series
  obs_ci_series <- createCITimeSeriesHSMM(confint_result$obspar_CI, decoded_states, obs_param_info, n, J)
  
  # Initialize graphics device for saving if requested
  if (save_plot) {
    if (is.null(filename)) {
      stop("filename must be specified when save_plot = TRUE")
    }
    png(filename, width = width, height = height, units = "in", res = dpi)
    on.exit(dev.off(), add = TRUE)
  }
  
  # Save and restore graphics parameters
  oldpar <- par(no.readonly = TRUE)
  on.exit(par(oldpar), add = TRUE)
  
  # Generate the parameter plots
  createThreeTierHSMMPlot(
    obs_param_series = obs_param_series,
    obs_ci_series = obs_ci_series,
    obs_param_info = obs_param_info,
    dwell_param_series = dwell_param_series,
    dwell_ci_series = dwell_ci_series,
    dwell_param_info = dwell_param_info,
    time_info = time_info,
    plot_title = plot_title,
    overlay_data = overlay_data,
    overlay_label = overlay_label,
    colors = colors,
    include_dwell = include_dwell
  )
  
  if (save_plot && verbose) {
    message("Plot saved to: ", filename)
  }
  
  invisible(list(
    obs_param_series = obs_param_series,
    obs_ci_series = obs_ci_series,
    dwell_param_series = dwell_param_series,
    dwell_ci_series = dwell_ci_series,
    time_info = time_info,
    decoded_states = decoded_states
  ))
}

# Whether the fitted model's dwell shift genuinely varies across states
# (as opposed to being fixed at 1 everywhere). A plain boolean -- does not
# rename or modify dwelldist itself.
shiftVaries <- function(dwellpar) {
  if (is.null(dwellpar$shift)) return(FALSE)
  s <- dwellpar$shift[!is.na(dwellpar$shift)]
  if (length(s) == 0) return(FALSE)
  length(unique(s)) > 1
}

createThreeTierHSMMPlot <- function(obs_param_series, obs_ci_series, obs_param_info,
                                    dwell_param_series, dwell_ci_series, dwell_param_info,
                                    time_info, plot_title, overlay_data, overlay_label, colors,
                                    include_dwell = FALSE) {
  
  n_obs_params <- obs_param_info$count
  n_dwell_params <- ifelse(include_dwell, dwell_param_info$count, 0)
  time_labels <- time_info$labels
  n <- length(time_labels)
  
  # Set up panel layout based on whether dwell parameters are included
  if (include_dwell) {
    total_rows <- 6
    total_plots <- n_obs_params + n_dwell_params
    
    # Determine column structure
    if (n_dwell_params <= 2) {
      max_cols <- max(n_obs_params, n_dwell_params)
    } else {
      max_cols <- max(n_obs_params, 2)
    }
    
    # Create layout matrix: observation parameters occupy rows 1-4, dwell parameters occupy rows 5-6
    layout_matrix <- matrix(0, nrow = total_rows, ncol = max_cols)
    
    # Fill observation parameter positions (rows 1-4)
    for (j in 1:n_obs_params) {
      for (i in 1:4) {
        layout_matrix[i, j] <- j
      }
    }
    
    # Fill remaining columns with last observation parameter if needed
    if (n_obs_params < max_cols) {
      for (j in (n_obs_params + 1):max_cols) {
        for (i in 1:4) {
          layout_matrix[i, j] <- n_obs_params
        }
      }
    }
    
    dwell_start_num <- n_obs_params + 1
    
    # Fill dwell parameter positions (rows 5-6)
    if (n_dwell_params == 1) {
      for (i in 5:6) {
        for (j in 1:max_cols) {
          layout_matrix[i, j] <- dwell_start_num
        }
      }
    } else if (n_dwell_params == 2) {
      for (i in 5:6) {
        layout_matrix[i, 1] <- dwell_start_num
        layout_matrix[i, 2] <- dwell_start_num + 1
      }
    } else if (n_dwell_params == 3 || n_dwell_params == 4) {
      layout_matrix[5, 1] <- dwell_start_num
      layout_matrix[5, 2] <- dwell_start_num + 1
      layout_matrix[6, 1] <- dwell_start_num + 2
      if (n_dwell_params == 4) {
        layout_matrix[6, 2] <- dwell_start_num + 3
      } else {
        layout_matrix[6, 2] <- dwell_start_num + 2
      }
    } else {
      stop("More than 4 dwell parameters not supported in current layout")
    }
    
    # Validate layout matrix
    if (any(layout_matrix == 0)) {
      stop("Layout matrix contains zeros")
    }
    if (max(layout_matrix) > total_plots) {
      stop("Layout matrix contains invalid plot numbers")
    }
    
  } else {
    # Simple single-row layout for observation parameters only
    max_cols <- n_obs_params
    layout_matrix <- matrix(0, nrow = 1, ncol = max_cols)
    
    for (j in 1:n_obs_params) {
      layout_matrix[1, j] <- j
    }
    
    total_plots <- n_obs_params
  }
  
  layout(layout_matrix)
  par(oma = c(0, 0, 2, 0))
  
  # Plot observation parameters
  for (p in 1:n_obs_params) {
    param_name <- obs_param_info$names[p]
    param_label <- obs_param_info$labels[p]
    series <- obs_param_series[[param_name]]
    
    # Set y-axis limits to accommodate parameter values and CIs
    if (param_name %in% names(obs_ci_series)) {
      ylim <- range(c(series, obs_ci_series[[param_name]]$lower, obs_ci_series[[param_name]]$upper), na.rm = TRUE)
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
    
    # Set plot margins and x-axis based on whether dwell parameters are included
    if (include_dwell) {
      par(mar = c(2, 4.5, 2.5, 3.5))
      xaxt_val <- "n"
      xlab_val <- ""
    } else {
      par(mar = c(4.5, 4.5, 2.5, 3.5))
      xaxt_val <- "n"
      xlab_val <- time_info$x_label
    }
    
    # Plot main parameter time series
    plot(time_labels, series, type = "l", lwd = 2, col = colors[1],
         xlab = xlab_val, ylab = param_label,
         main = paste("(", letters[p], ") ", param_label, sep = ""),
         ylim = ylim, cex.lab = 1.3, cex.axis = 1.2, xaxt = xaxt_val)
    
    addCustomXAxis(time_labels, time_info, show_label = !include_dwell)
    
    # Add confidence intervals if available
    if (param_name %in% names(obs_ci_series)) {
      lines(time_labels, obs_ci_series[[param_name]]$lower, lty = "dashed", col = colors[2])
      lines(time_labels, obs_ci_series[[param_name]]$upper, lty = "dashed", col = colors[2])
    }
    
    # Add overlay data if provided
    if (!is.null(overlay_data) && length(overlay_data) == length(time_labels)) {
      addOverlayData(time_labels, overlay_data, overlay_label, param_name,
                     param_label, ylim, p, n_obs_params)
    }
  }
  
  # Plot dwell parameters if requested
  if (include_dwell && n_dwell_params > 0) {
    for (p in 1:n_dwell_params) {
      param_name <- dwell_param_info$names[p]
      param_label <- dwell_param_info$labels[p]
      series <- dwell_param_series[[param_name]]
      
      # Set y-axis limits to accommodate parameter values and CIs
      if (param_name %in% names(dwell_ci_series)) {
        ylim <- range(c(series, dwell_ci_series[[param_name]]$lower, dwell_ci_series[[param_name]]$upper), na.rm = TRUE)
      } else {
        ylim <- range(series, na.rm = TRUE)
      }
      
      ylim_range <- diff(ylim)
      ylim[1] <- ylim[1] - 0.05 * ylim_range
      ylim[2] <- ylim[2] + 0.05 * ylim_range
      
      par(mar = c(4.5, 4.5, 1.5, 1.5))
      
      # Plot dwell parameter time series
      plot(time_labels, series, type = "l", lwd = 2, col = colors[3],
           xlab = time_info$x_label, ylab = param_label,
           ylim = ylim, cex.lab = 1.2, cex.axis = 1.1, xaxt = "n")
      
      addCustomXAxis(time_labels, time_info, show_label = TRUE)
      
      # Add confidence intervals if available
      if (param_name %in% names(dwell_ci_series)) {
        lines(time_labels, dwell_ci_series[[param_name]]$lower, lty = "dashed", col = colors[4])
        lines(time_labels, dwell_ci_series[[param_name]]$upper, lty = "dashed", col = colors[4])
      }
    }
  }
  
  # Main title in the outer margin, as in plotHMMParameters
  mtext(plot_title, outer = TRUE, cex = 1, font = 1)
  
  layout(1)
}

addCustomXAxis <- function(time_labels, time_info, show_label = TRUE) {
  
  # Special formatting for year-based time axes
  if (time_info$unit == "year" && !is.null(time_info$start_point) && time_info$start_point > 1800) {
    
    year_range <- range(time_labels)
    year_span <- diff(year_range)
    
    # Choose tick spacing based on year span
    if (year_span <= 2) {
      tick_positions <- seq(ceiling(year_range[1] * 4) / 4, floor(year_range[2] * 4) / 4, by = 0.25)
      tick_labels <- formatYearLabels(tick_positions, format = "month")
    } else if (year_span <= 10) {
      tick_positions <- seq(ceiling(year_range[1]), floor(year_range[2]), by = 1)
      tick_labels <- formatYearLabels(tick_positions, format = "year")
    } else if (year_span <= 50) {
      step <- ceiling(year_span / 8)
      tick_positions <- seq(ceiling(year_range[1] / step) * step, floor(year_range[2] / step) * step, by = step)
      tick_labels <- formatYearLabels(tick_positions, format = "year")
    } else {
      step <- ceiling(year_span / 10)
      tick_positions <- seq(ceiling(year_range[1] / step) * step, floor(year_range[2] / step) * step, by = step)
      tick_labels <- formatYearLabels(tick_positions, format = "year")
    }
    
    axis(1, at = tick_positions, labels = tick_labels, cex.axis = 1.2)
    
  } else {
    axis(1, cex.axis = 1.2)
  }
}

formatYearLabels <- function(year_values, format = "year") {
  
  # Format labels as "Mon YYYY" for quarterly/monthly data
  if (format == "month") {
    labels <- character(length(year_values))
    for (i in seq_along(year_values)) {
      year <- floor(year_values[i])
      month_frac <- year_values[i] - year
      month <- round(month_frac * 12) + 1
      if (month > 12) {
        month <- 12
        year <- year + 1
      }
      
      month_names <- c("Jan", "Feb", "Mar", "Apr", "May", "Jun",
                       "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
      labels[i] <- paste0(month_names[month], " ", year)
    }
    return(labels)
    
  } else {
    # Format as simple year for annual data
    return(as.character(round(year_values)))
  }
}

createCITimeSeriesHSMM <- function(confint_result, decoded_states, param_info, n, J) {
  ci_series <- list()
  
  if (is.null(confint_result)) {
    return(ci_series)
  }
  
  # Add Parameter column if not present
  if (!"Parameter" %in% names(confint_result)) {
    if (!is.null(rownames(confint_result))) {
      confint_result$Parameter <- rownames(confint_result)
    } else {
      warning("No Parameter column or rownames found in confint_result")
      return(ci_series)
    }
  }
  
  # Create CI time series for each parameter
  for (p in 1:param_info$count) {
    param_name <- param_info$names[p]
    
    # Find parameter rows in confidence interval results
    param_pattern <- paste0("^", param_name, "[0-9]+$")
    param_rows <- grep(param_pattern, confint_result$Parameter, ignore.case = FALSE)
    
    if (length(param_rows) == J) {
      param_names <- confint_result$Parameter[param_rows]
      state_numbers <- as.numeric(gsub(param_name, "", param_names, ignore.case = TRUE))
      sorted_indices <- order(state_numbers)
      param_rows <- param_rows[sorted_indices]
      
      lower_values <- confint_result$Lower[param_rows]
      upper_values <- confint_result$Upper[param_rows]
      
      # Map state-specific CIs to time points
      ci_series[[param_name]] <- list(
        lower = lower_values[decoded_states],
        upper = upper_values[decoded_states]
      )
    }
  }
  
  return(ci_series)
}