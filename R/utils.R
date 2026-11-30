# Helper function to remove outliers in dwell-time estimations.
remove_outliers <- function(x) {
  q1 <- quantile(x, 0.25)
  q3 <- quantile(x, 0.75)
  iqr <- q3 - q1
  lower_bound <- q1 - 1.5 * iqr
  upper_bound <- q3 + 1.5 * iqr
  x[x >= lower_bound & x <= upper_bound]
}

createTimeInfo <- function(n, time_structure = NULL) {
  
  # Default to simple observation numbering if no structure provided
  if (is.null(time_structure)) {
    return(list(
      labels = 1:n,
      unit = "observation",
      conversion_factor = 1,
      unit_name = "observation",
      x_label = "Time"
    ))
  }
  
  # Validate required fields based on time structure type
  if (is.null(time_structure$unit)) {
    stop("time_structure must include a 'unit' field")
  }
  required_fields <- c("unit", "observations_per_unit")
  if (time_structure$unit == "custom") {
    required_fields <- c("conversion_factor", "unit_name")
  }
  
  missing_fields <- setdiff(required_fields, names(time_structure))
  if (length(missing_fields) > 0) {
    stop("Missing required fields in time_structure: ", paste(missing_fields, collapse = ", "))
  }
  
  # Set conversion factor and unit names
  if (time_structure$unit == "custom") {
    conversion_factor <- time_structure$conversion_factor
    unit_name <- time_structure$unit_name
    x_label <- paste("Time (", unit_name, "s)", sep = "")
  } else {
    conversion_factor <- time_structure$observations_per_unit
    unit_name <- time_structure$unit
    
    # Create appropriate axis labels for common units
    if (unit_name == "year") {
      x_label <- "Time (years)"
    } else if (unit_name == "day") {
      x_label <- "Time (days)"
    } else if (unit_name == "hour") {
      x_label <- "Time (hours)"
    } else {
      x_label <- paste("Time (", unit_name, "s)", sep = "")
    }
  }
  
  # Calculate time duration and handle start/end points
  duration <- n / conversion_factor
  has_start <- !is.null(time_structure$start_point)
  has_end <- !is.null(time_structure$end_point)
  
  if (has_start && has_end) {
    start_point <- time_structure$start_point
    end_point <- time_structure$end_point
    time_labels <- seq(start_point, end_point, length.out = n)
  } else if (has_start && !has_end) {
    start_point <- time_structure$start_point
    end_point <- start_point + duration
    time_labels <- seq(start_point, end_point, length.out = n)
  } else if (!has_start && has_end) {
    end_point <- time_structure$end_point
    start_point <- end_point - duration
    time_labels <- seq(start_point, end_point, length.out = n)
  } else {
    start_point <- 0
    end_point <- duration
    time_labels <- seq(start_point, end_point, length.out = n)
  }
  
  return(list(
    labels = time_labels,
    unit = ifelse(time_structure$unit == "custom", "custom", time_structure$unit),
    conversion_factor = conversion_factor,
    unit_name = unit_name,
    x_label = x_label,
    duration = duration,
    start_point = start_point,
    end_point = end_point
  ))
}

createEnhancedTimeInfo <- function(n_periods, time_structure) {
  if (n_periods < 1) {
    stop("Not enough observations for even one full period at the specified ",
         "'observations_per_unit' (", time_structure$observations_per_unit,
         "); got data for only ", n_periods, " period(s).")
  }
  # Validate required fields based on unit type
  required_fields <- c("unit", "observations_per_unit")
  if (time_structure$unit == "custom") {
    required_fields <- c("conversion_factor", "unit_name")
  }
  
  missing_fields <- setdiff(required_fields, names(time_structure))
  if (length(missing_fields) > 0) {
    stop("Missing required fields in time_structure: ", paste(missing_fields, collapse = ", "))
  }
  
  # Set conversion parameters and axis labels
  if (time_structure$unit == "custom") {
    conversion_factor <- time_structure$conversion_factor
    unit_name <- time_structure$unit_name
    x_label <- paste("Time (", unit_name, "s)", sep = "")
  } else {
    conversion_factor <- time_structure$observations_per_unit
    unit_name <- time_structure$unit
    
    # Create appropriate axis labels for common time units
    if (unit_name == "year") {
      x_label <- "Time (years)"
    } else if (unit_name == "day") {
      x_label <- "Time (days)"
    } else if (unit_name == "hour") {
      x_label <- "Time (hours)"
    } else if (unit_name == "week") {
      x_label <- "Time (weeks)"
    } else if (unit_name == "month") {
      x_label <- "Time (months)"
    } else {
      x_label <- paste("Time (", unit_name, "s)", sep = "")
    }
  }
  
  duration <- n_periods
  
  # Determine time range from start/end points
  has_start <- !is.null(time_structure$start_point)
  has_end <- !is.null(time_structure$end_point)
  
  if (has_start && has_end) {
    start_point <- time_structure$start_point
    end_point <- time_structure$end_point
    time_labels <- seq(start_point, end_point, length.out = n_periods)
  } else if (has_start && !has_end) {
    start_point <- time_structure$start_point
    time_labels <- seq(start_point, start_point + n_periods - 1, by = 1)
    end_point <- time_labels[length(time_labels)]
  } else if (!has_start && has_end) {
    end_point <- time_structure$end_point
    start_point <- end_point - n_periods + 1
    time_labels <- seq(start_point, end_point, by = 1)
  } else {
    # Default to starting at 1 or provided start point
    start_point <- ifelse(!is.null(time_structure$start_point), time_structure$start_point, 1)
    time_labels <- seq(start_point, start_point + n_periods - 1, by = 1)
    end_point <- time_labels[length(time_labels)]
  }
  
  return(list(
    labels = time_labels,
    unit = ifelse(time_structure$unit == "custom", "custom", time_structure$unit),
    conversion_factor = conversion_factor,
    unit_name = unit_name,
    x_label = x_label,
    duration = duration,
    start_point = start_point,
    end_point = end_point
  ))
}

# Transform a single parameter value to/from the unconstrained scale used
# for optimisation, per its registered transform type ("identity"/"log"/
# "logit"). Shared by generic_weighted_mle() and params.n2w/params.w2n.
transform_to_w <- function(val, ttype) {
  switch(ttype,
         identity = val,
         log      = log(val),
         logit    = log(val / (1 - val))
  )
}
transform_to_n <- function(wval, ttype) {
  switch(ttype,
         identity = wval,
         log      = exp(wval),
         logit    = 1 / (1 + exp(-wval))
  )
}

# Generic weighted-MLE fallback for a registered obsdist's M-step, used when
# no distribution-specific reest_fun is supplied. Optimises entry$dfun's
# weighted log-likelihood on the unconstrained scale, per state. Verified
# to reproduce the original hand-written optim() blocks for weibull and
# gamma to 5-6 significant figures.
generic_weighted_mle <- function(entry, x, wt, J) {
  pnames <- names(entry$params)
  obspar <- setNames(lapply(pnames, function(p) numeric(J)), pnames)
  
  for (j in seq_len(J)) {
    w <- wt[, j]
    valid <- !is.na(x) & !is.na(w) & w > 0
    xj <- x[valid]
    wj <- w[valid]
    
    # Starting values: the distribution's own moment-based initializer,
    # applied to the (unweighted) data assigned to this state -- fine as
    # an optimiser seed, doesn't need to be weight-precise
    init_par <- entry$init_fun(xj)
    init_wpar <- vapply(pnames, function(p) transform_to_w(init_par[[p]], entry$params[[p]]),
                        numeric(1))
    
    neg_wll <- function(wpar_vec) {
      par_list <- setNames(as.list(numeric(length(pnames))), pnames)
      for (k in seq_along(pnames)) {
        par_list[[pnames[k]]] <- transform_to_n(wpar_vec[k], entry$params[[pnames[k]]])
      }
      # the optimiser may probe invalid regions; those points are simply rejected
      val <- -sum(wj * suppressWarnings(entry$dfun(xj, par_list, log = TRUE)))
      if (!is.finite(val)) return(1e10)
      val
    }
    
    result <- tryCatch(
      optim(init_wpar, neg_wll, method = "BFGS"),
      error = function(e) NULL
    )
    if (is.null(result) || !is.finite(result$value)) {
      result <- optim(init_wpar, neg_wll, method = "Nelder-Mead")
    }
    
    for (k in seq_along(pnames)) {
      obspar[[pnames[k]]][j] <- transform_to_n(result$par[k], entry$params[[pnames[k]]])
    }
  }
  
  obspar
}

# Shared helper for the M-step of the zero-inflated observation
# distributions (zip, zinb, ZInormal, ZIgamma): estimate the weighted
# zero-inflation probability, then fit the base distribution's parameters
# on the nonzero subset via base_reest_fun(x, wt, J), with weights at
# zero-valued points zeroed out first.
zero_inflated_reest <- function(x, wt, J, base_reest_fun, zero_test = function(v) v == 0) {
  pi_est <- numeric(J)
  for (j in seq_len(J)) {
    w <- wt[, j]
    valid <- !is.na(x) & !is.na(w)
    is_zero <- zero_test(x[valid])
    w_zero <- sum(w[valid][is_zero])
    w_nonzero <- sum(w[valid][!is_zero])
    total <- w_zero + w_nonzero
    pi_est[j] <- if (total > 0) w_zero / total else 0.5
  }
  
  nz <- zero_test(x)
  wt_nz <- wt
  wt_nz[nz, ] <- 0
  base_par <- base_reest_fun(x, wt_nz, J)
  
  c(list(pi = pi_est), base_par)
}

# Normalize a column of expected dwell-time counts into a probability
# distribution with additive smoothing, used throughout the dwell M-step.
normalize_probs <- function(col, eps = 1e-20) {
  (col + eps) / (sum(col) + eps * length(col))
}

`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}

# Parameter names/count come from the registry directly; labels are
# cosmetic and kept in a small lookup (falling back to the raw parameter
# name if a distribution has no custom label). Shared by
# plotHMMParameters.R and plotHSMMParameters.R.
getParameterInfo <- function(obsdist, J) {
  entry <- get_obsdist(obsdist)
  pnames <- names(entry$params)
  
  labels_lookup <- list(
    pois     = c(lambda = "Poisson rate"),
    norm     = c(mean = "Normal mean", sd = "Normal SD"),
    weibull  = c(shape = "Weibull shape", scale = "Weibull scale"),
    zip      = c(lambda = "ZIP rate", pi = "ZIP zero probability"),
    nbinom   = c(size = "NB size", mu = "NB mean"),
    zinb     = c(size = "ZINB size", pi = "ZINB zero probability", mu = "ZINB mean"),
    exp      = c(rate = "Exponential rate"),
    gamma    = c(shape = "Gamma shape", rate = "Gamma rate"),
    lnorm    = c(meanlog = "Log-normal mean", sdlog = "Log-normal SD"),
    gev      = c(loc = "GEV location", scale = "GEV scale", shape = "GEV shape"),
    ZInormal = c(mean = "ZI-Normal mean", pi = "ZI-Normal zero probability", sd = "ZI-Normal SD"),
    ZIgamma  = c(shape = "ZI-Gamma shape", pi = "ZI-Gamma zero probability", rate = "ZI-Gamma rate"),
    t        = c(mu = "Student-t location", sigma = "Student-t scale", df = "Student-t df"),
    logis    = c(location = "Logistic location", scale = "Logistic scale"),
    bern     = c(prob = "Bernoulli probability")
  )
  
  labels_for_dist <- labels_lookup[[obsdist]]
  labels <- if (!is.null(labels_for_dist)) unname(labels_for_dist[pnames]) else pnames
  
  transform_fn <- function(ttype) switch(ttype, log = exp, logit = plogis, identity = identity)
  transforms <- lapply(entry$params, transform_fn)
  
  list(
    names = pnames,
    labels = labels,
    count = length(pnames),
    transform = if (length(transforms) == 1) transforms[[1]] else transforms
  )
}

# Dwell-distribution analogue of getParameterInfo(). shift is only added to
# names/labels when include_shift = TRUE (i.e. the fitted model's shift
# genuinely varies across states) -- see shiftVaries() in
# plotHSMMParameters.R.
getDwellParameterInfo <- function(dwelldist, J, include_shift = FALSE) {
  entry <- get_dwelldist(dwelldist)
  pnames <- names(entry$params)
  
  dwell_labels_lookup <- list(
    pois   = c(lambda = "Poisson dwell rate"),
    nbinom = c(size = "NB dwell size", mu = "NB dwell mean"),
    geom   = c(prob = "Geometric dwell probability"),
    gamma  = c(shape = "Discrete gamma dwell shape", rate = "Discrete gamma dwell rate"),
    logarithmic = c(prob = "Logarithmic dwell probability")
  )
  shift_labels_lookup <- c(pois = "Poisson shift", nbinom = "NB shift", geom = "Geometric shift",
                           gamma = "Discrete gamma shift", logarithmic = "Logarithmic shift")
  
  labels_for_dist <- dwell_labels_lookup[[dwelldist]]
  labels <- if (!is.null(labels_for_dist)) unname(labels_for_dist[pnames]) else pnames
  
  if (include_shift) {
    pnames <- c(pnames, "shift")
    labels <- c(labels, shift_labels_lookup[[dwelldist]] %||% "Dwell shift")
  }
  
  transform_fn <- function(ttype) switch(ttype, log = exp, logit = plogis, identity = identity)
  transforms <- lapply(entry$params, transform_fn)
  if (include_shift) transforms <- c(transforms, list(identity))
  
  list(
    names = pnames,
    labels = labels,
    count = length(pnames),
    transform = if (length(transforms) == 1) transforms[[1]] else transforms
  )
}

createParameterTimeSeries <- function(obspar, decoded_states, param_info, n, J) {
  param_series <- list()
  for (p in 1:param_info$count) {
    param_name <- param_info$names[p]
    param_series[[param_name]] <- obspar[[param_name]][decoded_states]
  }
  return(param_series)
}

addOverlayData <- function(time_labels, overlay_data, overlay_label, param_name,
                           param_label, ylim, p, n_params) {
  
  if (param_name == "loc" || grepl("location", param_label, ignore.case = TRUE)) {
    overlay_scaled <- scale_overlay_to_bottom(overlay_data, ylim, scale_factor = 0.28)
  } else if (param_name == "scale" || grepl("scale", param_label, ignore.case = TRUE)) {
    overlay_scaled <- scale_overlay_to_bottom(overlay_data, ylim, scale_factor = 0.28)
  } else if (param_name == "shape" || grepl("shape", param_label, ignore.case = TRUE)) {
    overlay_scaled <- scale_overlay_to_bottom(overlay_data, ylim, scale_factor = 0.32)
  } else {
    overlay_scaled <- scale_overlay_to_bottom(overlay_data, ylim, scale_factor = 0.28)
  }
  
  lines(time_labels, overlay_scaled, col = "grey30", lwd = 1)
  
  overlay_range <- range(overlay_data, na.rm = TRUE)
  overlay_ticks <- pretty(overlay_range, n = 3)
  
  if (param_name == "loc" || grepl("location", param_label, ignore.case = TRUE)) {
    overlay_scaled_ticks <- scale_overlay_to_bottom(overlay_ticks, ylim, scale_factor = 0.28)
  } else if (param_name == "scale" || grepl("scale", param_label, ignore.case = TRUE)) {
    overlay_scaled_ticks <- scale_overlay_to_bottom(overlay_ticks, ylim, scale_factor = 0.28)
  } else if (param_name == "shape" || grepl("shape", param_label, ignore.case = TRUE)) {
    overlay_scaled_ticks <- scale_overlay_to_bottom(overlay_ticks, ylim, scale_factor = 0.32)
  } else {
    overlay_scaled_ticks <- scale_overlay_to_bottom(overlay_ticks, ylim, scale_factor = 0.28)
  }
  
  axis(4, at = overlay_scaled_ticks, labels = overlay_ticks,
       cex.axis = 1.2, col = "darkgrey", col.axis = "darkgrey")
  
  if (p == n_params) {
    mtext(overlay_label, side = 4, line = 2.2, cex = 1.3,
          las = 0, adj = 0, col = "darkgrey")
  }
}

scale_overlay_to_bottom <- function(x, target_range, scale_factor = 0.28) {
  x_range <- range(x, na.rm = TRUE)
  x_normalized <- (x - x_range[1]) / diff(x_range)
  bottom_start <- target_range[1]
  bottom_height <- diff(target_range) * scale_factor
  x_scaled <- x_normalized * bottom_height + bottom_start
  return(x_scaled)
}


check_HMM_object <- function(HMM, argname = "HMM") {
  if (!inherits(HMM, "HMMHSMM_HMM")) {
    stop(argname, " must be a fitted model returned by findmleHMM() or ",
         "findmleHMMnostarting() (expected class 'HMMHSMM_HMM', got '",
         paste(class(HMM), collapse = "/"), "').")
  }
  invisible(TRUE)
}

check_HSMM_object <- function(HSMM, argname = "HSMM") {
  if (!inherits(HSMM, "HMMHSMM_HSMM")) {
    stop(argname, " must be a fitted model returned by findmleHSMM() or ",
         "findmleHSMMnostarting() (expected class 'HMMHSMM_HSMM', got '",
         paste(class(HSMM), collapse = "/"), "').")
  }
  invisible(TRUE)
}

check_level <- function(level, argname = "level") {
  if (!is.numeric(level) || length(level) != 1 || is.na(level) || level <= 0 || level >= 1) {
    stop(argname, " must be a single numeric value strictly between 0 and 1, got: ", paste(level, collapse = ", "))
  }
  invisible(TRUE)
}

check_positive_integer <- function(val, argname) {
  if (!is.numeric(val) || length(val) != 1 || is.na(val) || val != floor(val) || val < 1) {
    stop(argname, " must be a single positive integer, got: ", paste(val, collapse = ", "))
  }
  invisible(TRUE)
}

check_na_or_positive_integer <- function(val, argname) {
  if (length(val) != 1 || (!is.na(val) && (!is.numeric(val) || val != floor(val) || val < 1))) {
    stop(argname, " must be NA or a single positive integer, got: ", paste(val, collapse = ", "))
  }
  invisible(TRUE)
}

check_positive_numeric <- function(val, argname, allow_multiple = FALSE) {
  if (!is.numeric(val) || (!allow_multiple && length(val) != 1) || any(is.na(val)) || any(val <= 0)) {
    stop(argname, " must be positive numeric value(s), got: ", paste(val, collapse = ", "))
  }
  invisible(TRUE)
}

check_numeric_scalar <- function(val, argname) {
  if (!is.numeric(val) || length(val) != 1 || !is.finite(val)) {
    stop(argname, " must be a single finite numeric value, got: ", paste(val, collapse = ", "))
  }
  invisible(TRUE)
}

# Observed series: a numeric vector with no missing or infinite values
check_data <- function(x, argname = "x") {
  if (!is.numeric(x) || !is.null(dim(x)) && length(dim(x)) > 1) {
    stop(argname, " must be a numeric vector.")
  }
  if (length(x) < 2) {
    stop(argname, " must contain at least two observations.")
  }
  if (any(!is.finite(x))) {
    stop(argname, " contains missing or non-finite values (NA, NaN or Inf); ",
         "the models require a complete numeric series.")
  }
  invisible(TRUE)
}

# Single TRUE/FALSE argument
check_flag <- function(val, argname) {
  if (!is.logical(val) || length(val) != 1 || is.na(val)) {
    stop(argname, " must be TRUE or FALSE, got: ", paste(val, collapse = ", "))
  }
  invisible(TRUE)
}

# Transition matrix: J x J, entries in [0, 1], rows summing to 1; an HSMM
# additionally needs a zero diagonal because self-transitions are modelled
# by the dwell-time distribution
check_transition_matrix <- function(Pi, J, zero_diagonal = FALSE, argname = "Pi") {
  if (!is.matrix(Pi) || !is.numeric(Pi) || nrow(Pi) != J || ncol(Pi) != J) {
    stop(argname, " must be a numeric ", J, " x ", J, " matrix.")
  }
  if (anyNA(Pi) || any(Pi < 0) || any(Pi > 1) || any(abs(rowSums(Pi) - 1) > 1e-6)) {
    stop(argname, " must be a valid transition matrix (entries in [0, 1], ",
         "rows summing to 1).")
  }
  if (zero_diagonal && any(diag(Pi) != 0)) {
    stop(argname, " must have zeros on its diagonal for an HSMM: staying in a ",
         "state is modelled by the dwell-time distribution, not by ", argname, ".")
  }
  invisible(TRUE)
}

# Initial distribution: NULL (stationary distribution is used) or a
# probability vector of length J
check_delta <- function(delta, J) {
  if (is.null(delta)) return(invisible(TRUE))
  if (!is.numeric(delta) || length(delta) != J || anyNA(delta) ||
      any(delta < 0) || abs(sum(delta) - 1) > 1e-6) {
    stop("delta must be NULL or a probability vector of length J = ", J,
         " (non-negative, summing to 1).")
  }
  invisible(TRUE)
}

# Parameter list for a registered distribution: every parameter present,
# numeric, of length J, without missing values, and on its valid scale
check_par_list <- function(par, params, J, argname, distname) {
  if (!is.list(par)) {
    stop(argname, " must be a named list with elements: ",
         paste(names(params), collapse = ", "), ".")
  }
  missing_par <- setdiff(names(params), names(par))
  if (length(missing_par) > 0) {
    stop(argname, " is missing parameter(s) for '", distname, "': ",
         paste(missing_par, collapse = ", "), ".")
  }
  for (pname in names(params)) {
    v <- par[[pname]]
    if (!is.numeric(v) || length(v) != J || anyNA(v) || any(!is.finite(v))) {
      stop(argname, "$", pname, " must be a finite numeric vector of length J = ",
           J, ".")
    }
    if (identical(params[[pname]], "log") && any(v <= 0)) {
      stop(argname, "$", pname, " must be strictly positive.")
    }
    if (identical(params[[pname]], "logit") && any(v < 0 | v > 1)) {
      stop(argname, "$", pname, " must lie in [0, 1].")
    }
  }
  invisible(TRUE)
}

# Shift component of the dwell parameters: positive whole numbers of length J
check_shift_par <- function(shift_par, J, argname = "dwellpar") {
  if (!is.numeric(shift_par) || length(shift_par) != J || anyNA(shift_par) ||
      any(shift_par < 1) || any(shift_par != floor(shift_par))) {
    stop(argname, "$shift must be a vector of J = ", J,
         " positive whole numbers when shift = TRUE.")
  }
  invisible(TRUE)
}

# Every observation needs a finite log-density under at least one state for
# the supplied parameters; otherwise the data lie outside the support of the
# distribution (e.g. non-integer values for "pois")
check_obs_support <- function(x, entry, obspar, J, obsdist) {
  logdens <- tryCatch({
    m <- vapply(seq_len(J), function(j) {
      par_j <- lapply(obspar, function(p) p[j])
      suppressWarnings(as.numeric(entry$dfun(x, par_j, log = TRUE)))
    }, numeric(length(x)))
    matrix(m, nrow = length(x))
  }, error = function(e) NULL)
  if (is.null(logdens)) return(invisible(TRUE))
  bad <- which(!apply(logdens, 1, function(r) any(is.finite(r))))
  if (length(bad) > 0) {
    stop(length(bad), " observation(s) have zero density under every state of the '",
         obsdist, "' distribution at the supplied parameters (first at position ",
         bad[1], ", value ", x[bad[1]], "); check that the data lie in the support ",
         "of the distribution.")
  }
  invisible(TRUE)
}

# CDF used for residuals. For count-valued distributions the mid-point
# (F(x) + F(x - 1)) / 2 is used so that the residuals are centred, as
# recommended by Zucchini and MacDonald (2009) for discrete data.
.discrete_obsdists <- c("pois", "zip", "nbinom", "zinb", "bern")

obs_cdf_residual <- function(entry, obsdist, x, par_j) {
  cdf <- entry$pfun(x, par_j)
  if (obsdist %in% .discrete_obsdists) {
    cdf <- (cdf + entry$pfun(x - 1, par_j)) / 2
  }
  cdf
}
