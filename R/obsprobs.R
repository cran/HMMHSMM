obsprobs <- function(x, J, obsdist, obspar) {
  entry <- get_obsdist(obsdist)
  
  # Check all required parameters are supplied
  missing_par <- setdiff(names(entry$params), names(obspar))
  if (length(missing_par) > 0) {
    stop("please supply '", paste(missing_par, collapse = "', '"),
         "' for the observation parameters")
  }
  
  tau <- length(x)
  obsprobs <- matrix(NA, nrow = tau, ncol = J)
  
  for (j in seq_len(J)) {
    par_j <- lapply(obspar, function(p) p[j])
    # degenerate parameters tried during optimisation or restarts can give NaN
    # densities; these are handled below, so the warning is not needed
    obsprobs[, j] <- suppressWarnings(entry$dfun(x, par_j, log = FALSE))
  }
  
  # An undefined density (e.g. from a degenerate parameter during
  # optimisation) should contribute zero likelihood, not certainty
  obsprobs[is.na(obsprobs)] <- 0
  
  return(obsprobs)
}