params.n2w <- function(J, obsdist, obspar, Pi) {
  entry <- get_obsdist(obsdist)
  
  # Check all required parameters are supplied
  missing_par <- setdiff(names(entry$params), names(obspar))
  if (length(missing_par) > 0) {
    stop("Missing parameter(s) '", paste(missing_par, collapse = "', '"),
         "' for the ", obsdist, " distribution.")
  }
  
  # Transform transition probabilities to log-ratios (excluding diagonal)
  wPi <- log(Pi / diag(Pi))
  wPi <- as.vector(wPi[!diag(J)])
  
  # Transform observation parameters based on distribution type
  wparams_list <- lapply(names(entry$params), function(p) {
    transform_to_w(obspar[[p]], entry$params[[p]])
  })
  
  wparams <- c(unlist(wparams_list), wPi)
  
  return(wparams)
}