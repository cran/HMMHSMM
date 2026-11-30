dwellprobs <- function(M, J, dwelldist, dwellpar) {
  entry <- get_dwelldist(dwelldist)
  
  # Check all required parameters (including shift) are supplied
  required <- c(names(entry$params), "shift")
  missing <- setdiff(required, names(dwellpar))
  if (length(missing) > 0) {
    stop("please supply '", paste(missing, collapse = "', '"),
         "' for the dwell parameters")
  }
  
  # Generic validity checks, derived from each parameter's transform type
  for (pname in names(entry$params)) {
    vals <- dwellpar[[pname]]
    ttype <- entry$params[[pname]]
    if (any(!is.numeric(vals))) {
      stop("'", pname, "' must be numeric")
    }
    if (ttype == "log" && any(vals <= 0)) {
      stop("'", pname, "' must be strictly positive")
    }
    if (ttype == "logit" && any(vals <= 0 | vals >= 1)) {
      stop("'", pname, "' must be strictly between 0 and 1")
    }
  }
  if (any(!is.numeric(dwellpar$shift)) || any(dwellpar$shift <= 0) ||
      any(floor(dwellpar$shift) != dwellpar$shift)) {
    stop("shift must be a strictly positive integer")
  }
  
  # Compute dwell-time probability matrix via the registered density
  dwellprobs <- matrix(NA, M, J)
  for (j in seq_len(J)) {
    par_j <- lapply(dwellpar, function(p) p[j])
    for (i in seq_len(M)) {
      dwellprobs[i, j] <- entry$dfun(i, par_j, log = FALSE)
    }
  }
  
  # Calculate survival function: P(dwell time >= d)
  surv <- matrix(0, nrow = M, ncol = J)
  for (j in seq_len(J)) {
    temp_vec <- dwellprobs[, j]
    for (i in seq_len(M)) {
      surv[i, j] <- sum(temp_vec[i:M])
    }
  }
  return(list(dwellprobs = dwellprobs, surv = surv))
}