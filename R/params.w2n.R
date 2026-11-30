params.w2n <- function(J, wparams, obsdist) {
  entry <- get_obsdist(obsdist)
  pnames <- names(entry$params)
  
  idx <- 1
  obspar <- list()
  for (p in pnames) {
    obspar[[p]] <- transform_to_n(wparams[idx:(idx + J - 1)], entry$params[[p]])
    idx <- idx + J
  }
  
  # Reconstruct transition matrix from log-ratios
  Pi <- diag(J)
  Pi[!Pi] <- exp(wparams[idx:length(wparams)])
  Pi <- Pi / apply(Pi, 1, sum)  # Normalize rows to sum to 1
  # The system is singular if the optimiser pushes Pi towards the identity;
  # fall back to a uniform delta so that the likelihood can still be evaluated
  delta <- tryCatch(solve(t(diag(J) - Pi + 1), rep(1, J)), error = function(e) NULL)
  if (is.null(delta) || any(!is.finite(delta))) delta <- rep(1 / J, J)
  
  obspar$Pi <- Pi
  obspar$delta <- delta
  
  return(obspar)
}