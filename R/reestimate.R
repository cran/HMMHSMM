reestimate <- function(x, wt, obsdist, eta, J, dwelldist, dwellpar, shift = FALSE) {
  
  # Observation parameter M-step: use the distribution's own closed-form
  # update if registered, otherwise fall back to generic weighted MLE
  obs_entry <- get_obsdist(obsdist)
  obspar <- if (!is.null(obs_entry$reest_fun)) {
    obs_entry$reest_fun(x, wt, J)
  } else {
    generic_weighted_mle(obs_entry, x, wt, J)
  }
  
  # Dwell-time parameter M-step (including shift search when requested)
  dwell_entry <- get_dwelldist(dwelldist)
  eta_matrix <- matrix(eta, ncol = J)
  dwellpar <- dwell_entry$reest_fun(eta_matrix, J, shift)
  
  # Recompute dwellprobs/surv for the updated parameters via the
  # already-registry-based dwellprobs()
  M <- nrow(eta_matrix)
  dwell_result <- dwellprobs(M, J, dwelldist, dwellpar)
  
  return(list(obspar = obspar, dwellpar = dwellpar,
              dwellprobs = dwell_result$dwellprobs, surv = dwell_result$surv))
}