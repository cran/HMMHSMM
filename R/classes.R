# S3 methods for fitted HMMHSMM model objects.
#
# findmleHMM()/findmleHMMnostarting() return objects of class
# "HMMHSMM_HMM"; findmleHSMM()/findmleHSMMnostarting() return objects of
# class "HMMHSMM_HSMM". 

## ---- HMM ---------------------------------------------------------------

#' @exportS3Method print HMMHSMM_HMM
print.HMMHSMM_HMM <- function(x, digits = 4, ...) {
  cat("Fitted Hidden Markov Model\n")
  cat(sprintf("  Observation distribution: %s\n", x$obsdist))
  cat(sprintf("  States (J): %d    Observations (n): %d\n", x$J, x$n))
  cat(sprintf("  Log-likelihood: %s    AIC: %s    BIC: %s\n",
              format(x$loglik, digits = digits), format(x$AIC, digits = digits),
              format(x$BIC, digits = digits)))
  
  cat("\nEstimated observation parameters:\n")
  obs_names <- setdiff(names(x$estimate), c("Pi", "delta"))
  print(round(as.data.frame(x$estimate[obs_names]), digits))
  
  cat("\nTransition probability matrix:\n")
  print(round(x$estimate$Pi, digits))
  
  invisible(x)
}

#' @exportS3Method summary HMMHSMM_HMM
summary.HMMHSMM_HMM <- function(object, ...) {
  s <- object
  s$stationary <- object$estimate$delta
  class(s) <- "summary.HMMHSMM_HMM"
  s
}

#' @exportS3Method print summary.HMMHSMM_HMM
print.summary.HMMHSMM_HMM <- function(x, digits = 4, ...) {
  cat("Summary of Fitted Hidden Markov Model\n")
  cat("======================================\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  cat(sprintf("Observation distribution: %s\n", x$obsdist))
  cat(sprintf("States (J): %d\n", x$J))
  cat(sprintf("Observations (n): %d\n\n", x$n))
  
  cat("Model fit:\n")
  cat(sprintf("  Log-likelihood: %s\n", format(x$loglik, digits = digits)))
  cat(sprintf("  AIC:            %s\n", format(x$AIC, digits = digits)))
  cat(sprintf("  BIC:            %s\n\n", format(x$BIC, digits = digits)))
  
  cat("Estimated observation parameters:\n")
  obs_names <- setdiff(names(x$estimate), c("Pi", "delta"))
  print(round(as.data.frame(x$estimate[obs_names]), digits))
  
  cat("\nTransition probability matrix:\n")
  print(round(x$estimate$Pi, digits))
  
  cat("\nStationary distribution:\n")
  print(round(x$stationary, digits))
  
  cat("\nUse confintHMM() for confidence intervals.\n")
  invisible(x)
}

#' @exportS3Method logLik HMMHSMM_HMM
logLik.HMMHSMM_HMM <- function(object, ...) {
  val <- object$loglik
  df <- (object$AIC + 2 * val) / 2
  attr(val, "df") <- df
  attr(val, "nobs") <- object$n
  class(val) <- "logLik"
  val
}

#' @exportS3Method coef HMMHSMM_HMM
coef.HMMHSMM_HMM <- function(object, ...) object$estimate

#' @exportS3Method nobs HMMHSMM_HMM
nobs.HMMHSMM_HMM <- function(object, ...) object$n


## ---- HSMM ----------------------------------------------------------------

#' @exportS3Method print HMMHSMM_HSMM
print.HMMHSMM_HSMM <- function(x, digits = 4, ...) {
  final_loglik <- x$loglikelihoods[length(x$loglikelihoods)]
  
  cat("Fitted Hidden Semi-Markov Model\n")
  cat(sprintf("  Observation distribution: %s    Dwell distribution: %s\n",
              x$obsdist, x$dwelldist))
  cat(sprintf("  States (J): %d    Observations (n): %d\n", x$J, x$n))
  cat(sprintf("  Log-likelihood: %s    AIC: %s    BIC: %s\n",
              format(final_loglik, digits = digits), format(x$AIC, digits = digits),
              format(x$BIC, digits = digits)))
  cat(sprintf("  Converged: %s (%d iterations)\n", x$converged, length(x$loglikelihoods)))
  
  cat("\nEstimated observation parameters:\n")
  print(round(as.data.frame(x$observationparameters), digits))
  
  cat("\nEstimated dwell-time parameters:\n")
  print(round(as.data.frame(x$dwellparameters), digits))
  
  cat("\nTransition probability matrix:\n")
  print(round(x$Pi, digits))
  
  invisible(x)
}

#' @exportS3Method summary HMMHSMM_HSMM
summary.HMMHSMM_HSMM <- function(object, ...) {
  s <- object
  class(s) <- "summary.HMMHSMM_HSMM"
  s
}

#' @exportS3Method print summary.HMMHSMM_HSMM
print.summary.HMMHSMM_HSMM <- function(x, digits = 4, ...) {
  final_loglik <- x$loglikelihoods[length(x$loglikelihoods)]
  
  cat("Summary of Fitted Hidden Semi-Markov Model\n")
  cat("===========================================\n\n")
  if (!is.null(x$call)) {
    cat("Call:\n")
    print(x$call)
    cat("\n")
  }
  cat(sprintf("Observation distribution: %s\n", x$obsdist))
  cat(sprintf("Dwell distribution: %s%s\n", x$dwelldist, if (isTRUE(x$shift)) " (shifted)" else ""))
  cat(sprintf("States (J): %d\n", x$J))
  cat(sprintf("Observations (n): %d\n\n", x$n))
  
  cat("Model fit:\n")
  cat(sprintf("  Log-likelihood: %s\n", format(final_loglik, digits = digits)))
  cat(sprintf("  AIC:            %s\n", format(x$AIC, digits = digits)))
  cat(sprintf("  BIC:            %s\n", format(x$BIC, digits = digits)))
  cat(sprintf("  Converged:      %s (%d iterations)\n\n", x$converged, length(x$loglikelihoods)))
  
  cat("Estimated observation parameters:\n")
  print(round(as.data.frame(x$observationparameters), digits))
  
  cat("\nEstimated dwell-time parameters:\n")
  print(round(as.data.frame(x$dwellparameters), digits))
  
  cat("\nTransition probability matrix:\n")
  print(round(x$Pi, digits))
  
  cat("\nStationary distribution:\n")
  print(round(x$delta, digits))
  
  cat("\nUse confintHSMM() for confidence intervals.\n")
  invisible(x)
}

#' @exportS3Method logLik HMMHSMM_HSMM
logLik.HMMHSMM_HSMM <- function(object, ...) {
  val <- object$loglikelihoods[length(object$loglikelihoods)]
  df <- (object$AIC + 2 * val) / 2
  attr(val, "df") <- df
  attr(val, "nobs") <- object$n
  class(val) <- "logLik"
  val
}

#' @exportS3Method coef HMMHSMM_HSMM
coef.HMMHSMM_HSMM <- function(object, ...) {
  list(observationparameters = object$observationparameters,
       dwellparameters = object$dwellparameters,
       Pi = object$Pi, delta = object$delta)
}

#' @exportS3Method nobs HMMHSMM_HSMM
nobs.HMMHSMM_HSMM <- function(object, ...) object$n