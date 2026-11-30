\name{confintHMM}
\alias{confintHMM}
\title{Bootstrap Confidence Intervals for Hidden Markov Models}
\description{
Computes bootstrap confidence intervals for the parameters of a fitted Hidden Markov Model (HMM). The function resamples data by simulating from the fitted model, refits the HMM repeatedly to the simulated data, and constructs confidence intervals for the state-dependent parameters and the transition probability matrix.
}
\usage{
confintHMM(x, HMM, obsdist, level = 0.95, B = 100, EM = FALSE,
           verbose = TRUE, seed = NULL, num.workers = NULL, ...)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}
\item{HMM}{An object of class \code{"HMMHSMM_HMM"}, as returned by
  \code{\link{findmleHMM}} or \code{\link{findmleHMMnostarting}}.}
\item{obsdist}{Character string naming the observation distribution used
  to fit \code{HMM}. Any distribution registered via
  \code{\link{register_obsdist}} is accepted; call
  \code{\link{list_obsdists}} to see everything currently available.
  Fifteen distributions are registered by default: \code{"norm"},
  \code{"pois"}, \code{"weibull"}, \code{"zip"}, \code{"nbinom"},
  \code{"zinb"}, \code{"exp"}, \code{"gamma"}, \code{"lnorm"}, \code{"gev"},
  \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
\item{level}{Numeric. Confidence level for the intervals, strictly between 0 and 1. Default is \code{0.95}.}
\item{B}{Integer. Number of bootstrap replicates to perform, a positive integer. Default is \code{100}.}
\item{EM}{Logical. Whether to use the EM algorithm during refitting. Default is \code{FALSE}.}
\item{verbose}{Logical. If \code{TRUE}, progress messages are printed to the console. Default is \code{TRUE}.}
\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
\item{num.workers}{Integer. Number of parallel worker processes to use,
      passed to \code{future::plan(multisession, workers = num.workers)}.
      If not specified, inferred as one less than the number of available
      cores, but never less than 1 (so a single-core machine still uses
      one worker rather than failing).}
\item{...}{Any other parameters that may need to be passed to \code{\link{findmleHMM}}, for example \code{tol} or \code{maxiter}.}
}
\value{
A list with three elements:
\item{obspar_CI}{A data frame with columns:
  \code{Parameter}, \code{Estimate}, \code{Lower}, and \code{Upper}, giving bootstrap confidence intervals for the observation distribution parameters.}
\item{Pi_CI}{A list containing:
  \code{Estimate}, the estimated transition matrix from the fitted model;
  \code{Lower}, the lower bounds of the bootstrap confidence intervals for each transition probability;
  \code{Upper}, the corresponding upper bounds.}
\item{bootstrap_samples}{A list containing:
  \code{obspar}, matrix of bootstrap samples for observation parameters;
  \code{Pi}, array of bootstrap samples for transition matrix;
  \code{n_successful}, number of successful bootstrap iterations;
  \code{n_attempts}, total number of attempts made.}
}
\details{
The function uses a parametric bootstrap procedure. Data are simulated from the fitted HMM using \code{\link{generateHMM}}, and parameters are re-estimated with \code{\link{findmleHMM}}. Confidence intervals are then obtained from the empirical quantiles of the bootstrap replicates.
When \code{verbose = TRUE}, the function reports progress. If every bootstrap
replicate fails to converge, the function raises an error rather than
returning an unusable result.
}
\examples{
J <- 2
Pi <- matrix(c(0.9, 0.1,
               0.2, 0.8), nrow = 2, byrow = TRUE)
obspar <- list(lambda = c(2, 7))
sim_data <- generateHMM(n = 1000, J = J, obsdist = "pois", obspar = obspar, Pi = Pi)
HMM_fit <- findmleHMM(J = J, x = sim_data$x, obsdist = "pois",
                      obspar = obspar, Pi = Pi, EM = FALSE)
\donttest{
ci <- confintHMM(x = sim_data$x, HMM = HMM_fit, obsdist = "pois",
                 B = 50, level = 0.9)
ci$obspar_CI
ci$Pi_CI
ci_silent <- confintHMM(x = sim_data$x, HMM = HMM_fit, obsdist = "pois",
                        B = 50, level = 0.9, verbose = FALSE)
}
}
\seealso{
\code{\link{findmleHMM}}, for estimating HMM parameters from data.
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{confintHSMM}}, computing bootstrapped confidence intervals for a hidden semi-Markov model.
\code{\link{register_obsdist}}, for adding custom observation distributions.
}
\author{Aimee Cody}