\name{HMMVarianceMatrix}
\alias{HMMVarianceMatrix}
\title{Variance-Covariance Matrix for Hidden Markov Models}
\description{
Computes an approximate variance-covariance matrix of the parameter estimates
from a fitted Hidden Markov Model (HMM) using a numerical Hessian of the log-likelihood.
This function reformulates the HMM as a special case of a Hidden Semi-Markov Model (HSMM)
with geometric dwell-time distributions, and calls \code{\link{HSMMVarianceMatrix}}.
}
\usage{
HMMVarianceMatrix(x, HMM, obsdist, h = 1e-5, method = "central",
                  verbose = TRUE)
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
\item{h}{Numeric. Step size for finite-difference approximation of the Hessian, a positive number.
Default is \code{1e-5}.}
\item{method}{Character string. Method for numerical Hessian computation.
Options are \code{"central"} (default, central differences) or \code{"forward"} (forward differences).}
\item{verbose}{Logical, if \code{TRUE} (default), progress messages are printed to the console.
Set to \code{FALSE} to suppress informational output.}
}
\value{
A square numeric matrix giving the approximate variance-covariance matrix of the state-dependent observation parameters only; the transition probabilities are not included. It has \eqn{J p} rows and columns, where \eqn{J} is the number of states and \eqn{p} is the number of parameters of \code{obsdist}, ordered parameter by parameter (all \eqn{J} values of the first registered parameter, then the second, and so on). Parameters are on the unconstrained (working) scale used for optimisation: a parameter registered as \code{"log"} (for example a scale or standard deviation) appears as its logarithm, and one registered as \code{"logit"} as its logit; \code{"identity"} parameters are unchanged. For \code{obsdist = "gev"} the observation parameters are therefore \code{loc}, \code{log(scale)}, \code{shape}. The matrix is the inverse of the observed information (the negative Hessian of the log-likelihood), adjusted to be positive-definite.
}
\details{
This function is a wrapper around \code{\link{HSMMVarianceMatrix}}, treating an HMM
as a special case of an HSMM with geometric dwell-time distributions. The Hessian is
computed numerically, inverted, and adjusted for positive-definiteness to provide
a variance-covariance matrix for the estimated parameters.
}
\examples{
# Example with 2-state Normal HMM
J <- 2
Pi <- matrix(c(0.9, 0.1,
               0.2, 0.8), nrow = 2, byrow = TRUE)
delta <- c(0.5, 0.5)
obspar <- list(mean = c(0, 3), sd = c(1, 1))
# Simulate data
sim_data <- generateHMM(n = 100, J = J, obsdist = "norm",
                        obspar = obspar, Pi = Pi, delta = delta)
# Fit HMM
HMM_fit <- findmleHMM(x = sim_data$x, J = J,
                      obsdist = "norm", obspar = obspar,
                      Pi = Pi, delta = delta)
# Compute variance-covariance matrix
vcov_matrix <- HMMVarianceMatrix(x = sim_data$x, HMM = HMM_fit,
                                 obsdist = "norm")
vcov_matrix
}
\seealso{
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{HSMMVarianceMatrix}}, for the general hidden semi-Markov case.
\code{\link{confintHMM}}, for bootstrap confidence intervals of HMM parameters. \cr
\code{\link{findmleHMM}}, for fitting Hidden Markov Models.
\code{\link{register_obsdist}}, for adding custom observation distributions.
}
\author{Aimee Cody}