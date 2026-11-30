\name{HSMMVarianceMatrix}
\alias{HSMMVarianceMatrix}
\title{Variance-Covariance Matrix for Hidden Semi-Markov Models}
\description{
Computes an approximate variance-covariance matrix of the parameter estimates
from a fitted Hidden Semi-Markov Model (HSMM) using a numerical Hessian of the log-likelihood.
The Hessian is inverted and adjusted to ensure positive-definiteness, providing
an estimate of parameter uncertainty.
}
\usage{
HSMMVarianceMatrix(x, HSMM, M = NA, obsdist, dwelldist,
                   h = 1e-5, method = "central", verbose = TRUE)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}
\item{HSMM}{An object of class \code{"HMMHSMM_HSMM"}, as returned by
  \code{\link{findmleHSMM}} or \code{\link{findmleHSMMnostarting}}.}
\item{M}{Integer. Maximum dwell time to consider for semi-Markov states, or \code{NA}.
If \code{NA}, defaults to \code{min(length(x), 1000)}.}
\item{obsdist}{Character string naming the observation distribution used
  to fit \code{HSMM}. Any distribution registered via
  \code{\link{register_obsdist}} is accepted; call
  \code{\link{list_obsdists}} to see everything currently available.
  Fifteen distributions are registered by default: \code{"norm"},
  \code{"pois"}, \code{"weibull"}, \code{"zip"}, \code{"nbinom"},
  \code{"zinb"}, \code{"exp"}, \code{"gamma"}, \code{"lnorm"}, \code{"gev"},
  \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
\item{dwelldist}{Character string naming the dwell-time distribution used
  to fit \code{HSMM}. Any distribution registered via
  \code{\link{register_dwelldist}} is accepted; call
  \code{\link{list_dwelldists}} to see everything currently available.
  Five distributions are registered by default: \code{"pois"},
  \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}.}
\item{h}{Numeric. Step size for finite-difference approximation of the Hessian, a positive number.
Default is \code{1e-5}.}
\item{method}{Character string. Method for numerical Hessian computation.
Options are \code{"central"} (default, central differences) or \code{"forward"} (forward differences).}
\item{verbose}{Logical, if \code{TRUE} (default), progress messages are printed to the console.
Set to \code{FALSE} to suppress informational output.}
}
\value{
A square numeric matrix giving the approximate variance-covariance matrix of the observation parameters followed by the dwell-time parameters; the transition probabilities, the initial distribution and the dwell \code{shift} are not included. It has \eqn{J (p_o + p_d)} rows and columns, where \eqn{J} is the number of states and \eqn{p_o}, \eqn{p_d} are the numbers of parameters of \code{obsdist} and \code{dwelldist}. Parameters are ordered parameter by parameter (all \eqn{J} values of the first registered parameter, then the second, and so on), observation parameters first. Parameters are on the unconstrained (working) scale used for optimisation: a parameter registered as \code{"log"} (for example a scale or standard deviation) appears as its logarithm, and one registered as \code{"logit"} as its logit; \code{"identity"} parameters are unchanged. For \code{obsdist = "gev"} the observation parameters are therefore \code{loc}, \code{log(scale)}, \code{shape}. The matrix is the inverse of the observed information (the negative Hessian of the log-likelihood), adjusted to be positive-definite. Row and column names identify each parameter.
}
\details{
This function approximates the observed Fisher information for an HSMM by
numerically differentiating the log-likelihood with respect to the model parameters.
The resulting Hessian is inverted to obtain a variance-covariance matrix.
Since numerical Hessians can yield non-positive-definite matrices due to
rounding error or flat likelihood surfaces, the eigenvalues are adjusted
to enforce positive-definiteness.
}
\examples{
# Example with 2-state Normal HSMM
J <- 2
Pi <- matrix(c(0, 1,
               1, 0), nrow = 2, byrow = TRUE)
obspar <- list(mean = c(0, 3), sd = c(1, 1))
dwellpar <- list(lambda = c(5, 7))
# Simulate data
sim_data <- generateHSMM(n = 100, J = J, obsdist = "norm",
                         dwelldist = "pois", obspar = obspar,
                         dwellpar = dwellpar, Pi = Pi)
# Fit HSMM
HSMM_fit <- findmleHSMM(x = sim_data$x, J = J, M = 50,
                        obsdist = "norm", dwelldist = "pois",
                        obspar = obspar, dwellpar = dwellpar, Pi = Pi)
# Compute variance-covariance matrix
vcov_matrix <- HSMMVarianceMatrix(x = sim_data$x, HSMM = HSMM_fit,
                                  obsdist = "norm", dwelldist = "pois",
                                  M = 50)
vcov_matrix
}
\seealso{
\code{\link{generateHSMM}}, for simulating HSMM data.
\code{\link{findmleHSMM}}, for fitting Hidden Semi-Markov Models.
\code{\link{HMMVarianceMatrix}}, for numerically computing the variance-covariance matrix of a fitted hidden Markov model.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}}, for
adding custom distributions.
}
\author{Aimee Cody}