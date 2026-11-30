\name{localdecodeHMM}
\alias{localdecodeHMM}
\title{Local Decoding for Hidden Markov Models}
\description{
Computes the most likely hidden state sequence for a univariate time series
using a fitted Hidden Markov Model (HMM) object via the forward-backward algorithm.
}
\usage{
localdecodeHMM(x, HMM, obsdist)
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
}
\value{
Numeric vector of length \code{length(x)}, containing the most likely hidden state at each observation, computed via local decoding using the forward-backward algorithm.
}
\details{
This function uses the forward-backward algorithm to compute local state probabilities
from a fitted Hidden Markov Model (HMM). The most probable state at each observation
is returned. The initial state distribution is taken to be the stationary distribution
of the fitted transition matrix \code{Pi}.

Observation distributions are looked up in an internal registry rather than
hard-coded; the fifteen distributions listed under \code{obsdist} above are
registered when the package loads, and \code{\link{register_obsdist}} can add
further distributions (built-in or user-defined) without modifying package
code.
}
\examples{
# Example with 3 states, normal observations
J <- 3

# HMM transition matrix
Pi <- matrix(c(0.8, 0.15, 0.05,
               0.1, 0.7, 0.2,
               0.2, 0.3, 0.5), nrow = 3, byrow = TRUE)

# Observation parameters (normal distribution)
obspar <- list(
  mean = c(-2, 0, 3),
  sd = c(0.5, 1, 1.5)
)

# Simulate HMM data
sim_data <- generateHMM(n = 200, J = J, obsdist = "norm", obspar = obspar, Pi = Pi)

# Fit HMM to simulated data
HMM_fit <- findmleHMM(J = J, x = sim_data$x, obsdist = "norm",
                       obspar = obspar, Pi = Pi, EM = FALSE)

# Compute local decoding
decoded_states <- localdecodeHMM(x = sim_data$x, HMM = HMM_fit, obsdist = "norm")

decoded_states
}
\seealso{
\code{\link{findmleHMM}}, for estimating HMM parameters from data.
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{localdecodeHSMM}}, for local decoding of Hidden Semi-Markov Models.
\code{\link{globaldecodeHMM}}, for global decoding in HMMs.
\code{\link{register_obsdist}}, for adding custom observation distributions.
}
\author{Aimee Cody}