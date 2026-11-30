\name{globaldecodeHMM}
\alias{globaldecodeHMM}
\title{Global Decoding for Hidden Markov Models}
\description{
Computes the most likely hidden state sequence for a univariate time series
using a fitted Hidden Markov Model (HMM) via global decoding (Viterbi algorithm).
}
\usage{
globaldecodeHMM(x, HMM, obsdist)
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
A numeric vector of the same length as \code{x}, giving the single most
likely hidden state (an integer from \code{1} to the number of states) at
each time point.
}
\details{
This function implements global decoding for an HMM using the estimated parameters from a fitted model. It calculates the forward probabilities and recursively determines the most probable sequence of hidden states. Global decoding provides the single most likely state sequence, unlike local decoding which gives the most probable state at each time point independently. The initial state distribution is taken to be the stationary distribution of the fitted transition matrix \code{Pi}.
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

# Compute global decoding
decoded_states <- globaldecodeHMM(x = sim_data$x, HMM = HMM_fit, obsdist = "norm")

decoded_states
}
\seealso{
\code{\link{findmleHMM}}, for estimating HMM parameters from data.
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{localdecodeHMM}}, for local decoding of an HMM.
\code{\link{globaldecodeHSMM}}, for global decoding of a hidden semi-Markov model.
\code{\link{register_obsdist}}, for adding custom observation distributions.
}
\author{Aimee Cody}