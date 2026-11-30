\name{globaldecodeHSMM}
\alias{globaldecodeHSMM}
\title{Global Decoding of Hidden Semi-Markov Models}
\description{
Computes the most likely hidden state sequence for a univariate time series
using a fitted Hidden Semi-Markov Model (HSMM) via the Viterbi algorithm.
}
\usage{
globaldecodeHSMM(x, M = NA, HSMM, obsdist, dwelldist, shift = FALSE)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}

\item{M}{Integer. Maximum dwell time to consider for semi-Markov states. Defaults to \code{min(length(x), 1000)} if \code{NA}.}

\item{HSMM}{An object of class \code{"HMMHSMM_HSMM"}, as returned by
  \code{\link{findmleHSMM}} or \code{\link{findmleHSMMnostarting}}.}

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

\item{shift}{Logical. Retained for backward compatibility but not
  currently used: the fitted \code{HSMM}'s own dwell-time shift values
  (\code{HSMM$dwellparameters$shift}) are always used as-is, regardless of
  this argument, since they already correctly reflect how the model was
  fit. Defaults to \code{FALSE}.}

}
\value{
A numeric vector of length \code{length(x)}, giving the most likely hidden state at each observation.
}
\details{
This function computes the global most probable state sequence (Viterbi path) for a
sequence of observations under a Hidden Semi-Markov Model using the parameters contained
in a fitted HSMM object. The function calculates observation log-probabilities, dwell-time
log-probabilities, and forward log-probabilities to determine the Viterbi path.
}
\examples{
J <- 3
Pi <- matrix(c(0.0, 0.6, 0.4,
               0.5, 0.0, 0.5,
               0.3, 0.7, 0.0), nrow = J, byrow = TRUE)

obspar <- list(
  mean = c(4, 2, 6),
  sd   = c(1, 1, 2)
)

dwellpar <- list(
  lambda = c(3, 5, 4)
)

# Simulate HSMM data
sim <- generateHSMM(n = 1000, J = J, obsdist = "norm",
                    dwelldist = "pois", obspar = obspar,
                    dwellpar = dwellpar, Pi = Pi)

# Fit HSMM using the true parameters
HSMM_true <- findmleHSMM(x = sim$x, J = J, M = 100,
                          obsdist = "norm", dwelldist = "pois",
                          obspar = obspar, dwellpar = dwellpar,
                          Pi = Pi)

# Decode states using globaldecodeHSMM
states <- globaldecodeHSMM(x = sim$x, M = 100, HSMM = HSMM_true,
                           obsdist = "norm", dwelldist = "pois")

head(states)
}
\seealso{
\code{\link{findmleHSMM}}, for estimating HSMM parameters from data.
\code{\link{generateHSMM}}, for simulating HSMM data.
\code{\link{localdecodeHSMM}}, for local decoding of HSMM states.
\code{\link{globaldecodeHMM}}, for global decoding hidden Markov models.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}}, for
adding custom distributions.
}
\author{Aimee Cody}