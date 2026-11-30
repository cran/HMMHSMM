\name{generateHMM}
\alias{generateHMM}
\title{Generate Data from a Hidden Markov Model}
\description{
Simulates observations and hidden states from a Hidden Markov Model (HMM) with specified observation distributions.
}
\usage{
generateHMM(n, J, obsdist, obspar, Pi, delta = NULL, seed = NULL)
}
\arguments{
\item{n}{Integer. The number of observations to generate.}
\item{J}{Integer. The number of hidden states in the model.}
\item{obsdist}{Character string naming the observation distribution to use.
  Any distribution registered via \code{\link{register_obsdist}} is
  accepted; call \code{\link{list_obsdists}} to see everything currently
  available. Fifteen distributions are registered by default: \code{"norm"},
  \code{"pois"}, \code{"weibull"}, \code{"zip"}, \code{"nbinom"},
  \code{"zinb"}, \code{"exp"}, \code{"gamma"}, \code{"lnorm"}, \code{"gev"},
  \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
\item{obspar}{List. Parameters for the observation distribution. Required
  parameters depend on \code{obsdist}; for any registered distribution
  these can be found via \code{names(get_obsdist(obsdist)$params)}. For
  the fifteen built-in distributions:
  \itemize{
    \item \code{norm}: \code{mean}, \code{sd}
    \item \code{pois}: \code{lambda}
    \item \code{weibull}: \code{scale}, \code{shape}
    \item \code{zip}: \code{lambda}, \code{pi}
    \item \code{nbinom}: \code{size}, \code{mu}
    \item \code{zinb}: \code{size}, \code{pi}, \code{mu}
    \item \code{exp}: \code{rate}
    \item \code{gamma}: \code{shape}, \code{rate}
    \item \code{lnorm}: \code{meanlog}, \code{sdlog}
    \item \code{gev}: \code{loc}, \code{scale}, \code{shape}
    \item \code{ZInormal}: \code{mean}, \code{pi}, \code{sd}
    \item \code{ZIgamma}: \code{shape}, \code{pi}, \code{rate}
    \item \code{t}: \code{mu}, \code{sigma}, \code{df}
    \item \code{logis}: \code{location}, \code{scale}
    \item \code{bern}: \code{prob}
  }
  Each parameter should be a vector of length \code{J} with values for each state.
}
\item{Pi}{Matrix. The \code{J x J} transition probability matrix between states. Rows must sum to 1.}
\item{delta}{Numeric vector of length \code{J}. The initial state distribution. If \code{NULL}, the stationary distribution is computed from \code{Pi}.}
\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
}
\value{
A list containing:
\item{x}{Numeric vector of the simulated observations.}
\item{state}{Numeric vector of the simulated hidden state sequence.}
}
\details{
This function simulates data from a Hidden Markov Model where:
\itemize{
  \item Hidden states follow a discrete-time Markov chain with transition matrix \code{Pi}
  \item At each time step, observations are generated from state-dependent distributions
}
Observation distributions are looked up in an internal registry rather than
hard-coded; the fifteen distributions listed under \code{obsdist} above are
registered when the package loads, and \code{\link{register_obsdist}} can add
further distributions (built-in or user-defined) without modifying package
code.
The initial state is sampled according to the initial distribution \code{delta}. If \code{delta} is not provided, it is computed as the stationary distribution of the Markov chain defined by \code{Pi}.
}
\examples{
# Example with 3 states, normal observations
J <- 3
# HMM transition matrix
Pi <- matrix(c(0.8, 0.15, 0.05,
               0.1, 0.7,  0.2,
               0.2, 0.3,  0.5), nrow = 3, byrow = TRUE)
# Observation parameters (normal distribution)
obspar <- list(
  mean = c(-2, 0, 3),
  sd = c(0.5, 1, 1.5)
)
# Generate 200 observations
sim_data <- generateHMM(n = 200, J = J, obsdist = "norm",
                       obspar = obspar, Pi = Pi)
# View the results
head(sim_data$x)      # observations
head(sim_data$state)  # hidden states
length(sim_data$x)    # number of observations
}
\seealso{
\code{\link{generateHSMM}} for Hidden Semi-Markov Models.
\code{\link{register_obsdist}} for adding custom observation distributions.
}
\author{
Aimee Cody
}