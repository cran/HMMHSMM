\name{generateHSMM}
\alias{generateHSMM}
\title{Generate Data from a Hidden Semi-Markov Model}
\description{
Simulates observations and hidden states from a Hidden Semi-Markov Model (HSMM) with specified observation and dwell time distributions.
}
\usage{
generateHSMM(n, J, obsdist, dwelldist, obspar, dwellpar, Pi,
             delta = NULL, simtype = "nobs", shift = FALSE, seed = NULL)
}
\arguments{
\item{n}{Integer. The number of observations to generate (if \code{simtype = "nobs"}) or the number of state visits (sojourns) to generate (if \code{simtype = "nseq"}), in which case the number of observations depends on the realised dwell times.}

\item{J}{Integer. The number of hidden states in the model.}

\item{obsdist}{Character string naming the observation distribution to use.
  Any distribution registered via \code{\link{register_obsdist}} is
  accepted; call \code{\link{list_obsdists}} to see everything currently
  available. Fifteen distributions are registered by default: \code{"norm"},
  \code{"pois"}, \code{"weibull"}, \code{"zip"}, \code{"nbinom"},
  \code{"zinb"}, \code{"exp"}, \code{"gamma"}, \code{"lnorm"}, \code{"gev"},
  \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}

\item{dwelldist}{Character string naming the dwell-time distribution to
  use. Any distribution registered via \code{\link{register_dwelldist}} is
  accepted; call \code{\link{list_dwelldists}} to see everything currently
  available. Five distributions are registered by default: \code{"pois"},
  \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}.}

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

\item{dwellpar}{List. Parameters for the dwell time distribution, plus a
  \code{shift} component (see \code{shift} below). Required parameters
  depend on \code{dwelldist}; for any registered distribution these can be
  found via \code{names(get_dwelldist(dwelldist)$params)}. For the five
  built-in dwell distributions:
  \itemize{
    \item \code{pois}: \code{lambda}
    \item \code{nbinom}: \code{size}, \code{mu}
    \item \code{geom}: \code{prob}
    \item \code{gamma}: \code{shape}, \code{rate}
    \item \code{logarithmic}: \code{prob}
  }
  Each parameter (including \code{shift}) should be a vector of length \code{J} with values for each state.
}

\item{Pi}{Matrix. The \code{J x J} transition probability matrix between states. Rows must sum to 1, and the diagonal must be zero because staying in a state is modelled by the dwell-time distribution.}

\item{delta}{Numeric vector of length \code{J}. The initial state distribution. If \code{NULL}, the stationary distribution is computed from \code{Pi}.}

\item{simtype}{Character string. Either "nobs" (generate \code{n} observations) or "nseq" (generate \code{n} state sequences). Default is "nobs".}

\item{shift}{Logical. If \code{TRUE}, uses the shift parameter from \code{dwellpar}. If \code{FALSE} and no shift is provided in \code{dwellpar}, sets shift to 1 for all states. Default is \code{FALSE}.}

\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
}
\value{
A list containing:
\item{states}{Numeric vector of the simulated hidden state sequence.}
\item{x}{Numeric vector of the simulated observations.}
\item{N}{Integer. The number of observations generated.}
}
\details{
This function simulates data from a Hidden Semi-Markov Model where:
\itemize{
  \item Hidden states follow a Markov chain with transition matrix \code{Pi}
  \item Each state has an associated dwell time distribution that determines how long the process remains in that state
  \item Observations are generated from state-dependent distributions
}

Observation and dwell-time distributions are looked up in internal
registries rather than hard-coded; the distributions listed under
\code{obsdist} and \code{dwelldist} above are registered when the package
loads, and \code{\link{register_obsdist}}/\code{\link{register_dwelldist}}
can add further distributions (built-in or user-defined) without modifying
package code.

When \code{simtype = "nobs"}, the function generates exactly \code{n} observations. When \code{simtype = "nseq"}, it generates \code{n} state sequences and the total number of observations depends on the realized dwell times.
}
\examples{
# Example with 3 states, normal observations, Poisson dwell times
J <- 3
# HSMM transition matrix
Pi <- matrix(c(0.0, 0.6, 0.4,
               0.5, 0.0, 0.5,
               0.3, 0.7, 0.0), nrow = 3, byrow = TRUE)

# Observation parameters (normal distribution)
obspar <- list(
  mean = c(-2, 0, 3),
  sd = c(1, 1.5, 2)
)

# Dwell time parameters (Poisson distribution)
dwellpar <- list(
  lambda = c(3, 5, 4)
)

# Generate 100 observations
sim_data <- generateHSMM(n = 100, J = J, obsdist = "norm", dwelldist = "pois",
                        obspar = obspar, dwellpar = dwellpar, Pi = Pi)

# View the results
head(sim_data$x)        # observations
head(sim_data$states)   # hidden states
sim_data$N              # total number of observations
}
\seealso{
\code{\link{generateHMM}} for Hidden Markov Models.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}} for
adding custom distributions.
}
\author{
Aimee Cody
}