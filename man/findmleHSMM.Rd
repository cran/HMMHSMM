\name{findmleHSMM}
\alias{findmleHSMM}
\title{Maximum Likelihood Estimation for Hidden Semi-Markov Models}
\description{
Estimates the parameters of a Hidden Semi-Markov Model (HSMM) using the EM algorithm with specified observation and dwell-time distributions.
}
\usage{
findmleHSMM(x, J, M = NA, obsdist, dwelldist, obspar, dwellpar,
            Pi, delta = NULL, maxiter = 100, tol = 1e-05, shift = FALSE,
            verbose = TRUE, seed = NULL)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}

\item{J}{Integer. The number of hidden states in the model. Must be greater than 1.}

\item{M}{Integer. Maximum dwell time to consider for semi-Markov states. Defaults to \code{min(length(x), 1000)} if \code{NA}.}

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

\item{obspar}{List. Parameters for the observation distribution. Each
  parameter must be a vector of length \code{J}, with values for each
  state. Required parameters depend on \code{obsdist}; for any registered
  distribution these can be found via
  \code{names(get_obsdist(obsdist)$params)}. For the fifteen built-in
  distributions:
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
}

\item{dwellpar}{List. Parameters for the dwell-time distribution. Each
  parameter must be a vector of length \code{J}, with values for each
  state. Required parameters depend on \code{dwelldist}; for any
  registered distribution these can be found via
  \code{names(get_dwelldist(dwelldist)$params)}. For the five built-in
  dwell distributions:
  \itemize{
    \item \code{pois}: \code{lambda}
    \item \code{nbinom}: \code{size}, \code{mu}
    \item \code{geom}: \code{prob}
    \item \code{gamma}: \code{shape}, \code{rate}
    \item \code{logarithmic}: \code{prob}
  }
  A \code{shift} component is also used internally (see \code{shift}
  below); it does not need to be supplied unless \code{shift = TRUE}.
}

\item{Pi}{Matrix. The \code{J x J} transition probability matrix between states. Rows must sum to 1, and the diagonal must be zero because staying in a state is modelled by the dwell-time distribution.}

\item{delta}{Numeric vector of length \code{J}. Initial state distribution. If \code{NULL}, the stationary distribution of \code{Pi} is used.}

\item{maxiter}{Integer. Maximum number of EM iterations. Defaults to 100.}

\item{tol}{Numeric. Convergence tolerance for the change in log-likelihood. Defaults to 1e-05.}

\item{shift}{Logical. Indicates whether the dwell-time distribution includes a user-specified shift parameter. If \code{TRUE}, the distribution uses the provided shift parameter. If \code{FALSE}, the dwell-time distribution is automatically shifted by 1. Defaults to \code{FALSE}.}

\item{verbose}{Logical. If \code{TRUE}, progress messages including iteration numbers and log-likelihood values are printed to the console. Default is \code{TRUE}.}

\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
}
\value{
An object of class \code{"HMMHSMM_HSMM"}, which has \code{print}, \code{summary},
\code{logLik}, \code{coef}, and \code{nobs} methods; \code{AIC()} and
\code{BIC()} also work directly on it. Underneath, it is a list containing:
\item{loglikelihoods}{Numeric vector of log-likelihood values across iterations.}
\item{AIC}{Akaike Information Criteria for the fitted model.}
\item{BIC}{Bayesian Information Criteria for the fitted model.}
\item{delta}{Numeric vector. Estimated initial state probabilities.}
\item{Pi}{Matrix. Estimated \code{J x J} transition probability matrix.}
\item{dwellparameters}{List. Estimated dwell-time distribution parameters.}
\item{observationparameters}{List. Estimated observation distribution parameters.}
\item{obsdist}{The observation distribution used, as supplied.}
\item{dwelldist}{The dwell-time distribution used, as supplied.}
\item{J}{The number of states, as supplied.}
\item{n}{The number of observations in \code{x}.}
\item{shift}{The \code{shift} setting used, as supplied.}
\item{M}{The maximum dwell time used.}
\item{converged}{Logical. Whether the EM algorithm converged before \code{maxiter} was reached.}
\item{call}{The matched call used to produce this fit.}
}
\details{
This function fits a Hidden Semi-Markov Model to a sequence of observations using an EM algorithm. At each iteration, the algorithm:
\itemize{
  \item Computes observation probabilities for each state
  \item Calculates dwell-time probabilities and survival functions
  \item Performs a forward-backward-like procedure to estimate expected sufficient statistics
  \item Re-estimates observation and dwell-time parameters
}

Observation and dwell-time distributions are looked up in internal
registries rather than hard-coded; the distributions listed under
\code{obsdist} and \code{dwelldist} above are registered when the package
loads, and \code{\link{register_obsdist}}/\code{\link{register_dwelldist}}
can add further distributions (built-in or user-defined) without modifying
package code. Fitting a custom dwell distribution requires it to be
registered with a \code{reest_fun} (see \code{\link{register_dwelldist}});
custom observation distributions without a \code{reest_fun} fall back to a
generic numerical M-step automatically.

When \code{verbose = TRUE}, the function displays log-likelihood values at each iteration and reports whether convergence was achieved.
}
\examples{

J <- 3
Pi <- matrix(c(0.0, 0.6, 0.4,
               0.5, 0.0, 0.5,
               0.3, 0.7, 0.0), nrow = J, byrow = TRUE)

obspar <- list(
  mean = c(-2, 0, 3),
  sd   = c(1, 1.5, 2)
)

dwellpar <- list(
  lambda = c(3, 5, 4)
)

sim <- generateHSMM(n = 1000, J = J, obsdist = "norm",
                    dwelldist = "pois", obspar = obspar,
                    dwellpar = dwellpar, Pi = Pi)

fit <- findmleHSMM(x = sim$x, J = J, M = 100,
                   obsdist = "norm", dwelldist = "pois",
                   obspar = obspar, dwellpar = dwellpar,
                   Pi = Pi)

fit
fit$observationparameters
fit$dwellparameters
fit$Pi
fit$delta
fit$loglikelihoods

fit_silent <- findmleHSMM(x = sim$x, J = J, M = 100,
                          obsdist = "norm", dwelldist = "pois",
                          obspar = obspar, dwellpar = dwellpar,
                          Pi = Pi, verbose = FALSE)
}

\seealso{
\code{\link{findmleHMM}} for Hidden Markov Model estimation.
\code{\link{generateHSMM}} for simulating HSMM data.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}} for
adding custom distributions.
}
\author{
Aimee Cody
}