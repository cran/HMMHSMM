\name{findmleHSMMnostarting}
\alias{findmleHSMMnostarting}
\title{Fit Hidden Semi-Markov Model (HSMM) Without User-Provided Starting Values}
\description{
Fits a hidden semi-Markov model (HSMM) to a univariate time series by maximum likelihood,
using multiple randomly generated initializations instead of user-provided starting parameters.
The best-fitting model is selected by log-likelihood.
}
\usage{
findmleHSMMnostarting(J, x, obsdist, dwelldist, M = NA, no.initials = 50,
                      verbose = TRUE, seed = NULL, num.workers = NULL, shift = FALSE, ...)
}
\arguments{
  \item{J}{Integer, number of hidden states (must be at least 2).}
  \item{x}{Numeric vector, observed time series, with at least two observations and no missing or infinite values.}
  \item{obsdist}{Character string naming the observation distribution to
    use. Any distribution registered via \code{\link{register_obsdist}} is
    accepted; call \code{\link{list_obsdists}} to see everything currently
    available. Fifteen distributions are registered by default:
    \code{"norm"}, \code{"pois"}, \code{"weibull"}, \code{"zip"},
    \code{"nbinom"}, \code{"zinb"}, \code{"exp"}, \code{"gamma"},
    \code{"lnorm"}, \code{"gev"}, \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
  \item{dwelldist}{Character string naming the dwell-time distribution to
    use. Any distribution registered via \code{\link{register_dwelldist}}
    is accepted; call \code{\link{list_dwelldists}} to see everything
    currently available. Five distributions are registered by default:
    \code{"pois"}, \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}.}
  \item{M}{Integer, truncation parameter for dwell-time distribution (default \code{NA}, computed automatically).}
  \item{no.initials}{Integer, number of random starting values to try (default 50).}
  \item{verbose}{Logical, if \code{TRUE} (default), progress messages are printed to the console.
    Set to \code{FALSE} to suppress informational output.}
  \item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
  \item{num.workers}{Integer. Number of parallel worker processes to use,
      passed to \code{future::plan(multisession, workers = num.workers)}.
      If not specified, inferred as one less than the number of available
      cores, but never less than 1 (so a single-core machine still uses
      one worker rather than failing).}
  \item{shift}{Logical. If \code{TRUE}, a shift (minimum dwell time) is also estimated for each state, and is used
      when initialising the starting values and in every fit. Default is \code{FALSE}, which fixes all shifts at 1.}

  \item{...}{Further arguments to pass to \code{\link{findmleHSMM}}, such as \code{maxiter} and \code{tol}.}
}
\details{
This function automates parameter initialization by sampling plausible random
values for state-dependent observation parameters, dwell-time parameters,
initial distribution \eqn{\delta}, and transition matrix \eqn{\Pi}.
It repeatedly calls \code{\link{findmleHSMM}} with these initializations,
and retains the model with the highest log-likelihood. If every attempt
across every initialization fails to converge, the function raises an
error rather than returning an unusable result.
For observation distributions registered with a \code{restart_sampler}
(see \code{\link{register_obsdist}}; currently only \code{obsdist = "gev"}),
initial values are obtained instead via repeated calls to \code{evd::fgev}
on random data segments until a sufficient number of estimates are
collected; since clustering is skipped in this case, dwell-time starting
values are instead derived from synthetic durations via the dwell
distribution's own initializer.
When fitting is parallelised, a custom observation or dwell distribution
registered only in the calling session is automatically re-registered
inside each worker process the first time it is needed (see
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}}).
}
\value{
An object of class \code{"HMMHSMM_HSMM"} (see \code{\link{findmleHSMM}}),
corresponding to the best fit across all initializations. Underneath, it is
a list containing:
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
\item{shift}{The \code{shift} setting used by the winning fit.}
\item{M}{The maximum dwell time used.}
\item{converged}{Logical. Whether the winning fit's EM algorithm converged.}
\item{call}{The matched call used to produce the winning \code{\link{findmleHSMM}} fit.}
}
\examples{
set.seed(321)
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
sim <- generateHSMM(n = 200, J = J, obsdist = "norm",
                    dwelldist = "pois", obspar = obspar,
                    dwellpar = dwellpar, Pi = Pi)
\donttest{fit <- findmleHSMMnostarting(J = J, x = sim$x,
                                       obsdist = "norm", dwelldist = "pois",
                                       M = 100, no.initials = 30)
fit
fit$observationparameters
fit$dwellparameters
fit$Pi
fit$delta
fit$loglikelihoods
}
}
\seealso{
\code{\link{findmleHSMM}}, for fitting an HSMM with user-supplied initial values.
\code{\link{generateHSMM}}, for simulating HSMM data.
\code{\link{findmleHMMnostarting}}, for the non-initialised estimation of hidden Markov models.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}}, for
adding custom distributions.
}
\author{Aimee Cody}