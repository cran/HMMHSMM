\name{findmleHMMnostarting}
\alias{findmleHMMnostarting}
\title{Multiple Initialization Maximum Likelihood Estimation for Hidden Markov Models}
\description{
Fits a Hidden Markov Model (HMM) by repeatedly initializing observation and transition parameters and selecting the fit with the highest log-likelihood. This approach helps avoid convergence to poor local optima. For distributions registered with a \code{restart_sampler} (see \code{\link{register_obsdist}}; currently only the generalized extreme value distribution, \code{"gev"}), starting values are generated from repeated maximum likelihood fits on random data subsets instead.
}
\usage{
findmleHMMnostarting(J, x, obsdist, no.initials = 50, EM = FALSE,
                     verbose = TRUE, seed = NULL, num.workers = NULL, ...)
}
\arguments{
\item{J}{Integer. The number of hidden states in the HMM. Must be strictly greater than 1.}
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}
\item{obsdist}{Character string naming the observation distribution to use.
  Any distribution registered via \code{\link{register_obsdist}} is
  accepted; call \code{\link{list_obsdists}} to see everything currently
  available. Fifteen distributions are registered by default: \code{"norm"},
  \code{"pois"}, \code{"weibull"}, \code{"zip"}, \code{"nbinom"},
  \code{"zinb"}, \code{"exp"}, \code{"gamma"}, \code{"lnorm"}, \code{"gev"},
  \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
\item{no.initials}{Integer. The number of random initializations to attempt, a positive integer. Defaults to 50.}
\item{EM}{Logical. If \code{TRUE}, uses an EM-based semi-Markov approximation for estimation.
If \code{FALSE}, maximizes the likelihood directly using \code{nlm}. Defaults to \code{FALSE}. For \code{obsdist = "gev"} a warning recommends \code{EM = TRUE}, since direct maximisation is slow for this distribution.}
\item{verbose}{Logical. If \code{TRUE}, progress messages are printed to the console. Default is \code{TRUE}.}
\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
\item{num.workers}{Integer. Number of parallel worker processes to use,
      passed to \code{future::plan(multisession, workers = num.workers)}.
      If not specified, inferred as one less than the number of available
      cores, but never less than 1 (so a single-core machine still uses
      one worker rather than failing).}
\item{...}{Further arguments to be passed to \code{\link{findmleHMM}} in the case of \code{EM=TRUE}.}
}
\value{
An object of class \code{"HMMHSMM_HMM"} (see \code{\link{findmleHMM}}),
corresponding to the best fit across all initializations. Underneath, it is
a list containing:
\item{estimate}{List of estimated HMM parameters, including state-dependent observation parameters and transition probabilities.}
\item{loglik}{The maximized log-likelihood value.}
\item{AIC}{The Akaike Information Criterion for the fitted model.}
\item{BIC}{Bayesian Information Criteria for the fitted model.}
\item{obsdist}{The observation distribution used, as supplied.}
\item{J}{The number of states, as supplied.}
\item{n}{The number of observations in \code{x}.}
\item{EM}{The fitting method used, as supplied.}
\item{call}{The matched call used to produce the winning \code{\link{findmleHMM}} fit.}
}
\details{
This function automates multiple trials of \code{\link{findmleHMM}} with randomized starting values, returning the fit that achieves the highest log-likelihood.
\itemize{
  \item For most observation distributions, starting values are generated via \code{clusterHMM}.
  \item For distributions registered with a \code{restart_sampler} (currently only \code{"gev"}), starting values are drawn instead from repeated fits of \code{evd::fgev} on random data segments. Up to 20,000 attempts are made, and a warning is issued if fewer than 1000 valid estimates are obtained.
}
During each iteration:
\enumerate{
  \item Observation parameters are perturbed slightly to encourage exploration.
  \item A transition matrix \code{Pi} is drawn from a random uniform distribution with added self-transition bias.
  \item The HMM is estimated via \code{\link{findmleHMM}}.
  \item If the resulting log-likelihood exceeds the current best, the model is updated.
}
At the end of all iterations, the best-fitting model is returned. If every
attempt across every initialization fails to converge, the function raises
an error rather than returning an unusable result.
When fitting is parallelised, a custom observation distribution registered
only in the calling session is automatically re-registered inside each
worker process the first time it is needed (see \code{\link{register_obsdist}}).
When \code{verbose = TRUE}, iteration numbers and error messages are displayed during the fitting process.
}
\examples{
set.seed(123)
J <- 3
Pi <- matrix(c(0.7, 0.2, 0.1,
               0.1, 0.8, 0.1,
               0.2, 0.3, 0.5), nrow = 3, byrow = TRUE)
obspar <- list(mean = c(-2, 0, 3),
               sd   = c(0.5, 1, 1.5))
x <- generateHMM(n = 200, J = J, Pi = Pi, obsdist = "norm", obspar = obspar)$x

\donttest{
fit <- findmleHMMnostarting(J = J, x = x, obsdist = "norm",
                            no.initials = 30)

fit
fit$loglik
fit$estimate

fit_silent <- findmleHMMnostarting(J = J, x = x, obsdist = "norm",
                                   no.initials = 30, verbose = FALSE)
}
}
\seealso{
\code{\link{findmleHMM}} for fitting an HMM with user-supplied starting values.
\code{\link{generateHMM}} for simulating HMM data.
\code{\link{findmleHSMMnostarting}} for the non-initialised estimation of hidden semi-Markov models.
\code{\link{register_obsdist}} for adding custom observation distributions.
}
\author{
Aimee Cody
}