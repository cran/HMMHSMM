\name{register_obsdist}
\alias{register_obsdist}
\alias{get_obsdist}
\alias{list_obsdists}
\title{Register and Query Custom Observation Distributions}
\description{
\code{HMMHSMM} looks up every observation distribution (\code{obsdist} argument
throughout the package, e.g. \code{"norm"}, \code{"gev"}) in an internal registry
rather than hard-coding a fixed list. \code{register_obsdist} adds a new
distribution to that registry, so it becomes available to \code{\link{findmleHMM}},
\code{\link{findmleHSMM}}, \code{\link{generateHMM}}, \code{\link{generateHSMM}},
and every other function that takes an \code{obsdist} argument, without editing
any package code. \code{get_obsdist} and \code{list_obsdists} inspect the
registry's current contents.
}
\usage{
register_obsdist(name, params, dfun, rfun, init_fun,
                  restart_sampler = NULL, reest_fun = NULL, pfun = NULL)

get_obsdist(name)

list_obsdists()
}
\arguments{
\item{name}{Character string. The name used to refer to this distribution
  elsewhere in the package (e.g. as the \code{obsdist} argument to
  \code{\link{findmleHMM}}).}
\item{params}{A named list giving each parameter of the distribution and how
  it should be transformed onto an unconstrained scale for optimisation.
  Each entry must be one of \code{"identity"} (unconstrained already, e.g. a
  normal mean), \code{"log"} (must stay positive, e.g. a standard deviation),
  or \code{"logit"} (must stay in \eqn{(0,1)}, e.g. a zero-inflation
  probability). The order of \code{params} determines the order states are
  sorted in by \code{clusterHMM} (by the first parameter listed) and
  the order parameters are packed in internally (e.g. by
  \code{\link{HMMVarianceMatrix}}).}
\item{dfun}{Density function with signature \code{function(x, par, log = TRUE)},
  where \code{par} is a named list holding one value for each entry in
  \code{params}. Should return the log-density when \code{log = TRUE} (the
  default used throughout the package) and the density otherwise. Must be
  vectorised over \code{x}.}
\item{rfun}{Random-generation function with signature \code{function(n, par)},
  returning \code{n} draws from the distribution given parameters \code{par}.
  Used by \code{\link{generateHMM}} and \code{\link{generateHSMM}}.}
\item{init_fun}{Function with signature \code{function(cluster_x)} that
  produces a reasonable starting parameter list (one value per entry in
  \code{params}) from a vector of data believed to belong to a single state.
  Used by \code{clusterHMM}/\code{clusterHSMM} (internal) for
  cluster-based starting values.}
\item{restart_sampler}{Optional. For distributions where clustering-based
  starting values are unreliable (currently used only by \code{"gev"}), a
  function with signature \code{function(x, J, ...)} that returns a closure
  \code{function(J)} which, when called, draws a fresh set of \code{J}
  plausible starting parameter values (e.g. by fitting the distribution to
  random segments of \code{x} and resampling the fits). Used by \code{\link{findmleHMMnostarting}} and
  \code{\link{findmleHSMMnostarting}} in place of clustering when supplied.}
\item{reest_fun}{Optional. The EM M-step update for this distribution, with
  signature \code{function(x, wt, J)}, where \code{wt} is a matrix of
  per-observation, per-state posterior weights. Should return a named list
  with one updated value per entry in \code{params}. If omitted, model
  fitting falls back to a generic numerical weighted-MLE update
  (\code{generic_weighted_mle}, internal) built from \code{dfun} and
  \code{init_fun}, which is slower but requires no extra code from the
  user.}
\item{pfun}{Optional. The cumulative distribution function, with signature
  \code{function(x, par)}. Required only by \code{\link{residualsHMM}} and
  \code{\link{residualsHSMM}} for computing ordinary (probability-integral-
  transform) residuals; omit it if you don't need residual diagnostics for
  this distribution.}
}
\details{
Registering a distribution under a \code{name} that is already registered
overwrites the existing entry and issues a warning; this includes the
15 distributions that ship with the package (\code{"norm"}, \code{"pois"},
\code{"weibull"}, \code{"zip"}, \code{"nbinom"}, \code{"zinb"}, \code{"exp"},
\code{"gamma"}, \code{"lnorm"}, \code{"gev"}, \code{"ZInormal"},
\code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}), which are registered when the package is loaded.

When fitting is parallelised across multiple worker processes (as in
\code{\link{findmleHMMnostarting}}, \code{\link{findmleHSMMnostarting}},
\code{\link{confintHMM}}, and \code{\link{confintHSMM}}), a distribution
registered only in the calling session is automatically re-registered inside
each worker process the first time it's needed, so custom distributions work
correctly under parallel fitting without any extra steps.

Functions supplied here are copied to the worker processes, so they should be self-contained: avoid relying on helper objects that exist only in your global environment (define such helpers inside the function, or in an installed package).
}
\value{
\code{register_obsdist} is called for its side effect and returns
\code{NULL} invisibly.

\code{get_obsdist} returns the named list stored for \code{name} (with
elements \code{params}, \code{dfun}, \code{rfun}, \code{init_fun},
\code{restart_sampler}, \code{reest_fun}, \code{pfun}), or raises an
informative error if \code{name} is not registered.

\code{list_obsdists} returns a sorted character vector of every currently
registered distribution name.
}
\examples{
# A Laplace (double-exponential) distribution, not built into the package
dlaplace <- function(x, mu, b, log = FALSE) {
  d <- -abs(x - mu) / b - log(2 * b)
  if (log) d else exp(d)
}
rlaplace <- function(n, mu, b) {
  u <- runif(n) - 0.5
  mu - b * sign(u) * log(1 - 2 * abs(u))
}

register_obsdist(
  "laplace",
  params   = list(mu = "identity", b = "log"),
  dfun     = function(x, par, log = TRUE) dlaplace(x, par$mu, par$b, log = log),
  rfun     = function(n, par) rlaplace(n, par$mu, par$b),
  init_fun = function(cluster_x) list(mu = median(cluster_x),
                                       b = mean(abs(cluster_x - median(cluster_x))))
)

"laplace" \%in\% list_obsdists()

# now usable anywhere obsdist is accepted, e.g.:
Pi <- matrix(c(0.9, 0.1, 0.15, 0.85), 2, 2, byrow = TRUE)
obspar <- list(mu = c(0, 10), b = c(1, 2))
sim <- generateHMM(200, J = 2, obsdist = "laplace", obspar = obspar, Pi = Pi, seed = 1)
}
\seealso{
\code{\link{register_dwelldist}} for the equivalent registry used for HSMM
dwell-time distributions.
}