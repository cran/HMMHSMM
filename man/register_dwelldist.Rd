\name{register_dwelldist}
\alias{register_dwelldist}
\alias{get_dwelldist}
\alias{list_dwelldists}
\title{Register and Query Custom Dwell-Time Distributions}
\description{
The HSMM (Hidden Semi-Markov Model) side of the package looks up every
dwell-time distribution (\code{dwelldist} argument, e.g. \code{"pois"},
\code{"geom"}) in an internal registry, mirroring
\code{\link{register_obsdist}} for observation distributions.
\code{register_dwelldist} adds a new dwell-time distribution, making it
available to \code{\link{findmleHSMM}}, \code{\link{generateHSMM}}, and every
other function that takes a \code{dwelldist} argument. \code{get_dwelldist}
and \code{list_dwelldists} inspect the registry's current contents.
}
\usage{
register_dwelldist(name, params, dfun, rfun, init_fun,
                    reest_fun = NULL, survivor_fun = NULL)

get_dwelldist(name)

list_dwelldists()
}
\arguments{
\item{name}{Character string. The name used to refer to this distribution
  elsewhere in the package (e.g. as the \code{dwelldist} argument to
  \code{\link{findmleHSMM}}).}
\item{params}{A named list giving each parameter of the distribution and how
  it should be transformed onto an unconstrained scale for optimisation, as
  for \code{\link{register_obsdist}} (\code{"identity"}, \code{"log"}, or
  \code{"logit"}). Do not include \code{shift} in \code{params}: it is
  handled separately by \code{init_fun}/\code{reest_fun}, since it is
  integer-valued and estimated via discrete search rather than continuous
  optimisation.}
\item{dfun}{Probability mass function with signature
  \code{function(u, par, log = TRUE)}, where \code{par} is a named list
  holding one value for each entry in \code{params} plus \code{par$shift}.
  Dwell times are supported on integers \code{shift, shift+1, ...}, so
  \code{dfun} should typically evaluate the unshifted distribution at
  \code{u - par$shift}. Must be vectorised over \code{u}.}
\item{rfun}{Random-generation function with signature \code{function(n, par)},
  returning \code{n} dwell-time draws (already including the shift). Used by
  \code{\link{generateHSMM}}.}
\item{init_fun}{Function with signature \code{function(durations, shift)}
  that produces starting values from a vector of observed dwell durations.
  \code{shift} is the logical flag passed to \code{\link{findmleHSMM}}: when
  \code{FALSE}, \code{init_fun} should fix \code{shift} at \code{1}; when
  \code{TRUE}, it should estimate a starting shift from \code{durations} as
  well. Must return a named list with one value per entry in \code{params},
  plus \code{shift}.}
\item{reest_fun}{Optional. The EM M-step update for this dwell distribution,
  with signature \code{function(eta_matrix, J, shift)}, where
  \code{eta_matrix} holds expected dwell-duration counts per state. Should
  return a named list with one updated value per entry in \code{params},
  plus \code{shift}. Unlike \code{\link{register_obsdist}}'s \code{reest_fun},
  there is no generic fallback for dwell distributions -- the M-step is
  distribution-specific enough that \code{\link{findmleHSMM}} raises a clear
  error if \code{reest_fun} is missing and model fitting (rather than only
  simulation) is attempted.}
\item{survivor_fun}{Optional, currently reserved. Accepted and validated but
  not read anywhere else in the package: survival probabilities are always
  computed generically from \code{dfun} by cumulative summation. Included
  for forward compatibility only.}
}
\details{
As with \code{\link{register_obsdist}}, registering a distribution under a
\code{name} that is already registered overwrites the existing entry and
issues a warning; this includes the five dwell distributions that ship with
the package (\code{"pois"}, \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}), registered when
the package is loaded.

A dwell distribution registered without \code{reest_fun} can still be used
for simulation (\code{\link{generateHSMM}}) and decoding
(\code{\link{globaldecodeHSMM}}, \code{\link{localdecodeHSMM}}), which don't
require an M-step; only model fitting via \code{\link{findmleHSMM}} requires
it.

The same multisession self-registration described in
\code{\link{register_obsdist}} applies here: a custom dwell distribution
registered only in the calling session is automatically re-registered inside
each parallel worker process when needed.

Functions supplied here are copied to the worker processes, so they should be self-contained: avoid relying on helper objects that exist only in your global environment (define such helpers inside the function, or in an installed package).
}
\value{
\code{register_dwelldist} is called for its side effect and returns
\code{NULL} invisibly.

\code{get_dwelldist} returns the named list stored for \code{name} (with
elements \code{params}, \code{dfun}, \code{rfun}, \code{init_fun},
\code{reest_fun}, \code{survivor_fun}), or raises an informative error if
\code{name} is not registered.

\code{list_dwelldists} returns a sorted character vector of every currently
registered dwell distribution name.
}
\examples{
# A simple discrete-uniform dwell distribution, not built into the package
dunif_disc <- function(u, par, log = FALSE) {
  k <- max(1, round(par$k))
  p <- ifelse(u >= par$shift & u < par$shift + k, 1 / k, 0)
  if (log) log(p) else p
}
runif_disc <- function(n, par) {
  k <- max(1, round(par$k))
  par$shift + sample(0:(k - 1), n, replace = TRUE)
}

register_dwelldist(
  "unif_disc",
  params   = list(k = "log"),
  dfun     = dunif_disc,
  rfun     = runif_disc,
  init_fun = function(durations, shift) {
    s <- if (!shift) 1 else max(1, min(durations) - 1)
    list(k = max(2, diff(range(durations)) + 1), shift = s)
  }
  # no reest_fun supplied: usable for simulation/decoding, but findmleHSMM()
  # would raise a clear error if asked to fit it
)

"unif_disc" \%in\% list_dwelldists()
}
\seealso{
\code{\link{register_obsdist}} for the equivalent registry used for
observation distributions.
}