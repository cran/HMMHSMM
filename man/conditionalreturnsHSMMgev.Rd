\name{conditionalreturnsHSMMgev}
\alias{conditionalreturnsHSMMgev}
\title{Plot Conditional Return Levels from GEV-HSMM}
\description{
Computes and plots conditional return levels from a fitted Hidden Semi-Markov Model (HSMM) with generalized extreme value (GEV) state-dependent distributions.
Bootstrap confidence intervals are included. Return levels are aggregated over user-defined time periods.
}
\usage{
conditionalreturnsHSMMgev(x, HSMM, dwelldist, M = NA,
                          return_periods = c(50, 100, 200, 500),
                          varcov = NULL, B = 10000, level = 0.95,
                          time_structure = NULL, shift = FALSE,
                          plot_title = "Return Levels Over Time", ylab = NULL,
                          save_plot = FALSE, filename = NULL,
                          width = 12, height = 8, dpi = 300,
                          verbose = TRUE)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}

\item{HSMM}{An object of class \code{"HMMHSMM_HSMM"}, as returned by
  \code{\link{findmleHSMM}} or \code{\link{findmleHSMMnostarting}}, fitted
  with \code{obsdist = "gev"}. This function is specific to the GEV
  distribution; it checks for the presence of \code{loc}, \code{scale},
  and \code{shape} in \code{HSMM$observationparameters} and raises an
  error if they are missing.}

\item{dwelldist}{Character string naming the dwell-time distribution used
  to fit \code{HSMM}. Any distribution registered via
  \code{\link{register_dwelldist}} is accepted; call
  \code{\link{list_dwelldists}} to see everything currently available.
  Five distributions are registered by default: \code{"pois"},
  \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}.}

\item{M}{Integer, or \code{NA}. Truncation parameter for the dwell-time
distribution. If \code{NA} (the default), it is set automatically to
\code{min(1000, length(x))}.}

\item{return_periods}{Numeric vector of positive values. Return periods (in years) for which conditional return levels are computed. Default is \code{c(50, 100, 200, 500)}. Each return period is converted to a per-observation exceedance probability using the number of observations per year (see \code{time_structure}).}

\item{varcov}{Optional variance–covariance matrix of parameter estimates.
If \code{NULL}, computed internally via \code{\link{HSMMVarianceMatrix}} with \code{obsdist = "gev"}.}

\item{B}{Integer. Number of bootstrap replicates used for confidence intervals, a positive integer. Default is 10000.}

\item{level}{Numeric between 0 and 1 (exclusive). Confidence level for intervals. Default is 0.95.}

\item{time_structure}{Optional list describing the time scale.
Includes \code{unit}, \code{observations_per_unit}, and optionally \code{start_point}, \code{end_point}.
Supported units: "year", "day", "hour", "week", "month", or \code{"custom"} with \code{conversion_factor} and \code{unit_name}.
If \code{unit = "year"}, \code{observations_per_unit} is taken as the number of observations per year (for example 365.25 for daily data or 52.18 for weekly data) and is used to convert return periods into exceedance probabilities. For any other unit, or if \code{time_structure} is \code{NULL}, the data are assumed to be weekly maxima (365.25/7 observations per year).
The time axis runs from \code{start_point} to \code{end_point}. If only one of them is given the other is derived from the number of observations and \code{observations_per_unit}; if neither is given the axis starts at 0.}

\item{shift}{Logical. If \code{TRUE}, uses shifted dwell-time distributions. Default is \code{FALSE}.}

\item{plot_title}{Character string. Title for the plot. Default is "Return Levels Over Time".}

\item{ylab}{Character string. Label for the y-axis. Default is \code{NULL}, which gives "Return level"; supply the units of your data, for example \code{"Return level (nT/min)"}.}

\item{save_plot}{Logical. If \code{TRUE}, the plot is saved to file. Default is \code{FALSE}.}

\item{filename}{Character string or \code{NULL}. Filename for saved plot (if \code{save_plot = TRUE}).
Must be specified when \code{save_plot = TRUE}. Default is \code{NULL}.}

\item{width}{Numeric. Width of saved plot in inches. Default is 12.}

\item{height}{Numeric. Height of saved plot in inches. Default is 8.}

\item{dpi}{Integer. Resolution of saved plot in dots per inch. Default is 300.}

\item{verbose}{Logical. If \code{TRUE}, progress messages are printed to the console. Default is \code{TRUE}.}
}
\value{
Invisibly returns a list containing:
\item{return_levels_states}{List of matrices, one per return period, containing estimated return levels and confidence intervals for each state (3 rows: estimate, lower CI, upper CI).}
\item{return_levels_time}{List of matrices, one per return period, mapping state-specific return levels to the time series.}
\item{return_periods}{Numeric vector of return periods used.}
\item{time_info}{List containing time axis information and labels.}

A time-series plot is also produced, showing aggregated conditional return levels with bootstrap confidence intervals.
}
\details{
For each state, the conditional return level for a given return period is computed from the fitted GEV parameters.
Uncertainty is estimated by parametric bootstrap using draws from a multivariate normal approximation of parameter estimates.
Observation-level return levels are aggregated over time periods defined by \code{time_structure} (e.g., years, weeks, months).
The number of observations per year used to convert return periods into per-observation exceedance probabilities is taken from \code{time_structure} when \code{unit = "year"}; otherwise weekly data are assumed.
}
\examples{
set.seed(123)

J <- 2
Pi <- matrix(c(0, 1,
               1, 0), nrow = J, byrow = TRUE)
delta <- c(0.5, 0.5)

obspar <- list(
  loc   = c(0, 5),
  scale = c(1, 2),
  shape = c(0.1, -0.1)
)

dwellpar <- list(lambda = c(5, 10))

sim <- generateHSMM(
  n = 200, J = J, obsdist = "gev", dwelldist = 'pois',
  obspar = obspar, dwellpar = dwellpar, Pi = Pi, delta = delta
)

HSMM_fit <- findmleHSMM(
  x = sim$x, J = J, obsdist = "gev", dwelldist = 'pois',
  obspar = obspar, dwellpar = dwellpar, Pi = Pi, delta = delta
)

time_struct <- list(
  unit = "week", observations_per_unit = 10, start_point = 1
)

\donttest{
result <- conditionalreturnsHSMMgev(
  x = sim$x, HSMM = HSMM_fit,
  return_periods = c(50, 100, 200, 500),
  dwelldist = "pois", B = 1000,
  time_structure = time_struct,
  plot_title = "GEV-HSMM Conditional Return Levels"
)

result <- conditionalreturnsHSMMgev(
  x = sim$x, HSMM = HSMM_fit,
  return_periods = c(50, 100),
  dwelldist = "pois", B = 1000,
  time_structure = time_struct,
  save_plot = TRUE,
  filename = tempfile(fileext = ".png")
)
}
}
\seealso{
\code{\link{findmleHSMM}}, for fitting HSMMs.
\code{\link{generateHSMM}}, for simulating HSMM data.
\code{\link{globaldecodeHSMM}}, for decoding the most likely state sequence.
\code{\link{HSMMVarianceMatrix}}, for variance–covariance estimation.
\code{\link{register_dwelldist}}, for adding custom dwell-time distributions.
}
\author{Aimee Cody}