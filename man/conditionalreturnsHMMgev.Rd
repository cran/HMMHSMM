\name{conditionalreturnsHMMgev}
\alias{conditionalreturnsHMMgev}
\title{Plot Conditional Return Levels from GEV-HMM}
\description{
Computes and plots conditional return levels from a fitted Hidden Markov Model (HMM) with generalized extreme value (GEV) state-dependent distributions.
Bootstrap confidence intervals are included. Return levels are aggregated over user-defined time periods.
}
\usage{
conditionalreturnsHMMgev(x, HMM, return_periods = c(50, 100, 200, 500),
                         varcov = NULL, B = 10000, level = 0.95,
                         time_structure = NULL,
                         plot_title = "Return Levels Over Time",
                         save_plot = FALSE, filename = NULL,
                         width = 12, height = 8, dpi = 300,
                         verbose = TRUE)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence.}

\item{HMM}{A fitted HMM object (output from \code{\link{findmleHMM}}),
with state-dependent GEV parameters \code{loc}, \code{scale}, \code{shape}, and estimated transition probabilities.}

\item{return_periods}{Numeric vector. Return periods (in years) for which conditional return levels are computed. Default is \code{c(50, 100, 200, 500)}.}

\item{varcov}{Optional variance–covariance matrix of parameter estimates.
If \code{NULL}, computed internally via \code{\link{HMMVarianceMatrix}} with \code{obsdist = "gev"}.}

\item{B}{Integer. Number of bootstrap replicates used for confidence intervals. Default is 10000.}

\item{level}{Numeric between 0 and 1. Confidence level for intervals. Default is 0.95.}

\item{time_structure}{Optional list describing the time scale.
Includes \code{unit}, \code{observations_per_unit}, and optionally \code{start_point}, \code{end_point}.
Supported units: "year", "day", "hour", "week", "month", or \code{"custom"} with \code{conversion_factor} and \code{unit_name}.}

\item{plot_title}{Character string. Title for the plot. Default is "Return Levels Over Time".}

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
}
\examples{
set.seed(123)
J <- 2
Pi <- matrix(c(0.9, 0.1,
               0.2, 0.8), nrow = J, byrow = TRUE)
delta <- c(0.5, 0.5)
obspar <- list(loc = c(0, 5), scale = c(1, 2), shape = c(0.1, -0.1))

sim <- generateHMM(n = 200, J = J, obsdist = "gev",
                   obspar = obspar, Pi = Pi, delta = delta)

HMM_fit <- findmleHMM(x = sim$x, J = J, obsdist = "gev",
                      obspar = obspar, Pi = Pi, delta = delta)

time_struct <- list(unit = "week", observations_per_unit = 10, start_point = 1)

\donttest{
result <- conditionalreturnsHMMgev(x = sim$x, HMM = HMM_fit,
                                   return_periods = c(50, 100, 200, 500),
                                   B = 1000,
                                   time_structure = time_struct,
                                   plot_title = "GEV-HMM Conditional Return Levels")

result <- conditionalreturnsHMMgev(x = sim$x, HMM = HMM_fit,
                                   return_periods = c(50, 100),
                                   B = 1000,
                                   time_structure = time_struct,
                                   save_plot = TRUE,
                                   filename = tempfile(fileext = ".png"))
}
}
\seealso{
\code{\link{findmleHMM}}, for fitting HMMs.
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{globaldecodeHMM}}, for decoding the most likely state sequence.
\code{\link{HMMVarianceMatrix}}, for variance–covariance estimation.
}
\author{Aimee Cody}




