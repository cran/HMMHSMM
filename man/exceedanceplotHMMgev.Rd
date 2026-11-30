\name{exceedanceplotHMMgev}
\alias{exceedanceplotHMMgev}
\title{Plot Exceedance Probabilities from GEV-HMM}
\description{
Computes and plots exceedance probabilities of a given threshold from a fitted Hidden Markov Model (HMM) with generalized extreme value (GEV) state-dependent distributions.
Bootstrap confidence intervals are included. Probabilities are aggregated over user-defined time periods.
}
\usage{
exceedanceplotHMMgev(x, HMM, threshold, varcov = NULL, B = 10000, level = 0.95,
                     time_structure = NULL,
                     plot_title = "Exceedance Probabilities Over Time",
                     save_plot = FALSE, filename = NULL,
                     width = 12, height = 8, dpi = 300,
                     verbose = TRUE)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}
\item{HMM}{An object of class \code{"HMMHSMM_HMM"}, as returned by
  \code{\link{findmleHMM}} or \code{\link{findmleHMMnostarting}}, fitted
  with \code{obsdist = "gev"}. This function is specific to the GEV
  distribution; it checks for the presence of \code{loc}, \code{scale},
  and \code{shape} in \code{HMM$estimate} and raises an error if they are
  missing.}
\item{threshold}{Numeric. A single finite value giving the exceedance threshold. Probabilities of exceeding this value are computed.}
\item{varcov}{Optional variance–covariance matrix of parameter estimates.
If \code{NULL}, computed internally via \code{\link{HMMVarianceMatrix}} with \code{obsdist = "gev"}.}
\item{B}{Integer. Number of bootstrap replicates used for confidence intervals, a positive integer. Default is 10000.}
\item{level}{Numeric between 0 and 1 (exclusive). Confidence level for intervals. Default is 0.95.}
\item{time_structure}{Optional list describing the time scale.
Includes \code{unit}, \code{observations_per_unit}, and optionally \code{start_point}, \code{end_point}.
Supported units: "year", "day", "hour", "week", "month", or \code{"custom"} with \code{conversion_factor} and \code{unit_name}.
\code{observations_per_unit} is the number of observations in one aggregation period (for example 365 for daily data aggregated to years, or 52.18 for weekly data). If \code{NULL}, weekly data aggregated to years of 52 observations are assumed.
Each aggregated period is labelled on the time axis: labels count up from \code{start_point} (default 1) in steps of one, or count back from \code{end_point}; if both are given the labels are spaced evenly between them.}
\item{plot_title}{Character string. Title for the plot. Default is "Exceedance Probabilities Over Time".}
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
\item{exceedance_probs}{Matrix of exceedance probabilities over time (3 rows: estimate, lower CI, upper CI).}
\item{time_info}{List containing time axis information and labels.}
\item{threshold}{The threshold value used.}

A time-series plot is also produced, showing aggregated exceedance probabilities with confidence intervals.
}
\details{
For each state, the exceedance probability of \code{threshold} is computed from the fitted GEV parameters.
Uncertainty is estimated by parametric bootstrap using draws from a multivariate normal approximation of parameter estimates.
Observation-level probabilities are aggregated over time periods defined by \code{time_structure} (e.g., years, months, weeks).
When \code{verbose = TRUE}, progress messages are displayed during computation.
The number of aggregation periods is \code{floor(length(x) / observations_per_unit)}, so a trailing partial period is dropped; choose \code{observations_per_unit} so that it divides the series length if every observation should be used.
}
\examples{
set.seed(99)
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
result <- exceedanceplotHMMgev(x = sim$x, HMM = HMM_fit,
                               threshold = 20, B = 10000,
                               time_structure = time_struct,
                               plot_title = "GEV-HMM Exceedance Probabilities")

result <- exceedanceplotHMMgev(x = sim$x, HMM = HMM_fit,
                               threshold = 20, B = 10000,
                               time_structure = time_struct,
                               save_plot = TRUE,
                               filename = tempfile(fileext = ".png"),
                               verbose = FALSE)
}
}
\seealso{
\code{\link{findmleHMM}}, for fitting HMMs.
\code{\link{generateHMM}}, for simulating HMM data.
\code{\link{globaldecodeHMM}}, for decoding the most likely state sequence.
\code{\link{HMMVarianceMatrix}}, for variance–covariance estimation.
}
\author{Aimee Cody}