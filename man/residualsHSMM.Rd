\name{residualsHSMM}
\alias{residualsHSMM}
\title{Ordinary Residuals for Hidden Semi-Markov Models}
\description{
Computes ordinary (probability integral transform) residuals for a fitted Hidden Semi-Markov Model (HSMM).
Generates quantile-quantile and autocorrelation plots for assessing model fit via simulation-based envelopes.
}
\usage{
residualsHSMM(x, HSMM, obsdist, dwelldist, M = NA, lag.max = 50, nsim = 100,
              use.theoretical.acf = FALSE, verbose = TRUE, seed = NULL)
}
\arguments{
\item{x}{Numeric vector. The observed data sequence, with at least two observations and no missing or infinite values.}
\item{HSMM}{An object of class \code{"HMMHSMM_HSMM"}, as returned by
  \code{\link{findmleHSMM}} or \code{\link{findmleHSMMnostarting}}.}
\item{obsdist}{Character string naming the observation distribution used
  to fit \code{HSMM}. Any distribution registered via
  \code{\link{register_obsdist}} is accepted, provided it was registered
  with a \code{pfun} (cumulative distribution function) -- required for
  computing these residuals. All fifteen default distributions have one
  registered: \code{"norm"}, \code{"pois"}, \code{"weibull"}, \code{"zip"},
  \code{"nbinom"}, \code{"zinb"}, \code{"exp"}, \code{"gamma"},
  \code{"lnorm"}, \code{"gev"}, \code{"ZInormal"}, \code{"ZIgamma"}, \code{"t"}, \code{"logis"}, \code{"bern"}.}
\item{dwelldist}{Character string naming the dwell-time distribution used
  to fit \code{HSMM}. Any distribution registered via
  \code{\link{register_dwelldist}} is accepted; call
  \code{\link{list_dwelldists}} to see everything currently available.
  Five distributions are registered by default: \code{"pois"},
  \code{"nbinom"}, \code{"geom"}, \code{"gamma"}, \code{"logarithmic"}.}
\item{M}{Integer. Maximum dwell time to consider for semi-Markov states, or \code{NA}. Defaults to \code{min(1000, length(x))} if \code{NA}.}
\item{lag.max}{Integer. Maximum lag for autocorrelation function (ACF) computation, a positive integer. Default is 50.}
\item{nsim}{Integer. Number of simulated datasets to generate for constructing the residual envelope, a positive integer. Default is 100.}
\item{use.theoretical.acf}{Logical. If \code{TRUE}, uses theoretical 95\% ACF bands for white noise instead of simulation-based envelope. Default is \code{FALSE}.}
\item{verbose}{Logical. If \code{TRUE}, prints progress messages during simulation and diagnostic summaries. Default is \code{TRUE}.}
\item{seed}{Integer or \code{NULL}. Random seed for reproducibility. Default is \code{NULL}.}
}
\value{
Invisibly returns a list containing:
\item{residuals}{Vector of ordinary residuals for the observed data.}
\item{qq_envelope}{List containing median, lower, and upper simulation-based quantiles for the QQ plot envelope.}
\item{acf_values}{ACF object containing autocorrelation values for the observed residuals.}
\item{acf_envelope}{List containing lower and upper bounds for the ACF plot envelope (simulation-based, or theoretical if \code{use.theoretical.acf = TRUE}).}
\item{proportion_outside}{Numeric value indicating the proportion of residuals outside the simulation-based 95\% QQ envelope.}
\item{n_successful_sims}{Integer. The number of the \code{nsim} requested simulations that successfully produced residuals.}

The function also produces diagnostic plots:
\itemize{
\item A QQ plot of ordinary residuals against a simulation-based envelope, rather than a fixed theoretical distribution.
\item An ACF plot of the ordinary residuals with a simulation-based or theoretical envelope.
}
}
\details{
The function computes probability integral transform (PIT) residuals for HSMM observations
by combining forward-backward probabilities with cumulative distribution functions of the
state-dependent observations and dwell-time distributions.
Residuals are assessed via:
\itemize{
\item QQ plots comparing observed residuals to the expected standard normal distribution with a 95\% simulation-based envelope.
\item Autocorrelation function plots to detect remaining temporal dependence with simulation-based or theoretical 95\% bands.
}
This provides a visual check of model adequacy, where ideally residuals behave as independent standard normal variables.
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
# Simulate HSMM data
sim <- generateHSMM(n = 200, J = J, obsdist = "norm",
                    dwelldist = "pois", obspar = obspar,
                    dwellpar = dwellpar, Pi = Pi)
# Fit HSMM using the true parameters
HSMM_true <- findmleHSMM(x = sim$x, J = J, M = 100,
                          obsdist = "norm", dwelldist = "pois",
                          obspar = obspar, dwellpar = dwellpar,
                          Pi = Pi)
# Compute residuals and diagnostic plots
residualsHSMM(x = sim$x, HSMM = HSMM_true,
              obsdist = "norm", dwelldist = "pois",
              M = 100, nsim = 50, lag.max = 30)
}
\seealso{
\code{\link{findmleHSMM}}, for estimating HSMM parameters from data.
\code{\link{generateHSMM}}, for simulating HSMM data.
\code{\link{residualsHMM}}, for residual analysis of hidden Markov models.
\code{\link{register_obsdist}} and \code{\link{register_dwelldist}}, for
adding custom distributions.
}
\author{Aimee Cody}