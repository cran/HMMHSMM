\name{IC}
\alias{IC}
\title{Calculate Information Criteria for HMM/HSMM Models}
\description{
Computes information criteria (AIC3, AICu, HQC, BICadj) for Hidden Markov Models (HMM) or Hidden Semi-Markov Models (HSMM).
}
\usage{
IC(data, model, type, obsdist = NULL, dwelldist = NULL, shift = NULL)
}
\arguments{
  \item{data}{Numeric vector of the observed data used to fit \code{model}
    (i.e. \code{x}, not the full list returned by \code{\link{generateHMM}}
    or \code{\link{generateHSMM}}). Its length is used as the sample size
    \code{n} in the \code{AICu}, \code{HQC}, and \code{BICadj} formulas.}
  \item{model}{An object of class \code{"HMMHSMM_HMM"} or
    \code{"HMMHSMM_HSMM"}, as returned by \code{\link{findmleHMM}},
    \code{\link{findmleHMMnostarting}}, \code{\link{findmleHSMM}}, or
    \code{\link{findmleHSMMnostarting}}. Which kind is present is detected
    automatically from the presence of \code{dwellparameters}.}
  \item{type}{Character string: \code{"AIC3"}, \code{"AICu"}, \code{"HQC"}, or \code{"BICadj"}. Any other value raises an error.}
  \item{obsdist}{Optional character string naming the observation
    distribution \code{model} was fit with. If supplied, the number of
    observation parameters per state is taken from
    \code{\link{get_obsdist}(obsdist)$params} rather than inferred from the
    structure of \code{model} itself; this is the more robust option and is
    recommended, particularly for custom distributions registered via
    \code{\link{register_obsdist}}.}
  \item{dwelldist}{Optional character string naming the dwell-time
    distribution \code{model} was fit with (only relevant when \code{model}
    is an HSMM). If supplied, the number of dwell parameters per state is
    taken from \code{\link{get_dwelldist}(dwelldist)$params} rather than
    inferred from \code{model$dwellparameters}.}
  \item{shift}{Optional logical, only used together with \code{dwelldist}.
    If \code{TRUE}, one extra parameter per state is counted for the
    dwell-time shift.}
}
\details{
Automatically detects HMM vs HSMM models based on \code{dwellparameters} presence.

Information criteria formulas:
\itemize{
  \item \strong{AIC3:} \eqn{-2 \log L + 3k}
  \item \strong{AICu:} Unbiased AIC with finite sample correction
  \item \strong{HQC:} \eqn{-2 \log L + 2k \log(\log n)}
  \item \strong{BICadj:} \eqn{-2 \log L + k \log n - k \log(2\pi)}
}
where \eqn{L} is likelihood, \eqn{k} is number of parameters, \eqn{n} is sample size.

When \code{obsdist}/\code{dwelldist} are not supplied, the parameter count
\eqn{k} is inferred from the structure of \code{model} itself; supplying
them explicitly is more reliable and is recommended, especially for models
fit with custom registered distributions.
}
\value{
Numeric value of the specified information criterion.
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

AIC3 <- IC(sim$x, fit, "AIC3", obsdist = "norm", dwelldist = "pois")
AICu <- IC(sim$x, fit, "AICu", obsdist = "norm", dwelldist = "pois")
HQC <- IC(sim$x, fit, "HQC", obsdist = "norm", dwelldist = "pois")
BICadj <- IC(sim$x, fit, "BICadj", obsdist = "norm", dwelldist = "pois")


}
\author{
Aimee Cody
}