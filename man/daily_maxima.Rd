\name{daily_maxima}
\alias{daily_maxima}
\docType{data}
\title{Daily Maxima of Geomagnetic Variation at Eskdalemuir, 2002-2005}
\description{
  Daily maxima of the one-minute rate of change of the horizontal magnetic
  field recorded at the Eskdalemuir Magnetic Observatory. This is the series
  analysed in the \pkg{HMMHSMM} paper.
}
\usage{data(daily_maxima)}
\format{A numeric vector with one value per day over 2002-2005, in nT/min.}
\details{
  Each value is the largest one-minute change
  \eqn{\sqrt{(\Delta x)^2 + (\Delta y)^2}}{sqrt(dx^2 + dy^2)} within the day,
  computed from the minute-resolution x and y components of the field.
  Missing readings (coded 99999) were replaced by the mean of up to five
  neighbouring readings on either side.
}
\source{Eskdalemuir Magnetic Observatory.}
\examples{
data(daily_maxima)
plot(daily_maxima, xlab = "Day", ylab = "Daily maximum (nT/min)")
}
\keyword{datasets}
