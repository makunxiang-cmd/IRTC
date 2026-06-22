\name{IRTC-package}
\alias{IRTC-package}
\alias{IRTC}
\docType{package}
\title{
Marginal Maximum Likelihood Estimation for Item Response Models
}
\description{
A streamlined, self-contained extraction of the marginal maximum likelihood
estimation core (\code{\link{irtc.mml}}) from the \pkg{TAM} package. It
supports unidimensional and multidimensional fixed-slope item response
models (Rasch / 1PL, partial credit, rating scale), latent regression,
multiple groups and case weights.
}
\details{
The main function is \code{\link{irtc.mml}}. It returns an object of class
\code{irtc} with \code{summary}, \code{print}, \code{logLik} and
\code{anova} methods.
}
\author{
Alexander Robitzsch, Thomas Kiefer, Margaret Wu (derived from the TAM
package).
}
\seealso{
\code{\link{irtc.mml}}
}
\keyword{package}
