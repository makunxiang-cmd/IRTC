## File Name: logLik_irtc.R
## File Version: 9.05


#-- log-likelihood function irtc.mml
logLik_irtc <- function (object, ...)
{
    # extract log-likelihood
    out <- - object$ic$deviance / 2
    # number of parameters
    attr(out, "df") <- object$ic$Npars
    # extract number of observations
    attr(out, "nobs") <- object$ic$n
    class(out) <- "logLik"
    return(out)
}

logLik.irtc <- logLik_irtc
