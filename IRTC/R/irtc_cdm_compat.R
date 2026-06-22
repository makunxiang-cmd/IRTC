## Self-contained replacements for the few CDM helpers used by tam.mml.
## These remove the dependency on the CDM package.

# Multivariate normal sampler (drop-in for irtc_rmvnorm)
irtc_rmvnorm <- function(n, mean=NULL, sigma=NULL, ...)
{
    p <- if (!is.null(sigma)) ncol(sigma) else length(mean)
    if (is.null(mean)) mean <- rep(0, p)
    if (is.null(sigma)) sigma <- diag(p)
    MASS::mvrnorm(n=n, mu=mean, Sigma=sigma)
}

# Namespace availability check (drop-in for irtc_require_namespace)
irtc_require_namespace <- function(pkg)
{
    for (pp in pkg){
        if (!requireNamespace(pp, quietly=TRUE)){
            stop(paste0("Package '", pp, "' is needed. Please install it."),
                 call.=FALSE)
        }
    }
    invisible(TRUE)
}
