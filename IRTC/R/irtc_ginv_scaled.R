## File Name: irtc_ginv_scaled.R
## File Version: 0.07

irtc_ginv_scaled <- function(x, use_MASS=TRUE)
{
    x_diag <- sqrt( diag(x) )
    X1 <- irtc_outer(x_diag, x_diag)
    x <- x / X1
    if (use_MASS){
        xinv <- irtc_import_MASS_ginv( X=x )
    } else {
        xinv <- irtc_ginv(x=x)
    }
    x_diag1 <- 1 / x_diag
    X1 <- irtc_outer( x_diag1, x_diag1 )
    xinv <- xinv * X1
    return(xinv)
}
