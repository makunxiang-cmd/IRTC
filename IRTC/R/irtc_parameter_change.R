## File Name: irtc_parameter_change.R
## File Version: 0.01

irtc_parameter_change <- function( xsi, oldxsi)
{
    xsi <- as.vector(xsi)
    oldxsi <- as.vector(oldxsi)
    res <- max( abs( xsi - oldxsi ) )
    return(res)
}
