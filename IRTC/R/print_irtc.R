## File Name: print_irtc.R
## File Version: 9.11

##############################################
# print method for IRTC
print_irtc <- function( x, ...)
{
    object <- x
    cat( irtc_packageinfo("IRTC"), "\n" )
    # print Call
    irtc_print_call(object$CALL)

    cat("Multidimensional Item Response Model in IRTC \n")

    cat( "\nDeviance=", round( object$deviance, 2 ), " | " )
    cat( "Log Likelihood=", round( -object$deviance/2, 2 ), "\n" )
    cat( "Number of persons used=", object$ic$n, "\n" )
    cat( "Number of estimated parameters=", object$ic$Npars, "\n" )

    cat( "AIC=", round( object$ic$AIC, 0 ), "\n" )
    cat( "BIC=", round( object$ic$BIC, 0 ), "\n" )
}
#########################################################################

print.irtc <- print_irtc
