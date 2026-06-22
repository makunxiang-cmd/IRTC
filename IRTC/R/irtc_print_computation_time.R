## File Name: irtc_print_computation_time.R
## File Version: 0.02

irtc_print_computation_time <- function(object)
{
    cat( "Date of Analysis:", paste(object$time[2]), "\n" )
    cat("Computation time:", print(object$time[2] - object$time[1]), "\n\n")
}
