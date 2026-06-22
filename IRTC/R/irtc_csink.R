## File Name: irtc_csink.R
## File Version: 0.01

irtc_csink <- function(file)
{
    if ( ! is.null(file) ){
        sink()
    }
    invisible(NULL)
}
