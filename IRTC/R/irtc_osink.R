## File Name: irtc_osink.R
## File Version: 0.05

irtc_osink <- function(file, suffix=".Rout")
{
    if ( ! is.null(file) ){
        sink( paste0(file, suffix), split=TRUE )
    }
    invisible(NULL)
}
