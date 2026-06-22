## File Name: tam_osink.R
## File Version: 0.05

tam_osink <- function(file, suffix=".Rout")
{
    if ( ! is.null(file) ){
        sink( paste0(file, suffix), split=TRUE )
    }
    invisible(NULL)
}
