## File Name: irtc_import_mvtnorm_dmvnorm.R
## File Version: 0.01

irtc_import_mvtnorm_dmvnorm <- function(...)
{
    require_namespace_msg("mvtnorm")
    y <- mvtnorm::dmvnorm(...)
    return(y)
}
