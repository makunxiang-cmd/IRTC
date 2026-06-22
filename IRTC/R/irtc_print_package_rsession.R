## File Name: irtc_print_package_rsession.R
## File Version: 0.05

irtc_print_package_rsession <- function(pack)
{
    for (pp in pack){
        cat( irtc_packageinfo(pack=pp), "\n" )
    }
    cat( irtc_rsessinfo(), "\n\n")
}
