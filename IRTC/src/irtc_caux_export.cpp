// Rcpp wrapper exposing the plain-C routine in irtc_caux.c so that it is
// registered with the package (R_useDynamicSymbols is FALSE) and callable
// from R without a hardcoded PACKAGE= reference.

#include <Rcpp.h>

extern "C" SEXP irtc_calcfx_c(SEXP sFx, SEXP sRprobs, SEXP sRespIndList, SEXP sResp);

// [[Rcpp::export]]
SEXP irtc_calcfx(SEXP fx, SEXP rprobs, SEXP resp_ind_list, SEXP resp)
{
    return irtc_calcfx_c(fx, rprobs, resp_ind_list, resp);
}
