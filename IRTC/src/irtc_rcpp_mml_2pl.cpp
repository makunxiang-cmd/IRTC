//// File Name: irtc_rcpp_mml_2pl.cpp
//// File Version: 0.6 (parallel)


#include <Rcpp.h>
#include <thread>
#include <vector>
#include <algorithm>

using namespace Rcpp;


///********************************************************************
///** irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat
// Per-item sufficient statistics for the 2PL/GPCM slope M-step.
// Initialization (column copies + zeroing converged-item rows) runs on the
// main thread; the per-item accumulation writes disjoint item rows and is
// parallelized over items via std::thread (raw pointers, no R API off-thread).
// [[Rcpp::export]]
Rcpp::List irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat( Rcpp::NumericVector rprobs,
        Rcpp::IntegerVector items_temp, Rcpp::NumericMatrix theta, int dd, int LIT, int TP,
        int nitems, Rcpp::IntegerVector maxcat, int maxK, Rcpp::NumericMatrix itemwt,
        Rcpp::NumericMatrix xxf_, Rcpp::NumericMatrix xbar_, Rcpp::NumericMatrix xbar2_,
        Rcpp::CharacterVector irtmodel, Rcpp::NumericMatrix xtemp_,
        Rcpp::IntegerVector items_conv, int n_threads=1)
{
    int NC = items_conv.size();
    Rcpp::NumericMatrix xbar(nitems, maxK);
    Rcpp::NumericMatrix xbar2(nitems, maxK);
    Rcpp::NumericMatrix xxf(nitems, maxK);
    int NT = xtemp_.ncol();
    Rcpp::NumericMatrix xtemp( xtemp_.nrow(), NT );

    bool is2pl  = ( irtmodel[0] == "2PL" );
    bool isgpcm = ( irtmodel[0] == "GPCM" ) || ( irtmodel[0] == "GPCM.design" );

    //--- initialization on the MAIN thread:
    //    copy previous values, zero converged-item rows for every category
    for (int kk=0; kk<maxK; kk++){
        xbar(_,kk)  = xbar_(_,kk);
        xxf(_,kk)   = xxf_(_,kk);
        xbar2(_,kk) = xbar2_(_,kk);
        for (int hh=0; hh<NC; hh++){
            int hh1 = items_conv[hh] - 1;
            if (hh1>=0){
                xbar(hh1,kk) = 0; xxf(hh1,kk) = 0; xbar2(hh1,kk) = 0;
            }
        }
    }
    if (isgpcm){
        for (int tt=0; tt<NT; tt++){ xtemp(_,tt) = xtemp_(_,tt); }
    }

    //--- raw pointers (disjoint item-row writes are thread-safe)
    double* pxbar  = xbar.begin();
    double* pxbar2 = xbar2.begin();
    double* pxxf   = xxf.begin();
    double* pxtemp = xtemp.begin();
    const double* prob = rprobs.begin();
    const double* pth  = theta.begin();
    const double* pwt  = itemwt.begin();
    const int* pit     = items_temp.begin();
    const int* pmaxcat = maxcat.begin();
    const int theta_nrow = theta.nrow();
    const int wt_nrow    = itemwt.nrow();
    const int xtemp_nrow = xtemp.nrow();

    //--- accumulation worker over items_temp indices [a, b)
    auto worker = [&](int a, int b){
        for (int ii=a; ii<b; ii++){
            int item_ii = pit[ii] - 1;
            for (int kk=0; kk<maxK; kk++){
                pxbar [item_ii + (long)kk*nitems] = 0;
                pxxf  [item_ii + (long)kk*nitems] = 0;
                pxbar2[item_ii + (long)kk*nitems] = 0;
                if ( kk < pmaxcat[item_ii] ){
                    double kk2 = (double)kk * (double)kk;
                    double sbar=0.0, sxxf=0.0, sbar2=0.0;
                    for (int tt=0; tt<TP; tt++){
                        double probs_temp = prob[ ii + kk*LIT + (long)tt*LIT*maxK ];
                        double w  = probs_temp * pwt[ tt + (long)item_ii*wt_nrow ];
                        double th = pth[ tt + (long)dd*theta_nrow ];
                        double temp1 = th * w;       sbar  += temp1;
                        double temp2 = temp1 * th;   sxxf  += temp2;
                        if (is2pl)  sbar2 += probs_temp * temp2;
                        if (isgpcm) pxtemp[ item_ii + (long)tt*xtemp_nrow ] += th * probs_temp * kk;
                    }
                    pxbar [item_ii + (long)kk*nitems] = sbar;
                    pxbar2[item_ii + (long)kk*nitems] = sbar2;
                    pxxf  [item_ii + (long)kk*nitems] = isgpcm ? sxxf * kk2 : sxxf;
                }
            }
        }
    };

    int nt = n_threads < 1 ? 1 : n_threads;
    if (nt > LIT) nt = LIT;
    const long work = (long)LIT * maxK * TP;
    const long THRESHOLD = 2000000;
    if (nt <= 1 || work < THRESHOLD){
        worker(0, LIT);
    } else {
        std::vector<std::thread> pool;
        const int per = (LIT + nt - 1) / nt;
        for (int t=0; t<nt; t++){
            int a = t*per, b = std::min(LIT, a+per);
            if (a >= b) break;
            pool.emplace_back(worker, a, b);
        }
        for (auto& th : pool) th.join();
    }

    //--- OUTPUT
    return Rcpp::List::create(
            Rcpp::Named("xxf") = xxf,
            Rcpp::Named("xbar") = xbar,
            Rcpp::Named("xbar2") = xbar2,
            Rcpp::Named("xtemp") = xtemp
        );
}
///********************************************************************
