// SP4 dimension-factorized streaming E-step kernel (experimental).
// For each person in a block: per-dim likelihoods L_d (length Q), then a pass
// over the Q^D grid forming the joint, scattering to D marginal posteriors and
// the cross-dim second moments, and accumulating expected counts + deviance.
// Memory: only per-thread accumulators + per-person length-Q*D scratch.
#include <Rcpp.h>
#include <thread>
#include <vector>
#include <cmath>
#include <algorithm>
using namespace Rcpp;

struct Accum {                       // per-thread accumulators
    std::vector<double> nik;         // I*maxK*Q expected counts
    std::vector<double> M2;          // D*D second moments of theta
    double dev;                      // sum of -2*log(normalizer)
    double wsum;                     // sum of person weights
};

static void estep_block(int p0, int p1,
        const int* resp, int N, int I, int D, int Q, int maxK, long TP,
        const int* dimj,             // length I, 0-based dimension per item
        const double* probs,         // I*maxK*Q  (item,cat,node)
        const int* gridcoord,        // TP*D, 0-based node index per grid point per dim
        const double* gw,            // length TP, Gaussian grid weights
        const double* xnode,         // length Q, node coordinates
        Accum& acc, double* eap)     // eap: N*D output (or NULL)
{
    std::vector<double> L((size_t)D * Q);
    std::vector<double> marg((size_t)D * Q);
    std::vector<double> m2p((size_t)D * D);
    std::vector<int> cc(D);
    for (int p = p0; p < p1; p++){
        // per-dim likelihood vectors
        for (long i = 0; i < (long)D*Q; i++) L[i] = 1.0;
        for (int j = 0; j < I; j++){
            int d = dimj[j];
            int c = resp[p + (long)j*N];
            const double* pj = probs + ((long)j*maxK + c)*Q;
            double* Ld = &L[(long)d*Q];
            for (int q = 0; q < Q; q++) Ld[q] *= pj[q];
        }
        // grid pass: joint, normalizer, marginals, person-local M2
        for (long i = 0; i < (long)D*Q; i++) marg[i] = 0.0;
        for (long i = 0; i < (long)D*D; i++) m2p[i] = 0.0;
        double norm = 0.0;
        for (long g = 0; g < TP; g++){
            // gridcoord is an R matrix (column-major): coord of dim d = gridcoord[g + d*TP]
            for (int d = 0; d < D; d++) cc[d] = gridcoord[g + (long)d*TP];
            double jnt = gw[g];
            for (int d = 0; d < D; d++) jnt *= L[(long)d*Q + cc[d]];
            if (jnt == 0.0) continue;
            norm += jnt;
            for (int d = 0; d < D; d++) marg[(long)d*Q + cc[d]] += jnt;
            for (int d = 0; d < D; d++){
                double xd = xnode[cc[d]];
                for (int e = d; e < D; e++) m2p[d*D + e] += jnt * xd * xnode[cc[e]];
            }
        }
        if (norm <= 0.0) continue;
        double inv = 1.0 / norm;
        for (long i = 0; i < (long)D*Q; i++) marg[i] *= inv;
        for (int d = 0; d < D; d++)
            for (int e = d; e < D; e++) acc.M2[d*D + e] += m2p[d*D + e] * inv;
        acc.dev += -2.0 * std::log(norm);
        acc.wsum += 1.0;
        // per-person EAP = posterior mean of theta per dimension
        if (eap != NULL){
            for (int d = 0; d < D; d++){
                double e_d = 0.0; const double* md = &marg[(long)d*Q];
                for (int q = 0; q < Q; q++) e_d += md[q] * xnode[q];
                eap[p + (long)d*N] = e_d;
            }
        }
        // expected counts: item j (dim d), observed category c gets the dim-d marginal
        for (int j = 0; j < I; j++){
            int d = dimj[j];
            int c = resp[p + (long)j*N];
            const double* md = &marg[(long)d*Q];
            double* nik = &acc.nik[((long)j*maxK + c)*Q];
            for (int q = 0; q < Q; q++) nik[q] += md[q];
        }
    }
}

// [[Rcpp::export]]
Rcpp::List irtc_rcpp_proto_estep(IntegerMatrix resp, IntegerVector dimj,
        NumericVector probs, IntegerMatrix gridcoord, NumericVector gw,
        NumericVector xnode, int Q, int maxK, int n_threads=1, int want_eap=0)
{
    int N = resp.nrow(), I = resp.ncol(), D = gridcoord.ncol();
    long TP = gridcoord.nrow();
    int nt = n_threads < 1 ? 1 : n_threads;
    if (nt > N) nt = N;
    std::vector<Accum> accs(nt);
    for (auto& a : accs){
        a.nik.assign((size_t)I*maxK*Q, 0.0);
        a.M2.assign((size_t)D*D, 0.0);
        a.dev = 0.0; a.wsum = 0.0;
    }
    NumericMatrix eap_mat(want_eap ? N : 0, want_eap ? D : 0);
    double* eap_ptr = want_eap ? eap_mat.begin() : (double*)NULL;
    const int* presp = resp.begin();
    // Process persons in blocks; thread within each block; check for user
    // interrupts on the MAIN thread between blocks (never call R API off-thread).
    const long block_size = 100000;
    for (long bstart = 0; bstart < N; bstart += block_size){
        long bend = std::min((long)N, bstart + block_size);
        long bn = bend - bstart;
        std::vector<std::thread> pool;
        long per = (bn + nt - 1)/nt;
        for (int t = 0; t < nt; t++){
            long p0 = bstart + (long)t*per, p1 = std::min(bend, p0 + per);
            if (p0 >= p1) break;
            pool.emplace_back(estep_block, (int)p0, (int)p1, presp, N, I, D, Q, maxK, TP,
                dimj.begin(), probs.begin(), gridcoord.begin(), gw.begin(), xnode.begin(),
                std::ref(accs[t]), eap_ptr);
        }
        for (auto& th : pool) th.join();
        Rcpp::checkUserInterrupt();
    }

    NumericVector nik((R_xlen_t)I*maxK*Q);
    NumericVector M2((R_xlen_t)D*D);
    double dev=0, wsum=0;
    for (auto& a : accs){
        for (size_t i=0;i<a.nik.size();i++) nik[i]+=a.nik[i];
        for (size_t i=0;i<a.M2.size();i++) M2[i]+=a.M2[i];
        dev += a.dev; wsum += a.wsum;
    }
    return List::create(_["nik"]=nik, _["M2"]=M2, _["deviance"]=dev, _["wsum"]=wsum,
                        _["eap"]=eap_mat, _["dims"]=IntegerVector::create(I,maxK,Q,D));
}
