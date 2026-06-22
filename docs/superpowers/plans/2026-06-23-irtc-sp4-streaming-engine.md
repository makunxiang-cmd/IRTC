# IRTC SP4 — Dimension-Factorized Streaming Engine (Prototype + Feasibility) Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a standalone experimental engine that estimates a simple-structure (between-item) multidimensional 2PL/GPCM by dimension-factorized streaming EM, and measure on the 16 GB / 10-core laptop whether a full 4-dim / 300-item / 1,000,000-person calibration fits **≤ 30 min and ≤ 8 GB** (go/no-go for a later full integration, SP5).

**Architecture:** Per-dimension likelihood vectors remove the item factor from the `Q^D` loop; a per-person joint over the `Q^D` grid is scattered to D marginal posteriors and the Σ second-moments, with expected counts accumulated on the fly (fused, streaming over person-blocks → memory bounded ≈1.5 GB regardless of N). The EM loop + compact per-dimension Newton M-step + Σ update + SQUAREM live in R; the dominant E-step runs in one threaded C++ block kernel (raw arrays only, SP3 discipline). The engine is a **separate experimental function** (`irtc_mml_fast_proto`) that does not touch `irtc.mml.2pl`; correctness is validated against it on small data.

**Tech Stack:** R 4.6.0, Rcpp, C++17 `std::thread` (already set up: `CXX_STD=CXX17` + `-pthread`), no new package dependency.

**Conventions:**
- **Root** = `/Users/makunxiang/Documents/AI编程/R Pack/IRT-C`. Paths relative to it.
- The existing suite must stay green: `Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep '\[ FAIL'` → `PASS 31`.
- After any cpp change: `Rscript -e 'Rcpp::compileAttributes("IRTC")'`. Remove artifacts before commit: `find IRTC/src -name '*.o' -delete; find IRTC/src -name '*.so' -delete`.
- New experimental code is namespaced `irtc_proto_*` / `irtc_rcpp_proto_*` so it is clearly separate from the production engine.

**Spec:** `docs/superpowers/specs/2026-06-23-irtc-sp4-streaming-engine-design.md`

**Notation:** N persons, I items, D dims, Q nodes/dim, `TP = Q^D` grid points; `dim[j] ∈ 1..D` is item j's dimension; nodes `x[1..Q]` (shared per dim); maxK categories.

---

## Task 1: Simulation helper for simple-structure multidim data

**Files:** Create `tools/sp4_simulate.R`.

- [ ] **Step 1: Write the simulator**

```r
# Simulate simple-structure (between-item) multidimensional 2PL/GPCM data.
# Each item loads exactly one dimension. theta ~ MVN(0, Sigma).
sp4_simulate <- function(N, I, D, Q_nodes = 21, maxK = 2, Sigma = NULL, seed = 1) {
  set.seed(seed)
  if (is.null(Sigma)) {                      # mild positive correlations
    Sigma <- matrix(0.3, D, D); diag(Sigma) <- 1
  }
  dim_of <- rep(1:D, length.out = I)         # item -> dimension
  a <- runif(I, 0.7, 1.8)                    # slopes
  # thresholds b[item, 1..maxK-1] increasing
  b <- t(apply(matrix(rnorm(I * (maxK - 1)), I, maxK - 1), 1, sort))
  if (maxK == 2) b <- matrix(b, I, 1)
  L <- chol(Sigma)
  theta <- matrix(rnorm(N * D), N, D) %*% L   # N x D abilities
  resp <- matrix(0L, N, I)
  for (j in 1:I) {
    th <- theta[, dim_of[j]]
    # GPCM category probabilities
    eta <- sapply(0:(maxK - 1), function(k) {
      if (k == 0) rep(0, N) else rowSums(matrix(a[j] * (th - b[j, 1:k]), N, k))
    })
    P <- exp(eta); P <- P / rowSums(P)
    cum <- t(apply(P, 1, cumsum)); u <- runif(N)
    resp[, j] <- max.col(-(cum < u), ties.method = "first") - 1L
  }
  list(resp = resp, dim_of = dim_of, a = a, b = b, Sigma = Sigma, maxK = maxK)
}
```

- [ ] **Step 2: Smoke test the simulator**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'source("tools/sp4_simulate.R"); d <- sp4_simulate(N=2000, I=12, D=2, maxK=2); cat("resp dim:", dim(d$resp), " range:", range(d$resp), "\n")'
```
Expected: `resp dim: 2000 12  range: 0 1`.

- [ ] **Step 3: Commit**

```bash
git add tools/sp4_simulate.R
git commit -m "sp4: simple-structure multidim 2PL/GPCM data simulator"
```

---

## Task 2: C++ E-step block kernel (the measurable core)

This kernel is the dominant cost. It processes a block of persons and returns accumulated sufficient statistics — never per-person posteriors. The `TP = Q^D` grid is passed as a `TP x D` integer coordinate matrix (each row = the per-dim node indices of a grid point), plus the per-iteration Gaussian grid weights (length `TP`). Per-dim category probabilities `probs[item, cat, node]` are precomputed on the main thread.

**Files:** Create `IRTC/src/irtc_rcpp_proto_estep.cpp`; regenerate exports.

- [ ] **Step 1: Write the kernel**

```cpp
// SP4 dimension-factorized streaming E-step kernel (experimental).
// For each person in a block: per-dim likelihoods L_d (length Q), then a pass
// over the Q^D grid forming the joint, scattering to D marginal posteriors and
// the cross-dim second moments, and accumulating expected counts + deviance.
// Memory: only per-thread accumulators + per-person length-Q*D scratch.
#include <Rcpp.h>
#include <thread>
#include <vector>
#include <cmath>
using namespace Rcpp;

struct Accum {                       // per-thread accumulators
    std::vector<double> nik;         // I*maxK*Q expected counts (per item dim's nodes)
    std::vector<double> M2;          // D*D second moments of theta
    double dev;                      // sum of -2*log(normalizer)
    double wsum;                     // sum of person weights (=block size here)
};

static void estep_block(int p0, int p1,
        const int* resp, int N, int I, int D, int Q, int maxK, long TP,
        const int* dimj,             // length I, 0-based dimension per item
        const double* probs,         // I*maxK*Q  (item,cat,node)
        const int* gridcoord,        // TP*D, 0-based node index per grid point per dim
        const double* gw,            // length TP, Gaussian grid weights (per iteration)
        const double* xnode,         // length Q, node coordinates
        Accum& acc)
{
    std::vector<double> L((size_t)D * Q);     // per-dim likelihoods
    std::vector<double> marg((size_t)D * Q);  // per-dim marginal posteriors
    for (int p = p0; p < p1; p++){
        // --- per-dim likelihood vectors L_d[node] = prod over items in dim d
        for (long i = 0; i < (long)D*Q; i++) L[i] = 1.0;
        for (int j = 0; j < I; j++){
            int d = dimj[j];
            int c = resp[p + (long)j*N];           // observed category
            const double* pj = probs + ((long)j*maxK + c)*Q;  // probs[j,c, :]
            double* Ld = &L[(long)d*Q];
            for (int q = 0; q < Q; q++) Ld[q] *= pj[q];
        }
        // --- pass over the Q^D grid: joint, normalizer, scatter to marginals + M2
        for (long i = 0; i < (long)D*Q; i++) marg[i] = 0.0;
        double norm = 0.0;
        for (long g = 0; g < TP; g++){
            const int* coord = gridcoord + g*D;
            double jnt = gw[g];
            for (int d = 0; d < D; d++) jnt *= L[(long)d*Q + coord[d]];
            if (jnt == 0.0) continue;
            norm += jnt;
            for (int d = 0; d < D; d++) marg[(long)d*Q + coord[d]] += jnt;
            // cross-dim second moments (upper triangle incl diag)
            for (int d = 0; d < D; d++){
                double xd = xnode[coord[d]];
                for (int e = d; e < D; e++)
                    acc.M2[d*D + e] += jnt * xd * xnode[coord[e]];   // scaled below
            }
        }
        if (norm <= 0.0) continue;
        double inv = 1.0 / norm;
        // NOTE: M2 contributions above must be scaled by inv per person; do it by
        // accumulating into a person-local buffer then * inv. (See Step 2 fix.)
        for (long i = 0; i < (long)D*Q; i++) marg[i] *= inv;
        acc.dev += -2.0 * std::log(norm);
        acc.wsum += 1.0;
        // --- accumulate expected counts: item j (dim d), node q gets marg over its dim,
        //     split by observed category c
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
        NumericVector xnode, int Q, int maxK, int n_threads=1)
{
    int N = resp.nrow(), I = resp.ncol(), D = gridcoord.ncol();
    long TP = gridcoord.nrow();
    int nt = n_threads < 1 ? 1 : n_threads;
    if (nt > N) nt = N;
    std::vector<Accum> accs(nt);
    for (auto& a : accs){ a.nik.assign((size_t)I*maxK*Q, 0.0); a.M2.assign((size_t)D*D, 0.0); a.dev=0; a.wsum=0; }

    const int* presp = resp.begin();
    std::vector<std::thread> pool;
    int per = (N + nt - 1)/nt;
    for (int t = 0; t < nt; t++){
        int p0 = t*per, p1 = std::min(N, p0+per);
        if (p0 >= p1) break;
        pool.emplace_back(estep_block, p0, p1, presp, N, I, D, Q, maxK, TP,
            dimj.begin(), probs.begin(), gridcoord.begin(), gw.begin(), xnode.begin(),
            std::ref(accs[t]));
    }
    for (auto& th : pool) th.join();

    // reduce
    NumericVector nik((R_xlen_t)I*maxK*Q); NumericVector M2(D*D);
    double dev=0, wsum=0;
    for (auto& a : accs){
        for (size_t i=0;i<a.nik.size();i++) nik[i]+=a.nik[i];
        for (size_t i=0;i<a.M2.size();i++) M2[i]+=a.M2[i];
        dev += a.dev; wsum += a.wsum;
    }
    return List::create(_["nik"]=nik, _["M2"]=M2, _["deviance"]=dev, _["wsum"]=wsum,
                        _["dims"]=IntegerVector::create(I,maxK,Q,D));
}
```

- [ ] **Step 2: Fix the per-person normalization of M2**

The second-moment accumulation above must be divided by each person's `norm`. Refactor `estep_block` so the M2 contribution is collected into a **person-local** `m2p[D*D]` buffer inside the grid loop, then after computing `inv` do `for(...) acc.M2[k] += m2p[k]*inv;`. (The marginals already get `*inv`; M2 needs the same per person.) Apply this fix before testing.

- [ ] **Step 3: Regenerate + compile-check**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'Rcpp::compileAttributes("IRTC")'
Rscript -e 'suppressWarnings(devtools::load_all("IRTC")); cat("exists:", exists("irtc_rcpp_proto_estep"), "\n")' 2>&1 | grep -E "exists|Error|error" | tail -3
```
Expected: `exists: TRUE` (compiles and loads).

- [ ] **Step 4: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add IRTC/src/irtc_rcpp_proto_estep.cpp IRTC/src/RcppExports.cpp IRTC/R/RcppExports.R
git commit -m "sp4: threaded dimension-factorized streaming E-step kernel"
```

---

## Task 3: R engine `irtc_mml_fast_proto`

**Files:** Create `IRTC/R/irtc_mml_fast_proto.R` (experimental; not exported in NAMESPACE for now — called via `IRTC:::` / `load_all`).

- [ ] **Step 1: Write the engine**

```r
## SP4 experimental dimension-factorized streaming EM (no latent regression,
## no groups/weights). Estimates item params + correlated Sigma for a
## simple-structure multidim 2PL/GPCM. Not part of the public API.

# GPCM category probabilities at nodes x for one item (slope a, thresholds bvec)
irtc_proto_item_probs <- function(a, bvec, x, maxK) {
  K <- maxK
  eta <- matrix(0, length(x), K)
  for (k in 1:(K - 1)) eta[, k + 1] <- eta[, k] + a * (x - bvec[k])
  P <- exp(eta - apply(eta, 1, max)); P / rowSums(P)
}

# one-dimensional GPCM Newton M-step for one item, given expected counts nik[K,Q]
irtc_proto_mstep_item <- function(a, bvec, nik, x, maxK, steps = 2) {
  for (s in 1:steps) {
    P <- irtc_proto_item_probs(a, bvec, x, maxK)         # Q x K
    nq <- colSums(nik)                                   # counts per node (length Q)
    # gradient/Hessian via numerical derivative on (a, b1..bK-1): compact + robust
    par <- c(a, bvec)
    f <- function(par) {
      Pp <- irtc_proto_item_probs(par[1], par[-1], x, maxK)
      sum(t(nik) * log(pmax(Pp, 1e-300)))
    }
    g <- numDeriv_grad(f, par); H <- numDeriv_hess(f, par)
    step <- tryCatch(solve(H + diag(1e-6, length(par)), g), error = function(e) g * 0)
    par <- par - step
    a <- par[1]; bvec <- sort(par[-1])
  }
  list(a = a, bvec = bvec)
}

irtc_mml_fast_proto <- function(resp, dim_of, maxK = 2L, Q = 21L,
        nodes = seq(-5, 5, length.out = Q), n_threads = parallel::detectCores(),
        maxiter = 50L, conv = 1e-4, squarem = TRUE, adaptive = FALSE,
        adaptive_threshold = 1e-6, verbose = FALSE) {
  storage.mode(resp) <- "integer"
  N <- nrow(resp); I <- ncol(resp); D <- max(dim_of)
  x <- nodes; Q <- length(x)
  gridcoord <- as.matrix(do.call(expand.grid, rep(list(0:(Q - 1)), D)))  # TP x D
  storage.mode(gridcoord) <- "integer"
  TP <- nrow(gridcoord)
  # inits
  a <- rep(1, I); b <- matrix(0, I, maxK - 1)
  for (j in 1:I) b[j, ] <- if (maxK == 2) 0 else seq(-1, 1, length.out = maxK - 1)
  Sigma <- diag(D)

  em_update <- function(par) {                  # par = vector(a, b, vech(Sigma))
    unpack(par) -> z; a <- z$a; b <- z$b; Sigma <- z$Sigma
    # per-iteration Gaussian grid weights over the TP grid (constant mu = 0)
    gridx <- matrix(x[gridcoord + 1L], TP, D)
    gw <- mvtnorm_like_density(gridx, Sigma)    # length TP (see Step 2)
    if (adaptive) { keep <- gw >= adaptive_threshold * max(gw) } else keep <- TRUE
    # per-dim category probabilities probs[item,cat,node]
    probs <- numeric(I * maxK * Q)
    for (j in 1:I) {
      Pj <- irtc_proto_item_probs(a[j], b[j, ], x, maxK)   # Q x K
      for (cc in 1:maxK) probs[((j - 1) * maxK + (cc - 1)) * Q + 1:Q] <- Pj[, cc]
    }
    gc_use <- if (isTRUE(keep)) gridcoord else gridcoord[keep, , drop = FALSE]
    gw_use <- if (isTRUE(keep)) gw else gw[keep]
    E <- irtc_rcpp_proto_estep(resp, as.integer(dim_of - 1L), probs,
                               gc_use, gw_use, x, Q, maxK, n_threads)
    nik <- array(E$nik, c(Q, maxK, I))          # [node, cat, item]
    # M-step: item params (1-D Newton per item) + Sigma from second moments
    for (j in 1:I) {
      m <- irtc_proto_mstep_item(a[j], b[j, ], t(nik[, , j]), x, maxK)
      a[j] <- m$a; b[j, ] <- m$bvec
    }
    M2 <- matrix(E$M2, D, D); M2[lower.tri(M2)] <- t(M2)[lower.tri(M2)]
    Sigma <- M2 / E$wsum
    Sigma <- cov2cor_scale(Sigma)               # identify scale (see Step 2)
    list(par = pack(a, b, Sigma), deviance = E$deviance)
  }

  par <- pack(a, b, Sigma); dev_old <- Inf
  for (it in 1:maxiter) {
    if (squarem) res <- squarem_step(par, function(p) em_update(p)$par)
    else         res <- em_update(par)
    par <- res$par; dev <- em_update(par)$deviance
    if (verbose) cat(sprintf("iter %d  dev=%.3f\n", it, dev))
    if (abs(dev_old - dev) < conv) break; dev_old <- dev
  }
  z <- unpack(par)
  list(a = z$a, b = z$b, Sigma = z$Sigma, deviance = dev, iter = it)
}
```

- [ ] **Step 2: Implement the small helpers**

In the same file, implement the referenced helpers concretely:
- `mvtnorm_like_density(gridx, Sigma)`: the multivariate-normal density at each grid row with mean 0 and covariance `Sigma`, computed via the Cholesky/precision (vectorized over `TP`); no `mvtnorm` dependency — use `chol(Sigma)`, the quadratic form, and the normalizing constant.
- `numDeriv_grad` / `numDeriv_hess`: compact central-difference gradient/Hessian (a few-line implementation; `numDeriv` may also be used if available, else inline).
- `pack`/`unpack`: flatten/unflatten `(a, b, Sigma)` to/from a parameter vector (Sigma via its `vech`).
- `cov2cor_scale`: fix the latent scale for identification (e.g. constrain `diag(Sigma)=1`, i.e. return `cov2cor(Sigma)`), matching how `irtc.mml.2pl` identifies a 2PL/correlation model.
- `squarem_step(par, F)`: one SQUAREM acceleration step (Varadhan & Roland 2008): `p1=F(par); p2=F(p1); r=p1-par; v=(p2-p1)-r; alpha=-sqrt(sum(r^2)/sum(v^2)); pnew=par-2*alpha*r+alpha^2*v;` with a fallback to `p2` if `pnew` is invalid (NA/невозможно) or worsens the objective.

- [ ] **Step 3: Smoke run (does it converge and return finite params)**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e '
suppressMessages(devtools::load_all("IRTC", quiet=TRUE)); source("tools/sp4_simulate.R")
d <- sp4_simulate(N=3000, I=12, D=2, maxK=2, seed=1)
m <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK=2, Q=21, maxiter=40, verbose=FALSE)
cat("iters:", m$iter, " dev:", round(m$deviance,1), "\n")
cat("slope corr(true,est):", round(cor(d$a, m$a),3), "  Sigma[1,2]:", round(m$Sigma[1,2],3), "\n")
' 2>&1 | grep -E "iters:|slope corr|Error|error" | tail -4
```
Expected: finite deviance; recovered slopes correlate strongly with the true `d$a` (e.g. > 0.9); `Sigma[1,2]` near the simulated 0.3. (Tune Newton steps / inits if convergence is poor.)

- [ ] **Step 4: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add IRTC/R/irtc_mml_fast_proto.R
git commit -m "sp4: R streaming EM engine (compact Newton M-step + Sigma + SQUAREM)"
```

---

## Task 4: Correctness vs `irtc.mml.2pl` on small data

**Files:** Create `tools/sp4_correctness.R` (a check script, not a package test, since the engine is experimental).

- [ ] **Step 1: Write the cross-check**

```r
# Validate the experimental engine against the production irtc.mml.2pl on a
# small simple-structure 2-dim 2PL dataset.
suppressMessages(devtools::load_all("IRTC", quiet = TRUE))
source("tools/sp4_simulate.R")
d <- sp4_simulate(N = 4000, I = 12, D = 2, maxK = 2, seed = 7)
Q <- matrix(0, 12, 2); for (j in 1:12) Q[j, d$dim_of[j]] <- 1
ref <- irtc.mml.2pl(resp = d$resp, irtmodel = "2PL", Q = Q,
                    control = list(nodes = seq(-5, 5, len = 21)), verbose = FALSE)
m <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK = 2, Q = 21, maxiter = 60)
# compare estimated slopes (align: ref slope array B[item, , dim])
ref_a <- apply(ref$B, 1, function(z) sum(z))   # one nonzero loading per item
cat("max|slope diff|  :", round(max(abs(ref_a - m$a)), 4), "\n")
cat("Sigma off-diag   : ref=", round(ref$variance[1,2],3),
    " proto=", round(m$Sigma[1,2],3), "\n")
cat("deviance ref/prot:", round(ref$deviance,1), "/", round(m$deviance,1), "\n")
```

- [ ] **Step 2: Run and assess agreement**

Run: `Rscript tools/sp4_correctness.R 2>&1 | grep -E "slope diff|Sigma|deviance|Error" | tail -5`
Expected: `max|slope diff|` within ~1e-2–1e-3 and the latent correlation close (both engines estimate the same model on the same quadrature; small differences from the compact M-step/identification are acceptable). If far off, debug the kernel/M-step against this gate before proceeding. Document the achieved agreement in the commit message.

- [ ] **Step 3: Commit**

```bash
git add tools/sp4_correctness.R
git commit -m "sp4: correctness cross-check vs irtc.mml.2pl on small 2-dim data"
```

---

## Task 5: Adaptive-node opt-in (approximation lever)

The engine already takes `adaptive`/`adaptive_threshold` (Task 3). This task verifies the lever works and quantifies its accuracy cost, for use if the exact `Q^D` residual misses the time bar.

**Files:** none new (uses the engine).

- [ ] **Step 1: Measure accuracy vs speed of adaptive mode**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e '
suppressMessages(devtools::load_all("IRTC", quiet=TRUE)); source("tools/sp4_simulate.R")
d <- sp4_simulate(N=20000, I=40, D=4, maxK=4, seed=3)
ex <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK=4, Q=15, adaptive=FALSE, maxiter=30)
ap <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK=4, Q=15, adaptive=TRUE,  maxiter=30)
cat("max|slope diff exact-vs-adaptive|:", round(max(abs(ex$a-ap$a)),4), "\n")
cat("dev rel diff:", round(abs(ex$deviance-ap$deviance)/abs(ex$deviance),5), "\n")
' 2>&1 | grep -E "slope diff|dev rel|Error" | tail -3
```
Expected: adaptive stays close to exact (slopes within ~1e-2). Record the numbers.

- [ ] **Step 2: Commit (if any tuning was needed)**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC tools 2>/dev/null
git commit -m "sp4: verify adaptive-node approximation lever (accuracy vs speed)" --allow-empty
```

---

## Task 6: Feasibility measurement + go/no-go report

**Files:** Create `tools/sp4_feasibility.R`; create `docs/superpowers/sp4-feasibility-report.md`.

- [ ] **Step 1: Write the scaling harness**

```r
# Measure peak memory and per-iteration wall time of the streaming engine on
# 4-dim / 300-item data at increasing N, then extrapolate to N = 1e6.
suppressMessages(devtools::load_all("IRTC", quiet = TRUE)); source("tools/sp4_simulate.R")
measure <- function(N, mode = c("exact","adaptive"), Q = 15, iters = 3) {
  mode <- match.arg(mode)
  d <- sp4_simulate(N = N, I = 300, D = 4, maxK = 4, seed = 1)
  gc(reset = TRUE)
  t0 <- Sys.time()
  m <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK = 4, Q = Q,
                           adaptive = (mode == "adaptive"), maxiter = iters)
  sec_per_iter <- as.numeric(Sys.time() - t0, units = "secs") / iters
  peak_gb <- sum(gc()[, 6]) / 1024
  rm(d); gc()
  c(N = N, sec_per_iter = sec_per_iter, peak_gb = peak_gb)
}
cat(sprintf("cores: %d\n", parallel::detectCores()))
for (N in c(1e4, 5e4, 1e5)) print(round(measure(N, "exact"), 3))
# extrapolate to 1e6: time scales ~linearly in N; memory should stay ~flat
```

- [ ] **Step 2: Run the harness and capture numbers**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript tools/sp4_feasibility.R 2>&1 | grep -E "cores|N =|sec_per_iter|peak_gb" | tail -12
```
Expected: `peak_gb` roughly flat across N (proves bounded memory); `sec_per_iter` roughly linear in N. From these, extrapolate `sec_per_iter` at N=1e6 and multiply by the SQUAREM-effective iteration count (~15–25) for the full-run estimate.

- [ ] **Step 3: Optionally run one N=1e6 confirmation (memory only)**

Run (a single E-step pass at full N to confirm peak memory directly; cap iters=1):
```bash
Rscript -e '
suppressMessages(devtools::load_all("IRTC", quiet=TRUE)); source("tools/sp4_simulate.R")
d <- sp4_simulate(N=1e6, I=300, D=4, maxK=4, seed=1); gc(reset=TRUE)
t0<-Sys.time(); m <- irtc_mml_fast_proto(d$resp, d$dim_of, maxK=4, Q=15, maxiter=1)
cat("1M one-iter sec:", round(as.numeric(Sys.time()-t0,units="secs"),1),
    " peak GB:", round(sum(gc()[,6])/1024,2), "\n")
' 2>&1 | grep -E "1M one-iter|peak|Error|cannot allocate" | tail -3
```
Expected: peak GB well under 8; if it errors with `cannot allocate`, the streaming is not bounded somewhere — find the offending full-N allocation and fix it. (If 1M is too slow even for one iteration to be practical, rely on the extrapolation from Step 2 and note it.)

- [ ] **Step 4: Write the go/no-go report**

Create `docs/superpowers/sp4-feasibility-report.md` containing: the machine (10 cores, 16 GB), the measured `(N, sec_per_iter, peak_gb)` table, the extrapolated full-1M time and peak memory (exact mode, and adaptive mode if needed), the correctness agreement from Task 4, and a clear verdict:
- **PASS** (extrapolated ≤ 30 min and ≤ 8 GB) → recommend SP5 full integration, noting which mode (exact vs adaptive) meets the bar; or
- **GAP** → state the shortfall and the most promising lever (adaptive threshold, fewer nodes Q, Cholesky dimension-recursion to cut the `Q^D` residual, or a coarser convergence tolerance).

- [ ] **Step 5: Final checks + commit**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A
git commit -m "sp4: feasibility harness + go/no-go report (streaming engine on laptop)"
```
Expected: existing suite still `[ FAIL 0 | ... | PASS 31 ]` (the experimental engine did not disturb production), and the report committed.

---

## Self-Review notes (coverage map)

- Spec §1 deliverable (experimental engine + feasibility report, doesn't touch production) → Tasks 2–3 (engine), 6 (report); production untouched verified in Task 6 Step 5.
- Spec §2 math (per-dim L, Q^D joint→marginals + Σ moments, fused) → Task 2 kernel.
- Spec §3 architecture (R loop + SQUAREM + threaded C++ block kernel, bounded memory) → Tasks 2–3.
- Spec §4 validation+measurement (small-data correctness; N-scaling memory+time; go/no-go) → Task 4 (correctness), Task 6 (scaling + verdict).
- Spec §5 scope (between-item 2PL/GPCM, correlated Σ, adaptive opt-in; no regression/groups/weights) → Task 1 simulator + Task 3 engine (constant μ) + Task 5 (adaptive).
- Spec §6/§7 risks/success (Q^D residual measured; bounded memory; ≤30 min/≤8 GB verdict; no new deps; reproducible harness) → Task 6.
- Consistency: `irtc_rcpp_proto_estep` signature (resp, dimj, probs, gridcoord, gw, xnode, Q, maxK, n_threads) is the same in Task 2 (def) and Task 3 (call); `nik` layout `[node, cat, item]` consistent between kernel output and the R `array(E$nik, c(Q,maxK,I))` reshape.
