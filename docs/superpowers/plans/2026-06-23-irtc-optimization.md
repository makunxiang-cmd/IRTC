# IRTC SP3 — Performance Optimization Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Speed up the IRTC MML EM hotpath (especially multidim 2PL) and cut memory, via a `std::thread`-parallel E-step posterior kernel and targeted secondary optimizations, with an exact default mode (bit-near-identical, validated by the existing 23 tests) and an opt-in approximate fast mode.

**Architecture:** Profiling shows `irtc_calcfx_c` (E-step posterior product) is ~80% of multidim runtime; its `(person,node)` cells are independent. Rewrite it as an optimized C++ kernel parallelized by **node columns** (disjoint memory → race-free and bit-identical to single-thread regardless of thread count). Workers touch only raw `double*`/`int*` (no R API off-thread). Wire `control$n_threads` (default all cores) and `control$fast` through the existing control-list mechanism. Secondary: parallelize the 2PL slope M-step, micro-opt `calc_prob`, drop redundant copies, add opt-in node-pruning.

**Tech Stack:** R 4.6.0, Rcpp, C++17 `std::thread` (no new package dependency), pthread.

**Conventions:**
- **Root** = `/Users/makunxiang/Documents/AI编程/R Pack/IRT-C`. Paths relative to it.
- Verify after each task: `Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep '\[ FAIL'` → `[ FAIL 0 | ... | PASS 23 ]` (exact mode unchanged).
- After any cpp change: `Rscript -e 'Rcpp::compileAttributes("IRTC")'`. Remove artifacts before commit: `find IRTC/src -name '*.o' -delete; find IRTC/src -name '*.so' -delete`.
- Do NOT touch DESCRIPTION attribution.

**Spec:** `docs/superpowers/specs/2026-06-23-irtc-optimization-design.md`

---

## Task 1: Build setup + parallel E-step kernel (exact, default single-thread)

**Files:**
- Modify: `IRTC/src/Makevars`, `IRTC/src/Makevars.win`
- Rewrite: `IRTC/src/irtc_caux_export.cpp` (becomes the kernel)
- Delete: `IRTC/src/irtc_caux.c` (plain-C `irtc_calcfx_c` + unused `calcfx_logprobs` no longer needed)
- Regenerate: `IRTC/src/RcppExports.cpp`, `IRTC/R/RcppExports.R`

- [ ] **Step 1: Add C++17 + pthread to Makevars**

Set `IRTC/src/Makevars` to:
```
## Use the R_HOME indirection to support installations of multiple R versions
CXX_STD = CXX17
PKG_LIBS = `$(R_HOME)/bin/Rscript -e "Rcpp:::LdFlags()"` -pthread
PKG_CPPFLAGS = -DBOOST_NO_LONG_LONG -DBOOST_NO_AUTO_PTR -DRCPP_USE_UNWIND_PROTECT -pthread
```
Set `IRTC/src/Makevars.win` to:
```
CXX_STD = CXX17
PKG_LIBS = $(shell $(R_HOME)/bin/Rscript.exe -e "Rcpp:::LdFlags()") -pthread
PKG_CPPFLAGS = -DBOOST_NO_LONG_LONG -DBOOST_NO_AUTO_PTR -DRCPP_USE_UNWIND_PROTECT
```

- [ ] **Step 2: Replace `IRTC/src/irtc_caux_export.cpp` with the optimized + threaded kernel**

```cpp
// E-step posterior kernel: for each (person, node), multiply the response
// probabilities across items. Parallelized over node columns (disjoint
// memory => race-free and bit-identical regardless of thread count).
// Workers touch only raw arrays; all R API use is on the main thread.

#include <Rcpp.h>
#include <thread>
#include <vector>
#include <algorithm>

// Accumulate the product into res[ , l] for node columns [l0, l1).
static void irtc_calcfx_block(double* res, const double* rii, const int* resp,
        int nresp, int nnodes, int nitems, int ncats,
        const std::vector<const int*>& ni, const std::vector<int>& nlen,
        int l0, int l1)
{
    const long stride = (long)nitems * ncats;
    for (int i = 0; i < nitems; i++){
        const int* nii = ni[i];
        const int len = nlen[i];
        for (int k = 0; k < len; k++){
            const int p = nii[k] - 1;                 // 0-based person index
            const int cat = resp[p + (long)i*nresp];  // response category
            const long ridx0 = i + (long)cat*nitems;  // node-independent part
            for (int l = l0; l < l1; l++){
                res[p + (long)l*nresp] *= rii[ridx0 + (long)l*stride];
            }
        }
    }
}

// [[Rcpp::export]]
SEXP irtc_calcfx(SEXP sFx, SEXP sRprobs, SEXP sRespIndList, SEXP sResp,
                 int n_threads = 1)
{
    SEXP dim = Rf_getAttrib(sRprobs, R_DimSymbol);
    int nitems = INTEGER(dim)[0];
    int ncats  = INTEGER(dim)[1];
    int nnodes = INTEGER(dim)[2];
    int nresp  = INTEGER(Rf_getAttrib(sResp, R_DimSymbol))[0];

    SEXP sResult = PROTECT(Rf_allocVector(REALSXP, (R_xlen_t)nresp * nnodes));
    double* res        = REAL(sResult);
    const double* fxin = REAL(sFx);
    const double* rii  = REAL(sRprobs);
    const int* resp    = INTEGER(sResp);

    for (R_xlen_t j = 0; j < (R_xlen_t)nresp * nnodes; j++) res[j] = fxin[j];

    // Extract resp.ind.list pointers on the MAIN thread (no R API in workers).
    std::vector<const int*> ni(nitems);
    std::vector<int> nlen(nitems);
    for (int i = 0; i < nitems; i++){
        SEXP el = VECTOR_ELT(sRespIndList, i);
        ni[i]   = INTEGER(el);
        nlen[i] = LENGTH(el);
    }

    int nt = n_threads < 1 ? 1 : n_threads;
    if (nt > nnodes) nt = nnodes;
    const long work = (long)nresp * nnodes;
    const long THRESHOLD = 2000000;  // small problems stay single-threaded
    if (nt <= 1 || work < THRESHOLD){
        irtc_calcfx_block(res, rii, resp, nresp, nnodes, nitems, ncats, ni, nlen,
                          0, nnodes);
    } else {
        std::vector<std::thread> pool;
        const int per = (nnodes + nt - 1) / nt;
        for (int t = 0; t < nt; t++){
            int l0 = t * per, l1 = std::min(nnodes, l0 + per);
            if (l0 >= l1) break;
            pool.emplace_back(irtc_calcfx_block, res, rii, resp, nresp, nnodes,
                              nitems, ncats, std::cref(ni), std::cref(nlen), l0, l1);
        }
        for (auto& th : pool) th.join();
    }

    SEXP dims = PROTECT(Rf_allocVector(INTSXP, 2));
    INTEGER(dims)[0] = nresp; INTEGER(dims)[1] = nnodes;
    Rf_setAttrib(sResult, R_DimSymbol, dims);
    UNPROTECT(2);
    return sResult;
}
```

- [ ] **Step 3: Delete the obsolete plain-C file**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
git rm IRTC/src/irtc_caux.c
```

- [ ] **Step 4: Regenerate glue and run the test suite (exact, single-thread)**

Run:
```bash
Rscript -e 'Rcpp::compileAttributes("IRTC")'
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL|linker|undefined|Error"
```
Expected: `[ FAIL 0 | WARN 0 | SKIP 0 | PASS 23 ]`. The R wrapper still calls `irtc_calcfx(...)` without `n_threads`, so the C++ default `n_threads=1` runs the single-thread path → results bit-identical to before. If linking fails on threads, confirm `-pthread` is in both `PKG_LIBS` and `PKG_CPPFLAGS`.

- [ ] **Step 5: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC
git commit -m "perf: rewrite E-step kernel as parallel C++ (single-thread default, exact)"
```

---

## Task 2: Wire `control$n_threads` (default all cores) + determinism

**Files:**
- Modify: `IRTC/R/irtc_calc_posterior.R`, `IRTC/R/irtc_mml_control_list_define.R`, `IRTC/R/irtc.mml.R`, `IRTC/R/irtc.mml.2pl.R`
- Create: `IRTC/tests/testthat/test-parallel.R`

- [ ] **Step 1: Thread `n_threads` through the E-step wrapper**

In `IRTC/R/irtc_calc_posterior.R`: add `n_threads = 1L` to the `irtc_calc_posterior` signature, and change the kernel call from
```r
    fx <- irtc_calcfx(fx, rprobs, resp.ind.list, resp)
```
to
```r
    fx <- irtc_calcfx(fx, rprobs, resp.ind.list, resp, n_threads)
```

- [ ] **Step 2: Add the control default (all cores)**

In `IRTC/R/irtc_mml_control_list_define.R`, after the existing `con$...` defaults (e.g. just before `con$increment.factor <- 1`), add:
```r
    #* threading
    nthr <- tryCatch(parallel::detectCores(), error=function(e) 1L)
    if (is.na(nthr) || nthr < 1L) nthr <- 1L
    con$n_threads <- as.integer(nthr)
```

- [ ] **Step 3: Pass `n_threads` at the E-step call sites**

In BOTH `IRTC/R/irtc.mml.R` and `IRTC/R/irtc.mml.2pl.R`: at each `irtc_calc_posterior( rprobs=..., gwt=..., ... )` call (two per file), add the argument `n_threads=n_threads`. Example:
```r
        res.hwt <- irtc_calc_posterior( rprobs=rprobs, gwt=gwt, resp=resp, nitems=nitems,
                        resp.ind.list=resp.ind.list, ..., n_threads=n_threads )
```
Also add `n_threads` to the top-of-function NULL initialiser line (so `R CMD check` sees a binding), e.g. change `R <- trim_increment <- NULL` to `R <- trim_increment <- n_threads <- NULL` in both files. (The real value is injected by `irtc_assign_list_elements` from `con$n_threads`.)

- [ ] **Step 4: Verify exact tests still pass (now running multi-threaded by default)**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
```
Expected: `[ FAIL 0 | ... | PASS 23 ]`. (Default now uses all cores; results remain bit-identical because each node column is computed by one thread.)

- [ ] **Step 5: Write the determinism test `IRTC/tests/testthat/test-parallel.R`**

```r
# Parallel E-step must be deterministic: thread count does not change results.

test_that("irtc.mml.2pl is identical for 1 vs 4 threads (multidim)", {
  data(data.sim.rasch)
  set.seed(1)
  resp <- data.sim.rasch[sample(seq_len(nrow(data.sim.rasch)), 800), 1:20]
  Q <- matrix(0, 20, 2); Q[1:10, 1] <- 1; Q[11:20, 2] <- 1
  m1 <- irtc.mml.2pl(resp = resp, irtmodel = "2PL", Q = Q,
                     control = list(n_threads = 1, nodes = seq(-4, 4, len = 11)),
                     verbose = FALSE)
  m4 <- irtc.mml.2pl(resp = resp, irtmodel = "2PL", Q = Q,
                     control = list(n_threads = 4, nodes = seq(-4, 4, len = 11)),
                     verbose = FALSE)
  expect_equal(as.numeric(m1$xsi$xsi), as.numeric(m4$xsi$xsi), tolerance = 1e-12)
  expect_equal(as.numeric(m1$B),        as.numeric(m4$B),        tolerance = 1e-12)
  expect_equal(m1$deviance,             m4$deviance,             tolerance = 1e-12)
})

test_that("irtc.mml is identical for 1 vs 4 threads", {
  data(data.sim.rasch)
  m1 <- irtc.mml(resp = data.sim.rasch, control = list(n_threads = 1), verbose = FALSE)
  m4 <- irtc.mml(resp = data.sim.rasch, control = list(n_threads = 4), verbose = FALSE)
  expect_equal(as.numeric(m1$xsi$xsi), as.numeric(m4$xsi$xsi), tolerance = 1e-12)
  expect_equal(m1$deviance, m4$deviance, tolerance = 1e-12)
})
```

- [ ] **Step 6: Run tests + commit**

```bash
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC
git commit -m "perf: wire control\$n_threads (default all cores) + determinism tests"
```
Expected before commit: `[ FAIL 0 | ... | PASS 25 ]` (23 + 2 determinism tests).

---

## Task 3: Parallelize the 2PL slope M-step suffstat kernel

The kernel `irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat` accumulates per-item rows of `xbar`/`xxf`/`xbar2` (indexed by item). Item rows are disjoint, so partitioning items across threads is race-free — provided threads write through raw pointers (no Rcpp object construction off-thread).

**Files:** Modify `IRTC/src/irtc_rcpp_mml_2pl.cpp`; signature gains `int n_threads = 1`; thread it from `IRTC/R/irtc_mml_2pl_mstep_slope.R`.

- [ ] **Step 1: Refactor the kernel to a raw-pointer worker over items**

In `IRTC/src/irtc_rcpp_mml_2pl.cpp`:
1. Allocate the result matrices (`xbar`, `xbar2`, `xxf`, `rpr_it`/`xtemp` as needed) on the main thread as before, and obtain raw pointers via `.begin()` (or `REAL(...)`).
2. Move the per-item accumulation body into a `static void` worker `f(item_lo, item_hi, raw pointers...)` that reads `rprobs`/`theta`/`itemwt` (raw) and writes only rows in `[item_lo, item_hi)` of `xbar/xxf/xbar2`. Per-item temporaries (e.g. `rpr_it`) must be thread-local stack/`std::vector`, not shared.
3. Add `int n_threads = 1` to the `// [[Rcpp::export]]` signature. Partition the processed items across `min(n_threads, nitems)` threads (single-thread path when `n_threads<=1` or item count small), `join()` all.

> The numeric body is unchanged from the current implementation — only the loop is split across threads writing disjoint item rows, and Rcpp sugar in the inner loops is replaced by raw-pointer indexing so nothing constructs R objects off-thread.

- [ ] **Step 2: Pass `n_threads` from the R caller**

In `IRTC/R/irtc_mml_2pl_mstep_slope.R`, locate the `irtc_rcpp_mml_2pl_mstep_item_slopes_suffstat( ... )` call and add `n_threads=n_threads` (the function `irtc_mml_2pl_mstep_slope` must receive `n_threads`; pass it from `irtc.mml.2pl.R`'s slope M-step call, which already has `n_threads` in scope). If `irtc_mml_2pl_mstep_slope` does not take `n_threads`, add it as a parameter (default `1L`) and forward it.

- [ ] **Step 3: Regenerate, verify exact + determinism**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'Rcpp::compileAttributes("IRTC")'
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
```
Expected: `[ FAIL 0 | ... | PASS 25 ]` — both the bit-exact 2PL regression and the 1-vs-4-thread determinism test still pass (proves the threaded slope M-step matches single-thread).

- [ ] **Step 4: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC
git commit -m "perf: parallelize 2PL slope M-step suffstat over items (raw-pointer worker)"
```

---

## Task 4: `calc_prob` micro-opt + memory

**Files:** Modify `IRTC/R/irtc_calc_posterior.R` (drop dead copy); `IRTC/src/irtc_rcpp_calc_prob.cpp` (reduce temporaries).

- [ ] **Step 1: Remove the dead `fx0 <- fx` copy**

In `IRTC/R/irtc_calc_posterior.R`, delete the line `fx0 <- fx` (the variable `fx0` is never read afterwards). This removes one full `nresp x nnodes` allocation per E-step call.

- [ ] **Step 2: Reduce temporaries in `calc_prob`**

In `IRTC/src/irtc_rcpp_calc_prob.cpp`, hoist invariant allocations out of inner loops and reuse buffers where a temporary is allocated per node/iteration (do not change the math). Keep the exported signature unchanged.

- [ ] **Step 3: Verify exact + measure peak memory delta**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'Rcpp::compileAttributes("IRTC")'
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
Rscript -e '
suppressMessages(devtools::load_all("IRTC", quiet=TRUE))
load("IRTC/data/data.sim.rasch.rda"); set.seed(1)
resp <- data.sim.rasch[sample(seq_len(nrow(data.sim.rasch)),2000), 1:30]
Q <- matrix(0,30,3); for(i in 1:30) Q[i,((i-1)%%3)+1] <- 1
gc(reset=TRUE)
m <- irtc.mml.2pl(resp=resp, irtmodel="2PL", Q=Q, control=list(nodes=seq(-5,5,len=15)), verbose=FALSE)
print(gc())' 2>&1 | grep -E "\[ FAIL|Max" | tail -6
```
Expected: `[ FAIL 0 | ... | PASS 25 ]`, and the reported max memory used is no higher than before (lower if the copy removal helps).

- [ ] **Step 4: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC
git commit -m "perf: drop dead E-step copy; trim calc_prob temporaries"
```

---

## Task 5: Opt-in fast (approximate) mode — node pruning

**Files:** Modify `IRTC/R/irtc_mml_control_list_define.R` (defaults), `IRTC/R/irtc_calc_posterior.R` (prune branch); create `IRTC/tests/testthat/test-fastmode.R`.

- [ ] **Step 1: Add fast-mode control defaults**

In `IRTC/R/irtc_mml_control_list_define.R`, alongside the threading default, add:
```r
    #* fast (approximate) mode
    con$fast <- FALSE
    con$fast_threshold <- 1e-6
```
Add `fast` and `fast_threshold` to the NULL initialiser line in `irtc.mml.R` and `irtc.mml.2pl.R` (same pattern as `n_threads` in Task 2 Step 3).

- [ ] **Step 2: Prune negligible-weight nodes in the E-step**

In `IRTC/R/irtc_calc_posterior.R`, add `fast = FALSE, fast_threshold = 1e-6` to the signature. When `fast` is TRUE and `snodes == 0` (deterministic quadrature), restrict the per-person posterior product and normalization to the node columns whose prior weight `colSums(gwt)` (proportional to node density) exceeds `fast_threshold * max(colSums(gwt))`, treating the rest as zero contribution. Keep the exact path (default) untouched:
```r
    keep <- TRUE
    if (fast && snodes == 0) {
        w <- colSums(gwt)
        keep <- w >= fast_threshold * max(w)
    }
```
Apply `keep` so pruned columns are skipped in the `rfx <- rowSums(fx)` / `hwt <- fx / rfx` aggregation (e.g. zero out `fx[, !keep]` before normalization). Pass `fast`/`fast_threshold` from the two EM functions' call sites (add the args, as for `n_threads`).

- [ ] **Step 3: Write `IRTC/tests/testthat/test-fastmode.R`**

```r
# Fast (approximate) mode: opt-in, default off; close to exact but faster.

test_that("default mode is exact (fast is off by default)", {
  data(data.sim.rasch)
  m_def  <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL", verbose = FALSE)
  m_slow <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL",
                         control = list(fast = FALSE), verbose = FALSE)
  expect_equal(m_def$deviance, m_slow$deviance, tolerance = 1e-10)
})

test_that("fast mode stays close to exact", {
  data(data.sim.rasch)
  m_exact <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL", verbose = FALSE)
  m_fast  <- irtc.mml.2pl(resp = data.sim.rasch, irtmodel = "2PL",
                          control = list(fast = TRUE), verbose = FALSE)
  expect_equal(as.numeric(m_fast$xsi$xsi), as.numeric(m_exact$xsi$xsi), tolerance = 1e-2)
  rel <- abs(m_fast$deviance - m_exact$deviance) / abs(m_exact$deviance)
  expect_lt(rel, 1e-3)
})
```

- [ ] **Step 4: Run tests + commit**

```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
git add -A IRTC
git commit -m "perf: add opt-in fast mode (quadrature node pruning) + accuracy tests"
```
Expected: `[ FAIL 0 | ... | PASS 27 ]` (25 + 2 fast-mode tests).

---

## Task 6: Benchmark + final validation

**Files:** Create `tools/benchmark.R`; update `IRTC/man/irtc.mml.2pl.Rd` (document new control args).

- [ ] **Step 1: Write `tools/benchmark.R`**

```r
# Reproducible benchmark for the multidim 2PL EM hotpath.
suppressMessages(devtools::load_all("IRTC", quiet = TRUE))
load("IRTC/data/data.sim.rasch.rda")
set.seed(1)
resp <- data.sim.rasch[sample(seq_len(nrow(data.sim.rasch)), 2000), 1:30]
Q <- matrix(0, 30, 3); for (i in 1:30) Q[i, ((i - 1) %% 3) + 1] <- 1
ctrl <- function(nt, fast = FALSE) list(nodes = seq(-5, 5, len = 15),
                                        n_threads = nt, fast = fast)
bench <- function(nt, fast = FALSE) {
  t0 <- Sys.time()
  m <- irtc.mml.2pl(resp = resp, irtmodel = "2PL", Q = Q,
                    control = ctrl(nt, fast), verbose = FALSE)
  as.numeric(Sys.time() - t0, units = "secs")
}
cat(sprintf("cores detected: %d\n", parallel::detectCores()))
cat(sprintf("exact  1 thread : %.2f s\n", bench(1)))
cat(sprintf("exact  4 threads: %.2f s\n", bench(4)))
cat(sprintf("exact  allcores : %.2f s\n", bench(parallel::detectCores())))
cat(sprintf("fast   allcores : %.2f s\n", bench(parallel::detectCores(), fast = TRUE)))
```

- [ ] **Step 2: Run the benchmark and record before/after**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript tools/benchmark.R 2>&1 | grep -E "cores|thread|allcores|fast"
```
Expected: multi-thread wall time meaningfully below 1-thread (target ≥2× on 4 cores for this 3-dim case), and fast mode faster still. Record the numbers in the commit message. (Baseline 1-thread here corresponds to the pre-SP3 ~36 s on the same workload.)

- [ ] **Step 3: Document the new control arguments**

In `IRTC/man/irtc.mml.2pl.Rd` (and optionally `irtc.mml.Rd`), extend the `control` `\item` to mention `n_threads` (default all cores), `fast` (default FALSE), and `fast_threshold`.

- [ ] **Step 4: Final build + check + full test**

Run:
```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
rm -rf IRTC.Rcheck IRTC_0.1.0.tar.gz
R CMD build IRTC >/tmp/build.log 2>&1 && R CMD check IRTC_0.1.0.tar.gz --no-manual 2>&1 | grep -E "NOTE|WARNING|ERROR|Status:" | head -15
Rscript -e 'suppressWarnings(devtools::test("IRTC"))' 2>&1 | grep -E "\[ FAIL"
```
Expected: `Status: OK` and `[ FAIL 0 | ... | PASS 27 ]`. Fix any `R CMD check` item (e.g. document new args) and re-run until OK.

- [ ] **Step 5: Commit**

```bash
find IRTC/src -name '*.o' -delete 2>/dev/null; find IRTC/src -name '*.so' -delete 2>/dev/null
rm -rf IRTC.Rcheck IRTC_0.1.0.tar.gz
git add -A
git commit -m "finalize SP3: benchmark + docs; R CMD check OK; exact mode bit-identical"
```

---

## Self-Review notes (coverage map)

- Spec §3 (std::thread, default all cores, deterministic node-partition, size threshold) → Task 1 (kernel), Task 2 (wiring + determinism test).
- Spec §4.1 E-step kernel → Task 1. §4.2 2PL slope M-step → Task 3. §4.3 calc_prob → Task 4. §4.4 memory → Task 4.
- Spec §5 opt-in fast mode → Task 5.
- Spec §6 validation: exact tests green (every task), determinism (Task 2), fast accuracy (Task 5), benchmark (Task 6), R CMD check (Task 6).
- Spec §7 build (CXX17 + pthread, no new dep) → Task 1 Step 1.
- Type consistency: `n_threads` flows control_list_define → EM-function local (via assign_list_elements) → `irtc_calc_posterior(n_threads=)` → `irtc_calcfx(..., n_threads)`; `fast`/`fast_threshold` flow the same way; kernel signature `irtc_calcfx(..., int n_threads=1)` matches the R call arity.
