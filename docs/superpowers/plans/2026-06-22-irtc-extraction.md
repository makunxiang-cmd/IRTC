# IRTC Extraction Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Extract the full functionality of TAM's `tam.mml` into a streamlined, self-contained R package named **IRTC**, exposing it as `irtc.mml` with an `irtc` result class.

**Architecture:** Compile-driven extraction. Seed IRTC with the transitive dependency closure of `tam.mml` (R helpers + the C++/Rcpp files that contain the needed `tam_rcpp_*` functions), wire up `DESCRIPTION`/`NAMESPACE`/`src`, then iterate `devtools::load_all` + `R CMD check` until green. Inline the few `CDM` helpers and define the `IRT.*` generics locally so the package needs no CDM. Rename the public surface to `irtc.*`. Finally reverse-trim out-of-scope files (2PL/3PL/MFR subtrees, peripheral `.cpp`) while keeping check green.

**Tech Stack:** R 4.6.0, Rcpp, RcppArmadillo, base/recommended packages (stats, utils, methods, graphics, MASS), testthat for tests, devtools/pkgbuild for the iteration loop.

**Source of truth:** `TAM-master/` (TAM 4.4-2, GPL ≥ 2, Robitzsch et al.). All paths below are relative to the project root `/Users/makunxiang/Documents/AI编程/R Pack/IRT-C/`.

**Spec:** `docs/superpowers/specs/2026-06-22-irtc-extraction-design.md`

---

## Conventions used throughout

- **Root** = `/Users/makunxiang/Documents/AI编程/R Pack/IRT-C`
- **Iteration loop oracle**: `Rscript -e 'devtools::load_all("IRTC")'` (compiles `src/` via pkgbuild and loads R). Use this for fast feedback. Use `R CMD build` + `R CMD check` only at phase boundaries (Phase 5, 12, 13).
- After every cpp change, regenerate exports: `Rscript -e 'Rcpp::compileAttributes("IRTC")'`.
- Commit after each task with the exact message shown.

---

## Phase 0: Prerequisites

### Task 0: Verify toolchain and install RcppArmadillo

**Files:** none (environment setup)

- [ ] **Step 1: Confirm toolchain + missing deps**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'cat(R.version.string,"\n"); for(p in c("Rcpp","RcppArmadillo","devtools","pkgbuild","testthat","MASS")) cat(sprintf("%-14s %s\n",p,requireNamespace(p,quietly=TRUE)))'
```
Expected: `Rcpp TRUE`, `RcppArmadillo FALSE`, `devtools TRUE`, `pkgbuild TRUE`, `testthat TRUE`, `MASS TRUE`.

- [ ] **Step 2: Install RcppArmadillo (required — core cpp uses `arma::`)**

Run:
```bash
Rscript -e 'install.packages("RcppArmadillo", repos="https://cloud.r-project.org")'
```
Expected: `* DONE (RcppArmadillo)`.
If offline/blocked: STOP and report — the core `tam_rcpp_calc_prob.cpp` / `tam_rcpp_calc_suff_stat.cpp` / `tam_rcpp_helper.cpp` use Armadillo and cannot compile without it.

- [ ] **Step 3: Verify install**

Run: `Rscript -e 'cat(requireNamespace("RcppArmadillo", quietly=TRUE))'`
Expected: `TRUE`

- [ ] **Step 4: Commit** (no code yet — skip commit; proceed)

---

## Phase 1: Scaffold the IRTC package skeleton

### Task 1: Create directory layout and DESCRIPTION

**Files:**
- Create: `IRTC/DESCRIPTION`
- Create: `IRTC/.Rbuildignore`
- Create dirs: `IRTC/R`, `IRTC/src`, `IRTC/man`, `IRTC/data`, `IRTC/tests/testthat`

- [ ] **Step 1: Make directories**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
mkdir -p IRTC/R IRTC/src IRTC/man IRTC/data IRTC/tests/testthat
```

- [ ] **Step 2: Write `IRTC/DESCRIPTION`**

```
Package: IRTC
Type: Package
Title: Marginal Maximum Likelihood Estimation for Item Response Models
Version: 0.1.0
Date: 2026-06-22
Authors@R: c(
    person("Alexander", "Robitzsch", role = "aut",
           comment = c(ORCID = "0000-0002-8226-3132")),
    person("Thomas", "Kiefer", role = "aut"),
    person("Margaret", "Wu", role = "aut"))
Description: A streamlined, self-contained extraction of the marginal
    maximum likelihood estimation core (the tam.mml function) from the
    TAM package. Supports unidimensional and multidimensional fixed-slope
    item response models (Rasch/1PL, partial credit, rating scale),
    latent regression, multiple groups, and case weights. Derived from
    TAM (Robitzsch, Kiefer, Wu).
License: GPL (>= 2)
Imports: Rcpp, stats, utils, methods, graphics, MASS
LinkingTo: Rcpp, RcppArmadillo
Encoding: UTF-8
NeedsCompilation: yes
```

- [ ] **Step 3: Write `IRTC/.Rbuildignore`**

```
^.*\.Rproj$
^\.Rproj\.user$
^\.DS_Store$
```

- [ ] **Step 4: Verify DESCRIPTION parses**

Run: `Rscript -e 'cat(read.dcf("IRTC/DESCRIPTION")[,"Package"])'`
Expected: `IRTC`

- [ ] **Step 5: Commit**

```bash
git add IRTC/DESCRIPTION IRTC/.Rbuildignore
git commit -m "scaffold: create IRTC package skeleton and DESCRIPTION"
```

---

## Phase 2: Seed the C++/Rcpp sources

The core needs these `.cpp`/`.c` files (verified to contain the `tam_rcpp_*` functions reachable from `tam.mml`). Seed generously now; trim in Phase 12.

### Task 2: Copy native sources and build files

**Files:**
- Create (copy): `IRTC/src/*.cpp`, `IRTC/src/tam_caux.c`, `IRTC/src/Makevars`, `IRTC/src/Makevars.win`
- Modify (regenerate later): `IRTC/src/RcppExports.cpp`, `IRTC/src/init.c`

- [ ] **Step 1: Copy the candidate cpp/c sources + Makevars**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
for f in tam_rcpp_calc_exp tam_rcpp_calc_prob tam_rcpp_calc_suff_stat \
         tam_rcpp_helper tam_rcpp_mml_proc tam_rcpp_prior_normal_density \
         tam_rcpp_rowcumsums tam_rcpp_mml_2pl tam_rcpp_mml_3pl tam_rcpp_mml_mfr; do
  cp "TAM-master/src/$f.cpp" IRTC/src/
done
cp TAM-master/src/tam_caux.c IRTC/src/
cp TAM-master/src/Makevars IRTC/src/
cp TAM-master/src/Makevars.win IRTC/src/
ls IRTC/src/
```
Expected: the 10 `.cpp` files + `tam_caux.c` + both Makevars listed.

> Note: `RcppExports.cpp` and `init.c` are intentionally NOT copied — they are regenerated next so registrations match the new package name and the reduced function set.

- [ ] **Step 2: Regenerate Rcpp glue (RcppExports.cpp + RcppExports.R)**

Run:
```bash
Rscript -e 'Rcpp::compileAttributes("IRTC")'
ls IRTC/src/RcppExports.cpp IRTC/R/RcppExports.R
```
Expected: both files now exist.

- [ ] **Step 3: Verify Makevars references no package-specific paths**

Run: `grep -n "inst/include\|TAM" IRTC/src/Makevars`
Expected: a `-I../inst/include` include flag. If present, create the include dir so the flag resolves:
```bash
mkdir -p IRTC/inst/include
[ -d TAM-master/inst/include ] && cp -R TAM-master/inst/include/. IRTC/inst/include/ || true
ls IRTC/inst/include 2>/dev/null || echo "no inst/include needed"
```

- [ ] **Step 4: Commit**

```bash
git add IRTC/src IRTC/R/RcppExports.R IRTC/inst 2>/dev/null
git commit -m "seed: copy core C++/Rcpp sources and regenerate exports"
```

---

## Phase 3: Seed the R dependency closure

### Task 3: Copy the transitive R-file closure of `tam.mml`

**Files:**
- Create (copy): ~128 `R/*.R` files reachable from `tam.mml` (computed by the script below)

- [ ] **Step 1: Write and run the closure-seeding script**

Run (this is the exact, reproducible seeding step):
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
python3 - <<'PY'
import os, re, glob, shutil
from collections import deque
src="TAM-master/R"; dst="IRTC/R"
defs={}; filefuncs={}
pat=re.compile(r'^([A-Za-z][A-Za-z0-9._]*)\s*<-\s*function', re.M)
for f in glob.glob(os.path.join(src,"*.R")):
    txt=open(f,encoding="utf-8",errors="ignore").read()
    names=set(m.group(1) for m in pat.finditer(txt))
    for n in names: defs.setdefault(n,f)
    filefuncs[f]=(txt,names)
allnames=set(defs)
seen=set(); q=deque(["tam.mml"]); needed=set()
tok=re.compile(r'[A-Za-z][A-Za-z0-9._]*')
while q:
    fn=q.popleft()
    if fn in seen: continue
    seen.add(fn); f=defs.get(fn)
    if not f: continue
    needed.add(f); txt,_=filefuncs[f]
    for t in set(tok.findall(txt)):
        if t in allnames and t not in seen: q.append(t)
for f in sorted(needed):
    shutil.copy(f, os.path.join(dst, os.path.basename(f)))
print("Copied", len(needed), "R files into IRTC/R")
PY
ls IRTC/R/*.R | wc -l
```
Expected: `Copied 129 R files` (or close), and the count includes the already-present `RcppExports.R`.

- [ ] **Step 2: Sanity check the entry point is present**

Run: `ls IRTC/R/tam.mml.R IRTC/R/zzz.R IRTC/R/tamcat.R`
Expected: all three exist.

- [ ] **Step 3: Commit**

```bash
git add IRTC/R
git commit -m "seed: copy R dependency closure of tam.mml"
```

---

## Phase 4: Hand-write NAMESPACE

### Task 4: Create a minimal, correct NAMESPACE

**Files:**
- Create: `IRTC/NAMESPACE`

- [ ] **Step 1: Write `IRTC/NAMESPACE`** (exports the entry point + base S3 methods; imports what the core needs; registers the dynlib)

```
useDynLib(IRTC, .registration=TRUE)

importFrom(Rcpp, evalCpp)
importFrom(stats, dnorm, pnorm, qnorm, rnorm, sd, var, weighted.mean,
           optim, optimize, terms, model.matrix, na.omit, aggregate,
           cov2cor, runif)
importFrom(utils, packageDescription)
importFrom(graphics, plot)
importFrom(methods, is)
importFrom(MASS, ginv, mvrnorm)

export(tam.mml)

S3method(summary, tam)
S3method(print, tam)
S3method(plot, tam)
S3method(logLik, tam)
S3method(anova, tam)
```

> The `IRT.*` S3 methods are intentionally omitted here; they are added in Phase 7 once the generics are defined locally. Function/class names are still `tam.mml`/`tam` at this phase; they are renamed in Phase 8.

- [ ] **Step 2: Commit**

```bash
git add IRTC/NAMESPACE
git commit -m "scaffold: hand-written NAMESPACE for core entry point"
```

---

## Phase 5: First compile + load, iterate to a clean load

This is the heart of the compile-driven approach. The `load_all` error messages drive what to fix.

### Task 5: Make `devtools::load_all("IRTC")` succeed

**Files:** various under `IRTC/R/` and `IRTC/src/` as errors dictate.

- [ ] **Step 1: Attempt load (expect failures)**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
Rscript -e 'devtools::load_all("IRTC")' 2>&1 | tail -40
```
Expected at first: a compile error, OR a load error such as `object 'CDM' not found` / `could not find function "<x>"` / `there is no package called 'CDM'`.

- [ ] **Step 2: Resolve missing-symbol errors by pulling the named file from TAM-master**

For each `could not find function "FOO"` or undefined symbol reported:
```bash
# find which TAM file defines FOO and copy it in
grep -lE "^FOO[[:space:]]*<-[[:space:]]*function" "TAM-master/R/"*.R
cp "TAM-master/R/<that-file>.R" IRTC/R/
```
Re-run Step 1. Repeat until no "could not find function" remains.

- [ ] **Step 3: Resolve `import(CDM)` breakage**

`zzz.R` and some helpers reference the package name `"TAM"` and CDM. Edit:
- In `IRTC/R/zzz.R`: replace both `packageDescription("TAM")` occurrences with `packageDescription("IRTC")`, and replace any `version <- function(pkg="TAM")` default with `"IRTC"`.
- Any remaining `CDM::` calls are handled in Phase 7; for now, if `load_all` fails on a specific `CDM::` symbol, note it for Phase 7 and stub it minimally so loading proceeds.

Run Step 1 again after edits.

- [ ] **Step 4: Confirm clean load**

Run: `Rscript -e 'devtools::load_all("IRTC"); cat("LOADED OK\n")'`
Expected: ends with `LOADED OK` and no errors (warnings about S3 methods are acceptable for now).

- [ ] **Step 5: Commit**

```bash
git add -A IRTC
git commit -m "build: package loads cleanly via load_all (pre-rename)"
```

---

## Phase 6: First successful estimation run

### Task 6: Run `tam.mml` end-to-end on a real dataset

**Files:** `IRTC/R/*` as needed; copy one dataset for the smoke test.

- [ ] **Step 1: Stage a dataset for the smoke test**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
cp TAM-master/data/data.sim.rasch.rda IRTC/data/
```

- [ ] **Step 2: Run a 1PL estimation smoke test**

Run:
```bash
Rscript -e '
devtools::load_all("IRTC")
load("IRTC/data/data.sim.rasch.rda")
mod <- tam.mml(resp=data.sim.rasch, verbose=FALSE)
cat("xsi[1:3]:", round(mod$xsi$xsi[1:3],4), "\n")
cat("deviance:", round(mod$deviance,3), "\n")
cat("RUN OK\n")' 2>&1 | tail -25
```
Expected: prints three finite `xsi` values, a finite `deviance`, and `RUN OK`. If it errors with a missing function/object, copy that file from `TAM-master/R/` (as in Task 5 Step 2) and re-run.

- [ ] **Step 3: Run a multi-category (PCM) smoke test**

Run:
```bash
cp TAM-master/data/data.gpcm.rda IRTC/data/
Rscript -e '
devtools::load_all("IRTC")
load("IRTC/data/data.gpcm.rda")
mod <- tam.mml(resp=data.gpcm, irtmodel="PCM", verbose=FALSE)
cat("npars:", length(mod$xsi$xsi), " dev:", round(mod$deviance,3), "\nRUN OK\n")' 2>&1 | tail -20
```
Expected: finite values + `RUN OK`.

- [ ] **Step 4: Commit**

```bash
git add -A IRTC
git commit -m "build: tam.mml runs end-to-end (1PL + PCM smoke tests pass)"
```

---

## Phase 7: Self-containment — inline CDM helpers, define IRT.* generics

### Task 7a: Replace `CDM::CDM_rmvnorm` and other CDM calls

**Files:**
- Create: `IRTC/R/irtc_cdm_compat.R`
- Modify: any `IRTC/R/*.R` that calls `CDM::`

- [ ] **Step 1: Find every CDM reference still present**

Run: `grep -rnoE "CDM::[A-Za-z0-9_.]+|import\(CDM\)" IRTC/R/ | sort -u`
Expected: a short list (primarily `CDM::CDM_rmvnorm`).

- [ ] **Step 2: Create `IRTC/R/irtc_cdm_compat.R`** with self-contained replacements

```r
## Self-contained replacements for the few CDM helpers used by tam.mml.

# Multivariate normal sampler (drop-in for CDM::CDM_rmvnorm)
CDM_rmvnorm <- function(n, mean=NULL, sigma=NULL, ...)
{
    p <- if (!is.null(sigma)) ncol(sigma) else length(mean)
    if (is.null(mean)) mean <- rep(0, p)
    if (is.null(sigma)) sigma <- diag(p)
    MASS::mvrnorm(n=n, mu=mean, Sigma=sigma)
}
```

- [ ] **Step 3: Rewrite `CDM::CDM_rmvnorm(` call sites to `CDM_rmvnorm(`**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
grep -rl "CDM::CDM_rmvnorm" IRTC/R/ | while read f; do
  perl -pi -e 's/CDM::CDM_rmvnorm/CDM_rmvnorm/g' "$f"
done
grep -rnoE "CDM::[A-Za-z0-9_.]+" IRTC/R/ || echo "no CDM:: calls remain"
```
For any *other* `CDM::xxx` that remains, add a self-contained equivalent to `irtc_cdm_compat.R` (most are thin wrappers around base/MASS) and rewrite the call site the same way. Expected end state: `no CDM:: calls remain`.

- [ ] **Step 4: Verify load + smoke test still pass**

Run:
```bash
Rscript -e 'devtools::load_all("IRTC"); load("IRTC/data/data.sim.rasch.rda"); m<-tam.mml(resp=data.sim.rasch,verbose=FALSE); cat("dev:",round(m$deviance,3),"OK\n")' 2>&1 | tail -8
```
Expected: finite deviance + `OK`.

- [ ] **Step 5: Commit**

```bash
git add IRTC/R
git commit -m "self-contained: inline CDM_rmvnorm via MASS, drop CDM:: calls"
```

### Task 7b: Define the `IRT.*` generics locally and register methods

**Files:**
- Create: `IRTC/R/irtc_IRT_generics.R`
- Modify: `IRTC/NAMESPACE`

- [ ] **Step 1: Confirm which IRT.* methods exist for the `tam` class**

Run: `grep -hoE "^IRT\.[A-Za-z.]+\.tam" IRTC/R/IRT.*.R 2>/dev/null | sort -u`
Expected: methods like `IRT.likelihood.tam`, `IRT.posterior.tam`, `IRT.irfprob.tam`, `IRT.factor.scores.tam`, `IRT.expectedCounts.tam` (whichever files were pulled into the closure).

- [ ] **Step 2: Create `IRTC/R/irtc_IRT_generics.R`** defining a `UseMethod` generic for each (no CDM needed)

```r
## Local S3 generics (originally provided by CDM). Defined here so IRTC
## is self-contained. One generic per IRT.* method present in the package.

IRT.likelihood     <- function(object, ...) UseMethod("IRT.likelihood")
IRT.posterior      <- function(object, ...) UseMethod("IRT.posterior")
IRT.irfprob        <- function(object, ...) UseMethod("IRT.irfprob")
IRT.factor.scores  <- function(object, ...) UseMethod("IRT.factor.scores")
IRT.expectedCounts <- function(object, ...) UseMethod("IRT.expectedCounts")
```

> If Step 1 shows a different set, add/remove generics to match exactly the `IRT.*.tam` methods that exist. Do not define a generic whose method is not present, and do not leave a method without its generic.

- [ ] **Step 3: Register generics + methods in `IRTC/NAMESPACE`**

Add to `IRTC/NAMESPACE` (matching the set from Step 1):
```
export(IRT.likelihood)
export(IRT.posterior)
export(IRT.irfprob)
export(IRT.factor.scores)
export(IRT.expectedCounts)

S3method(IRT.likelihood, tam)
S3method(IRT.posterior, tam)
S3method(IRT.irfprob, tam)
S3method(IRT.factor.scores, tam)
S3method(IRT.expectedCounts, tam)
```

- [ ] **Step 4: Load and exercise one IRT.* method**

Run:
```bash
Rscript -e '
devtools::load_all("IRTC")
load("IRTC/data/data.sim.rasch.rda")
m <- tam.mml(resp=data.sim.rasch, verbose=FALSE)
lik <- IRT.likelihood(m)
cat("likelihood dim:", paste(dim(lik), collapse="x"), "\nOK\n")' 2>&1 | tail -10
```
Expected: a dimension printout + `OK`. If a method body calls a still-missing helper, copy it from `TAM-master/R/` and re-run.

- [ ] **Step 5: Commit**

```bash
git add IRTC/R IRTC/NAMESPACE
git commit -m "self-contained: define IRT.* generics locally and register methods"
```

---

## Phase 8: Rename public surface to `irtc.*`

Internal helpers (`tam_mml_*`, `tam_rcpp_*`) keep their names. Only the entry point and the result class change.

### Task 8: Rename `tam.mml`→`irtc.mml` and class `tam`→`irtc`

**Files:**
- Rename: `IRTC/R/tam.mml.R` → `IRTC/R/irtc.mml.R`
- Modify: that file, all S3 method files, `IRTC/NAMESPACE`

- [ ] **Step 1: Rename the entry-point function and file**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
git mv IRTC/R/tam.mml.R IRTC/R/irtc.mml.R
perl -pi -e 's/\btam\.mml\b/irtc.mml/g' IRTC/R/irtc.mml.R
```

- [ ] **Step 2: Change the class assigned to the result object**

In `IRTC/R/irtc.mml.R`, find where the class is set (search `class(res)` / `class(.) <- ` containing `"tam"`):
```bash
grep -nE 'class\([A-Za-z_.]+\)[[:space:]]*<-' IRTC/R/irtc.mml.R
```
Edit so the returned object's class vector uses `"irtc"` in place of `"tam"` (keep any additional classes). Example transform: `class(res) <- "tam"` → `class(res) <- "irtc"`.

- [ ] **Step 3: Rename S3 methods from `.tam` to `.irtc`**

Run:
```bash
for f in $(grep -rl '\.tam\b' IRTC/R/); do
  base=$(basename "$f")
  # rewrite method definitions  foo.tam <- function  ->  foo.irtc <- function
  perl -pi -e 's/^(\s*[A-Za-z0-9_.]+)\.tam(\s*<-\s*function)/$1.irtc$2/mg' "$f"
done
grep -rnE '^[A-Za-z0-9_.]+\.tam\s*<-\s*function' IRTC/R/ || echo "no .tam method defs remain"
```
Expected: `no .tam method defs remain`.

- [ ] **Step 4: Update NAMESPACE registrations**

Edit `IRTC/NAMESPACE`: replace `export(tam.mml)` with `export(irtc.mml)`, and change every `S3method(<gen>, tam)` to `S3method(<gen>, irtc)`.

- [ ] **Step 5: Load + smoke test under new names**

Run:
```bash
Rscript -e '
devtools::load_all("IRTC")
load("IRTC/data/data.sim.rasch.rda")
m <- irtc.mml(resp=data.sim.rasch, verbose=FALSE)
cat("class:", paste(class(m),collapse=","), " dev:", round(m$deviance,3), "\n")
print(m)
summary(m)
cat("RENAME OK\n")' 2>&1 | tail -25
```
Expected: class contains `irtc`, `print`/`summary` dispatch correctly, `RENAME OK`.

- [ ] **Step 6: Commit**

```bash
git add -A IRTC
git commit -m "rename: public surface to irtc.mml + irtc class and S3 methods"
```

---

## Phase 9: Bundle example data

### Task 9: Stage example datasets used by the docs/tests

**Files:**
- Create (copy): `IRTC/data/*.rda`

- [ ] **Step 1: Copy the datasets that the kept examples/tests reference**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
for d in data.sim.rasch data.gpcm data.mc data.Students; do
  cp "TAM-master/data/$d.rda" IRTC/data/ 2>/dev/null && echo "copied $d" || echo "MISSING $d (skip)"
done
ls IRTC/data/
```
Expected: `data.sim.rasch`, `data.gpcm` copied (already staged), plus `data.mc`, `data.Students` if present.

- [ ] **Step 2: Verify data loads under the package**

Run: `Rscript -e 'devtools::load_all("IRTC"); data(data.sim.rasch); cat(dim(data.sim.rasch),"OK\n")' 2>&1 | tail -3`
Expected: dimensions + `OK`.

- [ ] **Step 3: Commit**

```bash
git add IRTC/data
git commit -m "data: bundle example datasets for irtc.mml"
```

---

## Phase 10: Documentation

### Task 10: Port and rewrite the man pages

**Files:**
- Create: `IRTC/man/irtc.mml.Rd`, `IRTC/man/IRTC-package.Rd`, plus `.Rd` for bundled datasets.

- [ ] **Step 1: Copy and rename the core man page**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
cp TAM-master/man/tam.mml.Rd IRTC/man/irtc.mml.Rd
```

- [ ] **Step 2: Rewrite `irtc.mml.Rd`**

Edit `IRTC/man/irtc.mml.Rd`:
- `\name{tam.mml}` → `\name{irtc.mml}`; ensure `\alias{irtc.mml}` (remove aliases for functions not in IRTC such as `tam.mml.2pl`, `tam.mml.3pl`, `tam.mml.mfr`).
- In `\usage{}` keep only the `irtc.mml(...)` signature (delete usage blocks for the excluded functions).
- In `\examples{}` rewrite `tam.mml(` → `irtc.mml(`, and delete any example referencing excluded functions or unbundled datasets. Wrap long-running examples in `\donttest{}`.
- Remove `\seealso{}` links to functions not present in IRTC.

- [ ] **Step 3: Create `IRTC/man/IRTC-package.Rd`**

```
\name{IRTC-package}
\alias{IRTC-package}
\alias{IRTC}
\docType{package}
\title{Marginal Maximum Likelihood Estimation for Item Response Models}
\description{
A streamlined, self-contained extraction of the marginal maximum
likelihood estimation core (\code{\link{irtc.mml}}) from the TAM package.
}
\author{Alexander Robitzsch, Thomas Kiefer, Margaret Wu (derived from TAM).}
\keyword{package}
```

- [ ] **Step 4: Create minimal dataset man pages**

For each bundled dataset create `IRTC/man/<dataset>.Rd` (copy from `TAM-master/man/` if present and trim cross-references, else write a stub):
```bash
for d in data.sim.rasch data.gpcm; do
  if [ -f "TAM-master/man/$d.Rd" ]; then cp "TAM-master/man/$d.Rd" "IRTC/man/$d.Rd"; fi
done
```
Edit each copied `.Rd` to remove `\examples{}` or `\seealso{}` lines referencing excluded functions.

- [ ] **Step 5: Verify docs parse (Rd → no errors)**

Run: `Rscript -e 'tools::checkRd("IRTC/man/irtc.mml.Rd"); cat("RD OK\n")' 2>&1 | tail -10`
Expected: no errors, `RD OK` (warnings about missing links to excluded functions are acceptable and fixed by removing those links).

- [ ] **Step 6: Commit**

```bash
git add IRTC/man
git commit -m "docs: port and rewrite man pages for irtc.mml and package"
```

---

## Phase 11: Numerical regression tests

The reference values come from running the **original** TAM source (`TAM-master`) once and snapshotting results to fixtures, so the tests are self-contained afterward.

### Task 11a: Generate reference fixtures from original TAM

**Files:**
- Create: `IRTC/tests/testthat/fixtures/ref_rasch.rds`, `.../ref_pcm.rds`
- Create (helper, not shipped): `tools/gen_reference.R`

- [ ] **Step 1: Install CDM (needed only to run original TAM for references)**

Run: `Rscript -e 'if(!requireNamespace("CDM",quietly=TRUE)) install.packages("CDM", repos="https://cloud.r-project.org"); cat(requireNamespace("CDM",quietly=TRUE))'`
Expected: `TRUE`. If offline: STOP and report — reference generation needs CDM to load original TAM.

- [ ] **Step 2: Write `tools/gen_reference.R`**

```r
# Generate reference estimates from the ORIGINAL TAM source.
devtools::load_all("TAM-master", quiet=TRUE)
dir.create("IRTC/tests/testthat/fixtures", recursive=TRUE, showWarnings=FALSE)

load("IRTC/data/data.sim.rasch.rda")
m1 <- tam.mml(resp=data.sim.rasch, verbose=FALSE)
saveRDS(list(xsi=m1$xsi$xsi, beta=as.numeric(m1$beta),
             variance=as.numeric(m1$variance), deviance=m1$deviance),
        "IRTC/tests/testthat/fixtures/ref_rasch.rds")

load("IRTC/data/data.gpcm.rda")
m2 <- tam.mml(resp=data.gpcm, irtmodel="PCM", verbose=FALSE)
saveRDS(list(xsi=m2$xsi$xsi, deviance=m2$deviance),
        "IRTC/tests/testthat/fixtures/ref_pcm.rds")
cat("REFERENCES WRITTEN\n")
```

- [ ] **Step 3: Run it**

Run: `Rscript tools/gen_reference.R 2>&1 | tail -8`
Expected: `REFERENCES WRITTEN` and two `.rds` files created.

- [ ] **Step 4: Commit**

```bash
git add tools/gen_reference.R IRTC/tests/testthat/fixtures
git commit -m "test: snapshot reference estimates from original TAM"
```

### Task 11b: Write the regression tests

**Files:**
- Create: `IRTC/tests/testthat.R`, `IRTC/tests/testthat/test-mml-regression.R`

- [ ] **Step 1: Write the testthat runner `IRTC/tests/testthat.R`**

```r
library(testthat)
library(IRTC)
test_check("IRTC")
```

- [ ] **Step 2: Write `IRTC/tests/testthat/test-mml-regression.R`**

```r
test_that("irtc.mml reproduces original TAM Rasch estimates", {
  data(data.sim.rasch)
  m <- irtc.mml(resp = data.sim.rasch, verbose = FALSE)
  ref <- readRDS(test_path("fixtures", "ref_rasch.rds"))
  expect_equal(as.numeric(m$xsi$xsi), as.numeric(ref$xsi), tolerance = 1e-4)
  expect_equal(as.numeric(m$beta),     as.numeric(ref$beta), tolerance = 1e-4)
  expect_equal(as.numeric(m$variance), as.numeric(ref$variance), tolerance = 1e-4)
  expect_equal(m$deviance, ref$deviance, tolerance = 1e-3)
})

test_that("irtc.mml reproduces original TAM PCM estimates", {
  data(data.gpcm)
  m <- irtc.mml(resp = data.gpcm, irtmodel = "PCM", verbose = FALSE)
  ref <- readRDS(test_path("fixtures", "ref_pcm.rds"))
  expect_equal(as.numeric(m$xsi$xsi), as.numeric(ref$xsi), tolerance = 1e-4)
  expect_equal(m$deviance, ref$deviance, tolerance = 1e-3)
})

test_that("irtc.mml produces an irtc-classed object with working methods", {
  data(data.sim.rasch)
  m <- irtc.mml(resp = data.sim.rasch, verbose = FALSE)
  expect_s3_class(m, "irtc")
  expect_true(is.finite(logLik(m)))
  expect_output(print(m))
})
```

- [ ] **Step 3: Run the tests**

Run: `Rscript -e 'devtools::test("IRTC")' 2>&1 | tail -20`
Expected: all tests PASS (0 failures).

- [ ] **Step 4: Commit**

```bash
git add IRTC/tests
git commit -m "test: numerical regression vs original TAM + method smoke tests"
```

---

## Phase 12: Reverse-trim out-of-scope code

Now remove files pulled in only by token-matching false positives (2PL/3PL/MFR subtrees and peripheral `.cpp`), re-running load+tests after each removal batch and reverting any removal that breaks green.

### Task 12: Trim to the minimal working set

**Files:** delete out-of-scope `IRTC/R/*.R` and `IRTC/src/*.cpp`.

- [ ] **Step 1: Snapshot current green state**

Run: `Rscript -e 'devtools::test("IRTC")' 2>&1 | tail -5`
Expected: all PASS. (Do not trim unless this is green.)

- [ ] **Step 2: Trim candidate R files in a reversible batch**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
mkdir -p /tmp/irtc_trash
for f in IRTC/R/tam.mml.2pl.R IRTC/R/tam.mml.3pl.R IRTC/R/tam.mml.mfr.R \
         IRTC/R/tam_mml_2pl_*.R IRTC/R/tam_mml_3pl_*.R IRTC/R/tam_mml_mfr_*.R \
         IRTC/R/designMatrices.mfr*.R; do
  [ -e "$f" ] && mv "$f" /tmp/irtc_trash/ && echo "moved $(basename $f)"
done
Rscript -e 'devtools::load_all("IRTC"); devtools::test("IRTC")' 2>&1 | tail -15
```
Expected: still loads and all tests PASS. If a removal causes `could not find function` or a test failure, restore just that file:
```bash
mv /tmp/irtc_trash/<needed-file>.R IRTC/R/ && echo "restored <needed-file>"
```
Re-run until green with the maximum set removed.

- [ ] **Step 3: Trim peripheral `.cpp` files, regenerate exports, rebuild**

Run (move peripheral cpp out, regenerate, test):
```bash
for f in IRTC/src/tam_rcpp_mml_2pl.cpp IRTC/src/tam_rcpp_mml_3pl.cpp IRTC/src/tam_rcpp_mml_mfr.cpp; do
  [ -e "$f" ] && mv "$f" /tmp/irtc_trash/ && echo "moved $(basename $f)"
done
Rscript -e 'Rcpp::compileAttributes("IRTC")'
Rscript -e 'devtools::load_all("IRTC"); devtools::test("IRTC")' 2>&1 | tail -15
```
Expected: still green. If a `tam_rcpp_*` symbol is now missing (link error / not found), restore the one `.cpp` that defines it, re-run `compileAttributes`, and re-test.

- [ ] **Step 4: Report final footprint**

Run: `echo "R files:"; ls IRTC/R/*.R | wc -l; echo "cpp files:"; ls IRTC/src/*.cpp | wc -l`
Expected: a noticeably smaller set than the seeded ~129 R / 10 cpp.

- [ ] **Step 5: Commit**

```bash
git add -A IRTC
git commit -m "trim: remove out-of-scope 2PL/3PL/MFR subtrees, keep tests green"
```

---

## Phase 13: Final R CMD check + finalize

### Task 13: Pass `R CMD check`

**Files:** fixes as `check` dictates.

- [ ] **Step 1: Build the tarball**

Run:
```bash
cd "/Users/makunxiang/Documents/AI编程/R Pack/IRT-C"
R CMD build IRTC 2>&1 | tail -15
```
Expected: `building 'IRTC_0.1.0.tar.gz'`.

- [ ] **Step 2: Check the tarball**

Run: `R CMD check IRTC_0.1.0.tar.gz --no-manual 2>&1 | tail -40`
Expected: `Status: OK` or only NOTEs (no ERROR/WARNING). Common fixable items:
- Undocumented exports → add/trim `\alias` in man pages or drop the export.
- "no visible global function definition" NOTEs → add the symbol to `importFrom(...)` in NAMESPACE.
- Non-standard files → add to `.Rbuildignore`.

Fix the reported items and re-run until `Status: OK` (NOTEs acceptable).

- [ ] **Step 3: Install and final end-to-end verification from the installed package**

Run:
```bash
R CMD INSTALL IRTC_0.1.0.tar.gz 2>&1 | tail -5
Rscript -e '
library(IRTC)
data(data.sim.rasch)
m <- irtc.mml(resp=data.sim.rasch, verbose=FALSE)
stopifnot(inherits(m,"irtc"), is.finite(m$deviance))
cat("INSTALLED PACKAGE WORKS\n")'
```
Expected: `INSTALLED PACKAGE WORKS`.

- [ ] **Step 4: Commit**

```bash
git add -A
git commit -m "finalize: R CMD check passes; IRTC installs and runs"
```

---

## Self-Review notes (coverage map)

- Spec §1 scope (1PL/PCM/PCM2/RSM, multidim, latent regression, groups, weights, EAP) → Phases 5–6 establish runtime; Phase 11 verifies numerics across 1PL + PCM.
- Spec §2 compile-driven method → Phases 5, 12 (seed → iterate → reverse-trim).
- Spec §3 structure → Phases 1–4, 9, 10.
- Spec §4 naming (`irtc.mml`, class `irtc`, `*.irtc`, internals unchanged) → Phase 8.
- Spec §5 S3 methods / data / docs / tests → Phases 4, 7b, 9, 10, 11.
- Spec §6 self-containment (drop CDM, inline helpers, define generics) → Phase 7; `DESCRIPTION` (Phase 1) carries no CDM.
- Spec §7 validation (R CMD check + 1e-4 numerical regression) → Phases 11, 13.
- Spec §8 risks: gfortran absence surfaces in Phase 13 link step (fix in Makevars or install gfortran); RcppArmadillo install is Phase 0; CDM-for-references is Phase 11a.
