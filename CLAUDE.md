# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## What this package does

`nlmixr2est` provides the core nonlinear mixed-effects (NLME) estimation
routines for the `nlmixr2` ecosystem. It implements multiple estimation
methods for PK/PD modeling: SAEM, FOCEI, FOCE, FO/FOI, Laplace, AGQ, and
NLM-family methods (nlminb, nlm, bobyqa, newuoa, n1qn1, lbfgsb3c, optim,
uobyqa, nls). It depends heavily on `rxode2` for ODE solving – models
are compiled to rxode2 C code at runtime.

## Common commands

``` r

# Set the number of threads for parallel processing (e.g., SAEM)
rxode2::setRxThreads(threads = 4)  # Use 4 threads
```

The standard `devtools` workflow applies (`load_all`, `test`,
`document`, `check`). After changing C++ files,
[`devtools::load_all()`](https://devtools.r-lib.org/reference/load_all.html)
recompiles.

## Architecture

### Estimation dispatch

Entry point is
[`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
in `R/nlmixr2.R`, which calls
[`nlmixr2Est()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)
– an S3 generic dispatching on the `est` argument string. Each
estimation method has its own R file (`R/saem.R`, `R/focei.R`, `R/fo.R`,
`R/foce.R`, `R/laplace.R`, `R/agq.R`, `R/nlm.R`, `R/nlminb.R`,
`R/bobyqa.R`, etc.) plus a corresponding control function (e.g.,
[`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md),
[`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)).

### UI -\> rxode2 pipeline

Before estimation, model UI objects are translated to rxode2-compatible
representations via `rxPipeline()` (`R/rxPipeline.R`) and
method-specific `*RxUiGet` handlers (`R/saemRxUiGet.R`,
`R/saemRxUiGetModel.R`, `R/splitModelRxUiGet.R`, `R/nlmeRxUiGet.R`). The
`ini` block sets initial estimates; mu-referencing (where population
parameters appear linearly in ETAs) is detected and handled specially
for SAEM efficiency.

### Pre-processing hooks

`R/hook.R` provides a hook system for pre-processing steps that run
before estimation: bounded parameter transforms
(`R/preProcessBoundedTransform.R`), covariate handling
(`R/preProcessCovariatesPresent.R`), data/UI validation
(`R/preProcessDataUi.R`), zero-omega fixing (`R/preProcessZeroOmega.R`),
and literal fix processing (`R/preProcessLiteralFix.R`).

### C++ layer (`src/`)

Core numerical work is in C++17 with RcppArmadillo/RcppEigen: -
`saem.cpp` – SAEM algorithm kernel - `nlm.cpp` / `innerPoint.cpp` –
NLM-family optimization - `cwres.cpp`, `npde.cpp`, `ires.cpp` – residual
calculations - `censResid.cpp`, `censEst.cpp` – M2/M3/M4 censoring
methods - `nearPD.cpp` – nearest positive-definite matrix -
`uninformativeEtas.cpp`, `shrink.cpp` – ETA diagnostics

### Registering C/C++ (`.Call`) routines – `src/init.c` is MANUAL

`src/init.c` hand-maintains the `R_registerRoutines` `callMethods[]`
table (Rcpp’s generated `R_init_nlmixr2est` in `RcppExports.cpp` is NOT
used – init.c owns `R_init_nlmixr2est`). Each `.Call` entry lists an
explicit prototype and a HARDCODED argument count,
e.g. `{"_nlmixr2est_foo", (DL_FUNC) &_nlmixr2est_foo, 5}`. So when you
add a `[[Rcpp::export]]` function OR change an existing one’s argument
count, you MUST do BOTH: 1. `Rcpp::compileAttributes(".")` – regenerates
`src/RcppExports.cpp` + `R/RcppExports.R`; and 2. hand-edit `src/init.c`
– add/update the forward `SEXP ...(SEXP, ...)` prototype AND the
`callMethods[]` entry’s arg count.

Skipping step 2 gives a runtime `.Call` error like
`Incorrect number of arguments (N), expecting M for '_nlmixr2est_foo'`
(the loaded registration table still has the old arity), NOT a compile
error – so it survives a clean rebuild. A header change still needs
`rm -f src/*.o src/*.so` before rebuilding.

### Shared ODE solve pool (`src/odeSwap.*`)

Several compiled rxode2 models coexist during one FOCEi fit – the inner
model, the 2nd-order `innerHess2`, the theta-sensitivity model, and the
augmented outer-gradient model plus its AGQ node sibling. They do NOT
each get their own solve. `odeSwap` registers them in SLOTS, sizes one
pool for the largest, and swaps per individual through
`ind->neqOverride`.

Three rules, each of which has caused a real bug:

- **`odeSwapDeclare` is metadata only; `odeSwapRegister` binds entry
  points.** Declaring before `rxSolve_` lets the pool be sized for a
  model; registering (which `rxDynLoad`s) before the pool exists rebinds
  rxode2’s event-sensitivity globals and corrupts the solve. So declare
  early, register after `foceiSetup_`.
- **The event-sensitivity (“jump”) SHAPE is a process global, and
  `OdeSwapEsBatch` keys on the SLOT, not the role.** Slots can share a
  role (`odeEsOuter` covers the gradient model, the AGQ node model, the
  theta-sens model) while being different compiles with different
  shapes. Solving one under another’s shape makes `handle_evid` free
  scratch sized for the wrong model – it presents as
  `free(): invalid next size` or “attempting free on address which was
  not malloc()-ed”, usually only after MANY fits. Every peer solve needs
  its own batch, constructed OUTSIDE any OpenMP region.
- **Check the lhs width before reading.** `rxUpdateFuns` resolves
  symbols by NAME, so the same model can re-resolve to a different dll’s
  `calc_lhs` later in a session. `odeSwapCheckLhsWidth()` probes it;
  skipping the check reads columns nobody wrote. The probe answers by
  CALLING `calc_lhs`, so it must first make that call safe – the pool
  has to hold the model’s states, the model’s parameter layout has to
  match the pool model’s (`calc_lhs` reads `par_ptr` BY INDEX, so equal
  widths in a different order mis-read), and subject 0’s per-thread
  pointers (`ind->on`, `ind->lhs`) have to be bound with `iniSubjectE`.
  Those pointers come from a SOLVE, not from building the pool, so a
  set-up-but-never-solved pool segfaulted inside the probe (#870). A
  gate that can crash is worse than no gate.
- **`OdeSwapScope` is NOT enough on its own – the pool also rebases
  COMPARTMENT NUMBERS.** `OdeSwapScope` fixes the neq stride;
  `OdeSwapCmtScope` puts the CMT basis back to the solved model’s. A
  solve that guards only the stride reads the right columns of the wrong
  compartment, so a SINGLE-endpoint model looks fine and a
  MULTI-endpoint one is silently corrupted. Both guards must span the
  reads, not just the solve. `KNOWN GAP`: `nlmSolveFid`
  (`src/nlm.cpp:396`) takes `OdeSwapScope` with no `OdeSwapCmtScope`.
  `likInner0`’s pred fallback is covered (`src/inner.cpp:2004` rebases
  inside the `calc_lhs` loop).

**Do NOT convert these to the batched/deferred form** – they are correct
as inline per-individual scopes and were deliberately left that way:

- the pred fallback in `likInner0` (`fInd->doFD` -\>
  `OdeSwapScope(odeSlotPred, ind, op)` -\> solve) and the nlm pred solve
  in `nlmSolveFid`. `rxPred` implements no sensitivities, so no
  event-sensitivity shape applies to it and batching buys nothing. In
  BOTH cases the scope must span the later reads, not just the solve:
  `getOpIndSolve()` strides `ind->solve` by the effective neq, so
  releasing the guard early fixes the integration and then misreads the
  result.
- only a failed OUTER (augmented) solve has to be flagged and deferred,
  because only that fallback re-enters the inner problem.

Diagnostics live in `.odeSwapInfo()`. `pooledSolveN` counts COMPLETED
pooled augmented solves and is incremented in `outerSolveFill` – the
solve itself, deliberately not at any R-facing wrapper, because counting
the wrapper meant the counter tracked the R fallback rather than the
pooled route.

### Random draws – threefry only, never R’s own RNG

Every C++-level random draw goes through rxode2’s per-thread, seeded
threefry engine (`rxNormEng(mean, sd)` / `rxUnifEng(low, hi)`, from
`rxode2ptr.h`), NEVER through R’s own RNG (`R::rnorm`, `R::runif`,
`R::rbeta`, `R::rgamma`, `unif_rand()`, `norm_rand()`,
`GetRNGstate()`/`PutRNGstate()`, or an R-level
[`set.seed()`](https://rdrr.io/r/base/Random.html) call to seed a
subsequent `R::r*` draw). This is what makes a fit reproducible given a
control `seed=`, independent of OpenMP thread scheduling and of R’s own
ambient/global RNG state, and safe to draw from inside an
OpenMP-parallel region – R’s RNG API is not safe to call from a non-main
thread.

- Only `rxNormEng`/`rxUnifEng` exist as per-thread draws; a distribution
  the engine does not cover directly (Beta, Gamma, chi-square, a
  truncated normal, …) is built by inverse-CDF – feed one
  `rxUnifEng(0.0, 1.0)` draw into the matching DETERMINISTIC `R::q*`
  quantile function (`R::qbeta`, `R::qgamma`, `R::qnorm`, …).
  `R::p*`/`R::q*` (CDF/quantile, no RNG state touched) are fine
  everywhere, including inside OpenMP regions – only `R::r*` (draws) and
  `GetRNGstate()`/`PutRNGstate()` are banned. See `imp.cpp`’s
  `impChisqQuantile()` and `npb.cpp`’s `npbRbeta()` for the pattern.
- Seed SEQUENTIALLY with a closed form (`src/nmSeqSeed.h`), the way
  `par_solve` seeds its subjects (`seed0 + id`): lay a sampler’s draws
  out as a fixed number of seeds per iteration and seed item `i` of a
  step (a subject, chain row, observation or support point) with
  `nmSeqSeedSet(seed, offset, i)` immediately before that item’s draws,
  where `offset` is computed from the iteration and step alone
  (`saem.cpp`’s `saemSeedLayout`, `npb.cpp`’s `seedBase`). Any draw’s
  seed then follows from its position, so a fit stopped and resumed at
  an iteration draws exactly what it would have. Never take seeds from a
  running counter (`getRxSeed1()`), and never hash or fold indices into
  a seed: distinct threefry keys are already independent streams, and a
  hash only adds birthday collisions (the old folded SAEM seeds gave the
  phi1 and phi0 MCMC blocks the same stream). After setup, a sampler
  that owns the seeds `[seed, seed + reserved)` (`reserved` computed
  exactly from its layout, never guessed) calls
  `nmSeqSeedStart(seed, reserved)` so rxode2’s own solve seeds continue
  from `seed + reserved`: a solve never shares a sampler’s seed and a
  seeded fit does not depend on the thread count. Seeding each item
  right before its draws also means no draw depends on what a solve did
  to the shared engine in between.

**Truncated-normal draws – `src/truncNorm.h`.** A truncated-normal draw
(SAEM’s censored-DV data augmentation, `saem.cpp`‘s `simCensDv()`; the
residual tables’ censored-observation simulation, `censResid.cpp`’s
`censResidDraw()`) should use `rxTruncNorm(l, u)` (`src/truncNorm.h`),
NOT a plain inverse-CDF draw (`qnorm(pnorm(l) + u*(pnorm(u)-pnorm(l)))`)
– the inverse-CDF form loses precision catastrophically once `l`/`u` are
more than a few SDs from 0, which is exactly the regime a censored (BQL)
observation’s bound often sits in. `rxTruncNorm()` ports rxode2’s
`rxRmvn` machinery (`rxthreefry.cpp`’s `ntail`/`tn`/`trandn`, Botev
(2015) minimax tilting – the same algorithm behind
[`rxode2::rxRmvn()`](https://nlmixr2.github.io/rxode2/reference/rxRmvn.html))
onto this package’s own `rxNormEng`/`rxUnifEng` engine instead of a raw
`sitmo::threefry&` reference this package has no access to, so it stays
thread-safe and reproducible under a fit’s seed without a round-trip
through R’s SEXP/PROTECT machinery (unsafe to call from a non-main
thread) that `rxRmvn`’s R-facing entry point requires.

### No R API on a worker thread – set a flag, report after the join

Code that a worker thread (OpenMP region, `nmParallel*`, rxode2’s
parallel solve) can reach must not call R: no
`Rcpp::stop`/`Rcpp::warning`/`Rf_error`, no `Rprintf`/`RSprintf`, no
`R_CheckUserInterrupt`, no R RNG, no Rcpp object creation, and no
`throw` escaping the region. Any of these can bring R down, often only
once the kernel is moved into a parallel loop. Follow rxode2’s
`ind->err` convention: the worker ORs bits into an `int` error flag (or
bumps an atomic `op_focei.n*` counter), and the message is raised from
those bits on the main thread after the region joins. Split such a
kernel into an R-free core plus a main-thread report (`npCommon.cpp`’s
`npBurkeCore()` / `npBurkeReport()`). Armadillo’s warnings print through
`Rcpp::Rcerr`, so a file whose code runs on workers keeps
`#define ARMA_WARN_LEVEL 1`.

### Newton steps – `src/newtonStep.h`

A ridge-damped Newton solve (`newtonRidgeSolve`), a ridged Cholesky
(`newtonRidgeChol`), a backtracking step search (`newtonBacktrack`) and
the inner eta-mode polish loop (`etaNewtonPolishLoop`) live in
`src/newtonStep.h`; saem, imp, npag, npBurke, the omega penalty M-step
and the inner polishes use them. A new Newton step uses these with its
own `NewtonRidge` schedule instead of writing its own loop.

### Analytic outer gradient (`foceiControl(fast=TRUE)`)

Computed entirely in C++: `analyticOuterGrad` -\>
`analyticOuterGradDirect` -\> `gradPooledCore` (FOCEI/FOCE/AGQ) or
`gradPooledCoreLL` (general likelihood). There is no R implementation
and no second attempt – a decline goes straight to the finite-difference
gradient. The per-fit SHAPE (lhs column maps, direction indices, which
kernel) is read out of R exactly once by `loadGradPooledSetup`; every
evaluation after that touches no R.

- `.foceiGradDirect(fit)` is the post-fit entry (tests use it): it
  re-enters estimation at the fit’s converged thetas/etas under the
  fit’s OWN `est` and reads back the gradient the shipping path
  produced. Re-running under `est="none"` would silently evaluate
  everything as plain FOCEI, because the gradient shape IS the
  estimation method.
- Tests must assert `nAnalyticGradDirect > 0` AND compare against
  central differences. The counter proves the code ran, never that it
  was right – a multi-endpoint `ll()` experiment produced
  `grad: analytic` with every component wrong (issue \#838).

### Post-fit objects

Fit results are `nlmixr2FitData` objects (a data frame subclass).
Post-fit accessors use `nmObjGet` S3 dispatch (`R/nmObjGet.R`,
`R/nmObjHandle.R`). Residuals are added lazily via
[`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
and
[`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md).

### Test fixtures

`tests/testthat/helper-zzz-fits.R` pre-fits models and caches them so
individual test files can reference fitted objects without re-running
estimation. Fixture `.rds` files live in `tests/testthat/fixtures/`.

The cache key hashes all of `R/` + `src/`, so ANY source edit
invalidates every fixture. There is no locking around it –
[`file.exists()`](https://rdrr.io/r/base/files.html) -\> load, else
compute and write – so running the suite with parallel workers against a
COLD cache makes every worker compute the same fits and race on the same
`.rds` writes. Warm the cache with one serial run first, then go
parallel.

### Test thread policy

`tests/testthat.R` keeps CI and CRAN from oversubscribing core-limited
runners (which historically caused 6h timeouts / exit-143 “the runner
has received a shutdown signal”):

- **testthat workers**: SERIAL (`TESTTHAT_PARALLEL=FALSE`) on CI
  (`CI=true`) or CRAN; everywhere else testthat decides. NOTE:
  `DESCRIPTION` carries only `Config/testthat/edition: 3` – there is NO
  `Config/testthat/parallel` field, so the default everywhere is SERIAL.
  To run the suite in parallel locally, set `TESTTHAT_PARALLEL=TRUE` for
  the run rather than adding the field (CI forces it off anyway, and see
  the fixture caveat below). Serial is deliberate, not just “one
  worker”: parallel mode’s worker-\>orchestrator message pipe
  base64-serializes every non-success test event, so an ERRORING test
  whose backtrace inlines a fit/data object (any
  `do.call(f, list(<big>))` frame) ships that object at ~18x its size
  into the orchestrator and can kill the whole run at R’s 2GB string cap
  (“result string is too long”) – this is what the windows/devel
  runner-OOM failures were. Do not re-enable parallel on CI without
  solving that.
- **rxode2 / data.table within-solve threads**: capped to 2 on CRAN
  only; on CI and locally rxode2 manages its own threads.

### CI tiers (`.github/workflows/ci.yaml`)

Modelled on rxode2’s CI. Two tiers, chosen by the `gate` job:

- **fast** (~15 min; every non-draft PR push to main, every push to
  main, a `/ci` comment): air format + lint (changed files) +
  CRAN-mirror `R CMD check --as-cran` on ubuntu release
  (`NOT_CRAN=false`, so `tests/testthat.R`’s CRAN subset) + the core
  NOT_CRAN tests listed in `tests/ci-core.txt`, sharded. A PR also runs
  the “related” tests: the non-core files its changes can affect, picked
  by `.github/scripts/ci-related.R` (changed test files, test names
  matching a changed `R/`/`src/` file’s stem, and the path rules in
  `tests/ci-related.txt`).
- **full** (nightly when main moved, a `/cifull` comment, or a manual
  dispatch): fast plus the CRAN-mirror check on
  macOS/Windows/devel/oldrel, EVERY test file sharded over ubuntu,
  coverage and pkgdown. A failure on main opens a
  `ci-main-failure-<tier>` issue listing the PRs merged since the last
  green run of that tier (the integration window) and the failing tests;
  the next green run closes it.

Test shards run
[`testthat::test_dir()`](https://testthat.r-lib.org/reference/test_dir.html)
directly (not `R CMD check`), assigned by `.github/scripts/ci-shards.R`
from recorded per-file times in `tests/ci-timings.csv`. Refresh that
file from a full run’s `junit-*` artifacts with
`.github/scripts/ci-test-timings.R` when the shards drift out of
balance.

When adding tests, split them by cost:

- **Core** (`tests/ci-core.txt`): only fast, high-signal files – unit
  tests plus one basic end-to-end fit per major feature. The core list
  must stay within the fast tier’s ~15 min budget; check its total in
  `tests/ci-timings.csv` before adding.
- **Everything else** needs no registration: the nightly full tier runs
  every file. When its tests pin numerics of a source file whose name
  they do not share, add a rule to `tests/ci-related.txt` so a PR
  changing that file runs them too.
- **Do NOT use `skip_on_ci()`** for a slow file: every CI shard sets
  `CI=true`, so the file would never run anywhere. Keep `skip_on_cran()`
  where CRAN must not run it.

## Key conventions

- **Never use `:::` in a test file.** testthat sources test files inside
  the package’s own namespace, so both exported and non-exported
  (`.foo`) internal functions are directly callable by name –
  `nlmixr2est:::rxUiGet.foceiEnv(...)` should just be
  `rxUiGet.foceiEnv(...)`, and `nlmixr2est:::.someInternalFn(...)`
  should just be `.someInternalFn(...)`. `:::` is unnecessary and
  CodeFactor’s `lintr-undesirable_operator_linter` flags it on every PR
  that introduces one. See `b04d89c78` and PR \#998 for prior fixes of
  this exact pattern.
- `mu2` referencing (`R/mu2.R`) detects and validates mu-referenced
  parameters; violations produce warnings, not errors, for SAEM
- IOV (inter-occasion variability) support is in `R/iov.R` with special
  handling in the mu-referencing hooks
- The `sharedControl()` function (`R/sharedControl.R`) defines options
  common across all estimation methods
- `R/nlmixr2Est.R` contains the central S3 dispatch table – look here to
  understand what methods exist
- **Estimation switches are control options, never environment
  variables.** A toggle that changes how a fit is computed
  (e.g. `foceiControl(sigmaSkip=, muRefExt=)`, which replaced
  `FOCEI_NO_SIGMA_SKIP`/`FOCEI_NO_MUREF_EXT`) belongs in the method’s
  `*Control()` function: read it with
  `rxode2::rxGetControl(ui, "<name>", <default>)`, and key any model
  cache on that value. An env var is invisible in the fit’s `$control`,
  so the fit cannot be reproduced from its own object.
- Any [`warning()`](https://rdrr.io/r/base/warning.html) raised during
  an estimation run is collected into the fit’s `$runInfo` (that is how
  run-time notes reach the user). Warnings emitted by the estimation
  routines must therefore be concise – keep each under 75 characters so
  it renders on one line (the `$runInfo` display adds a bullet prefix).
  Do NOT prefix them with the method name (e.g. `est="vae":`) – the fit
  already reports which method was run.

## Comment and documentation style

- Avoid AI-typical verbosity: no multi-paragraph explanations in code
  comments, no worked examples or numeric anecdotes embedded in
  comments, no restating what the code obviously does. One line is
  usually enough; only explain non-obvious *why*.
- Roxygen descriptions should be short (a sentence or two) – keep every
  `@param`/`@return` tag, but don’t pad `@details` with tutorial-style
  prose.
- `NEWS.md` is organized per version (`# nlmixr2est X.Y.Z`) the same way
  the current rxode2 NEWS is: user-facing changes first under a
  `## New features` heading, then a `## Bug fixes` heading. When
  `## Bug fixes` has several entries, group them by subsystem/type in
  `### <category>` subsections (e.g. `### Estimation`, `### Solving`,
  `### Output / tables`); a single fix can just be a bullet directly
  under `## Bug fixes`. Add each entry to the existing subsection when
  one fits rather than creating a near-duplicate. Entries are past-tense
  bullets and may briefly state the fix/feature and its user-visible
  effect, but not a multi-paragraph root-cause narration.
- No Unicode in source, comments, or docs (em dashes, smart quotes,
  arrows, etc.) – CRAN policy expects plain ASCII. Use `--`, `'`/`"`, or
  `->` instead.

## Coding Conventions

- **R Style**: All variable and function names in R must be in
  `camelCase` (e.g., `simData`, `fitSaem`, `oneCompartmentMix`). Do not
  use `snake_case` or `dot.case` for R objects.
- **C++ Style**: Follow Rcpp/Armadillo conventions. Use `snake_case` or
  `camelCase` as appropriate.

## Generating rxode2 model text (augmented/inner/outer models)

When emitting rxode2 model text programmatically (e.g. the augmented
sensitivity models in `R/foceiCovAnalytic.R` / `R/foceiGradAnalytic.R`,
or the inner/pred models in `R/focei.R`):

- **Name every generated output variable `rx_<name>_`** (leading `rx_`,
  trailing `_`), matching the inner model’s `rx_pred_` / `rx__sens_..._`
  convention. Two reasons: (1) the user can define a model variable with
  any plain name (e.g. `rvar`, `predf`, `f1`), so an un-prefixed
  generated name can collide and silently corrupt the model; (2)
  **rxode2 parses a top-level `x = <constant>` as an initial value** (x
  becomes a parameter, dropping out of the solve columns) UNLESS the
  name is of the `rx_<name>_` form – those keep a constant assignment as
  a real lhs output column. So a constant sensitivity
  (e.g. `d(R)/d(eta)=0` for additive error) comes back as a column of
  that constant, no special-casing needed. Use `rx_predf_`,
  `rx_f1_<dir>`, `rx_rvarf_`, etc. – never `predf`, `f1_...`, `rvar`,
  `rxPredF` (a plain `rxFoo` without the trailing `_` is still parsed as
  an init).
- **Use `=` only for a variable you will read back** (an output column
  of the solve). Use `~` (suppressed assignment) for any intermediate
  you compute but do NOT output – extra `=` output columns shift the
  positional column layout and add solve overhead.
- **Declare the theta/eta inputs AND the model covariates (`ui$allCovs`)
  with `param(...)`** so the solve parameter order is fixed and
  positional (values are keyed by name, but pinning order keeps the
  input layout stable across builds). Covariates are supplied from the
  event data at solve time but must still be declared in `param(...)`. A
  general-likelihood formula referencing `DV` (dnorm()/t()/cauchy()
  sugar, or a literal `ll()` expression) needs `DV` itself declared here
  too – and needs the model-BUILDING side (not the solve-consuming side)
  to actually supply it: `DV` must be listed in `.configsaem`’s `inPars`
  (see `rxUiGet.saemInParsAndMuRefCovariates`, `R/saemRxUiGet.R`) so its
  DV-append step fires, and must land in the model’s first (and only
  effective) `param()` statement, not a second one appended later
  (rxode2 silently ignores a second `param()` statement in one model –
  nlmixr2/rxode2#1279).
- **Every generated model fixes its WHOLE parameter order up front, `DV`
  included.** Pool peers read `par_ptr` BY INDEX, so a parameter left
  undeclared takes its position from the line order – which
  `rxOptExpr()` changes. With `expensive = TRUE` (rxode2 \#1923) the
  outer-gradient model’s `pi` moved ahead of `DV`, the inner llik model
  then read `pi` as `DV`, and the `fast = TRUE` dt() objective was
  silently wrong. `.nlmixr2estRxode2()` adds `DV` to the first `param()`
  statement of any model text that reads it (`.nlmixr2estParamDv()`), so
  build every generated model through it and open the text with a
  `param()` statement. `tests/testthat/test-generated-model-params.R`
  (fast CI tier) captures every model a FOCEi (`fast = TRUE`/`FALSE`),
  SAEM and nlm fit compiles, under `rxode2.optExprExpensive = TRUE`, and
  asserts the declared parameters lead in order and that `DV` is
  declared whenever read. A new generator or estimation method must be
  added there.

## CRAN tests: never assert on timing

- Never put a wall-clock timing expectation in a test that can run on
  CRAN: no `expect_lt()`/`expect_true()` on
  [`Sys.time()`](https://rdrr.io/r/base/Sys.time.html) differences,
  [`system.time()`](https://rdrr.io/r/base/system.time.html),
  [`proc.time()`](https://rdrr.io/r/base/proc.time.html),
  `bench`/`microbenchmark` results, or any other elapsed-time threshold.
  CRAN check machines are shared and heavily loaded, so elapsed time
  there is random and a timing assertion fails at random. Example:
  nlmixr2plot `test-model-diagram.R` asserted a `modelGraph()` call took
  \< 30 s; on CRAN it took 48.4 s and failed.
- Test the result, not the speed. If a speed regression guard is really
  needed, put it only in a test that starts with `skip_on_cran()` (or
  the package’s own CRAN skip helper), and never in examples or
  vignettes.
- Tests that take more than a few seconds should also skip on CRAN.
