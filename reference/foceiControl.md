# Control Options for FOCEi

Control Options for FOCEi

## Usage

``` r
foceiControl(
  sigdig = 3,
  ...,
  epsilon = NULL,
  maxInnerIterations = 1000,
  maxOuterIterations = 5000,
  n1qn1nsim = NULL,
  print = 1L,
  printNcol = NULL,
  scaleTo = 1,
  scaleObjective = 0,
  normType = c("rescale2", "mean", "rescale", "std", "len", "constant"),
  scaleType = c("nlmixr2", "norm", "mult", "multAdd"),
  scaleCmax = 1e+05,
  scaleCmin = 1e-05,
  scaleCband = c(0.1, 10),
  scaleLinear = c("abs", "inverse"),
  scaleC = NULL,
  scaleC0 = 1e+05,
  derivEps = rep(20 * sqrt(.Machine$double.eps), 2),
  derivMethod = c("switch", "forward", "central"),
  derivSwitchTol = NULL,
  covDerivMethod = c("central", "forward"),
  covMethod = c("r,s", "analytic", "r", "s", "sa", "imp", ""),
  covSolveTol = NULL,
  covFallback = list(`r,s` = c("r", "s"), r = "s", s = character(0), analytic = c("r,s",
    "r", "s")),
  covSaNBurn = 100L,
  covSaNEm = 100L,
  covSaNCov = 500L,
  covSaSeed = 99L,
  covSaWarmStart = TRUE,
  covSaAutoStop = TRUE,
  covImpNIter = 1L,
  covImpIsample = 300L,
  covImpSeed = 42L,
  covImpCrossLegs = 2L,
  covPrecursor = c("fd", "analytic"),
  covShortcut = FALSE,
  covGrad = fast,
  corWarn = 0.95,
  covFull = TRUE,
  fast = FALSE,
  dropZeroSens = .foceiDropZeroSensOption(),
  sensPrune = NULL,
  outerShare = TRUE,
  priorMethod = c("auto", "general", "nwpri", "tnpri", "none"),
  fdOutlierZ = 3.5,
  fdOutlierScale = TRUE,
  fdRefine = c("chartrand", "lanczos", "richardson"),
  fdLanczosM = 2L,
  fdRichardsonR = 2L,
  fdRichardsonV = 2,
  fdChartrandAll = FALSE,
  fdOutlierAny = FALSE,
  fdIndividualStep = TRUE,
  fdChartrand = TRUE,
  foceEbeTol = NULL,
  etaPolish = getOption("nlmixr2est.etaPolish", "newton"),
  hessEps = (.Machine$double.eps)^(1/3),
  hessEpsLlik = (.Machine$double.eps)^(1/3),
  optimHessType = c("central", "forward"),
  optimHessCovType = c("central", "forward"),
  hessEtaStepMin = 0.05,
  censOption = c("gauss", "laplace"),
  eventType = c("central", "forward"),
  eventSens = c("jump", "fd"),
  centralDerivEps = rep(20 * sqrt(.Machine$double.eps), 2),
  lbfgsLmm = 7L,
  lbfgsPgtol = 0,
  lbfgsFactr = NULL,
  eigen = TRUE,
  condWarn = 1000,
  diagXform = c("sqrt", "log", "identity"),
  iovXform = c("sd", "var", "logsd", "logvar"),
  iovMethod = c("auto", "theta", "omega"),
  sumProd = FALSE,
  optExpression = TRUE,
  literalFix = TRUE,
  literalFixRes = TRUE,
  ci = 0.95,
  useColor = NULL,
  boundTol = NULL,
  calcTables = TRUE,
  noAbort = TRUE,
  interaction = TRUE,
  foce = c("nonmem", "foce+"),
  cholSEtol = (.Machine$double.eps)^(1/3),
  cholAccept = 0.001,
  resetEtaP = 0.15,
  resetThetaP = 0,
  resetThetaFinalP = 0,
  diagOmegaBoundUpper = 5,
  diagOmegaBoundLower = 100,
  cholSEOpt = FALSE,
  cholSECov = FALSE,
  fo = FALSE,
  covTryHarder = FALSE,
  outerOpt = c("bobyqa", "nlminb", "lbfgsb3c", "L-BFGS-B", "mma", "lbfgsbLG", "slsqp",
    "uobyqa", "newuoa", "trust"),
  outerOptFallback = "bobyqa",
  innerOpt = c("auto", "trust", "n1qn1", "lbfgsb3c", "steihaug", "newuoa"),
  innerHessian = c("focei", "conditional"),
  detHessian = c("focei", "conditional"),
  hessianMethod = c("fd", "bfgs", "sr1", "bofill"),
  trustConf = 0.975,
  trustRinit = NULL,
  trustRmax = NULL,
  trustFterm = NULL,
  trustMterm = NULL,
  trustPolish = FALSE,
  steihaugPolish = FALSE,
  newuoaPolish = FALSE,
  newuoaRhoend = NULL,
  bobyqaStationary = TRUE,
  scaleAdapt = NULL,
  innerLbfgsLmm = 5L,
  innerLbfgsFactr = NULL,
  innerLbfgsPgtol = NULL,
  innerLbfgsAbstol = NULL,
  innerLbfgsReltol = NULL,
  outerTrustHessian = c("auto", "analytic", "hybrid", "bfgs", "fd"),
  outerTrustRinit = NULL,
  outerTrustRmax = NULL,
  outerTrustFterm = NULL,
  outerTrustMterm = NULL,
  outerTrustRelStep = 0.001,
  outerTrustRestarts = 3L,
  outerTrustHybridEvery = 5L,
  rhobeg = 0.2,
  rhoend = NULL,
  npt = NULL,
  rel.tol = NULL,
  x.tol = NULL,
  eval.max = 4000,
  iter.max = 2000,
  abstol = NULL,
  reltol = NULL,
  resetHessianAndEta = FALSE,
  muModel = c("none", "irls", "lin"),
  muRefCovAlg = TRUE,
  muModelTol = 1e-05,
  muModelMaxCycles = 20L,
  muModelClampRetries = 10L,
  stateTrim = Inf,
  shi21maxOuter = 0L,
  shi21maxInner = 20L,
  shi21maxInnerCov = 20L,
  shi21maxFD = 20L,
  shi21hMax = 2,
  shi21hMin = 1e-04,
  gillK = 10L,
  gillStep = 4,
  gillFtol = 0,
  gillRtol = sqrt(.Machine$double.eps),
  gillKcov = 10L,
  gillKcovLlik = 10L,
  gillStepCovLlik = 4.5,
  gillStepCov = 2,
  gillFtolCov = 0,
  gillFtolCovLlik = 0,
  rmatNorm = TRUE,
  rmatNormLlik = TRUE,
  smatNorm = TRUE,
  smatNormLlik = TRUE,
  covGillF = TRUE,
  optGillF = TRUE,
  covSmall = 1e-05,
  adjLik = TRUE,
  gradTrim = Inf,
  maxOdeRecalc = 5,
  odeRecalcFactor = 10^(0.5),
  gradCalcCentralSmall = 1e-04,
  gradCalcCentralLarge = 10000,
  etaNudge = qnorm(1 - 0.05/2)/sqrt(3),
  etaNudge2 = qnorm(1 - 0.05/2) * sqrt(3/5),
  etaRestart = 4L,
  finalEtaTol = 1,
  aboveStartTol = 0.01,
  etaPriorWeight = 1,
  stopFile = NULL,
  maxTime = NULL,
  shrinkEtaWarn = 30,
  odeSettleCheck = FALSE,
  odeSettleTol = 0.1,
  collapseProbe = FALSE,
  ebeCheck = FALSE,
  ebeCheckStep = 0.1,
  ebeCheckTol = 0.01,
  ebeRestart = FALSE,
  nRetries = 3,
  seed = 42,
  resetThetaCheckPer = 0.1,
  etaMat = NULL,
  repeatGillMax = 1,
  stickyRecalcN = 4,
  outerMaxOdeRecalc = 5,
  outerOdeRecalcFactor = 10^(0.5),
  outerStickyRecalcN = 4,
  indTolRelax = TRUE,
  gradProgressOfvTime = 10,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  badSolveObjfAdj = 100,
  compress = FALSE,
  rxControl = NULL,
  sigdigTable = NULL,
  fallbackFD = FALSE,
  smatPer = 0.6,
  sdLowerFact = 0.001,
  zeroGradFirstReset = TRUE,
  zeroGradRunReset = TRUE,
  zeroGradBobyqa = TRUE,
  freezeFlatTheta = FALSE,
  mceta = -2L,
  mcetaOpt = FALSE,
  mcetaTrace = FALSE,
  warm = c("calc", "save", "none"),
  nAGQ = 0,
  agqLow = -Inf,
  agqHi = Inf,
  agqRule = c("hermite", "legendre", "stieltjes"),
  agqNsd = 3,
  agqGrid = c(nr = 3, ns = 2, r0 = 0.6, r1 = 0.9),
  agqCenter = c("mode", "start", "prior"),
  agqCheck = FALSE,
  agqCheckTol = 0.1,
  agqRefine = FALSE,
  agqRefineMax = 9L,
  sensMethod = c("default", "forward"),
  linCmtSensCarry = c("auto", "none"),
  zeroTheta = 0.001,
  zeroThetaStep = 100,
  boundedTransform = TRUE,
  omegaCollapseWarn = 0.001,
  thetaBoundWarn = 1e-04,
  zeroGradWarn = TRUE,
  sigmaSkip = TRUE,
  muRefExt = TRUE,
  atolCheck = TRUE,
  adjointGrad = FALSE
)
```

## Arguments

- sigdig:

  Optimization significant digits. One value drives, with a single
  consistent formula, the inner/outer optimizer convergence tolerance
  (`10^-sigdig`), the boundary check tolerance (`5*10^(-sigdig+1)`), and
  the ODE solver tolerances `rtol = max(10^(-2*sigdig), 1e-12)`,
  `atol = rtol/100` for every solver. An objective solved to relative
  error `rtol` locates its minimum only to about `sqrt(rtol)`, so this
  is the solve a `10^-sigdig` optimizer needs. The sensitivity
  (`atolSens`/`rtolSens`) tolerances match the main solve; the
  steady-state (`ssAtol`/`ssRtol`) tolerances run one order looser. At
  the default `sigdig = 3` this is `atol = 1e-8`, `rtol = 1e-6`. Every
  derived tolerance floors `sigdig` at 2, so a smaller value is solved
  and optimized as `sigdig = 2`.

- ...:

  Ignored parameters

- epsilon:

  Precision of estimate for n1qn1 optimization.

- maxInnerIterations:

  Number of iterations for n1qn1 optimization.

- maxOuterIterations:

  Maximum number of L-BFGS-B optimization for outer problem.

- n1qn1nsim:

  Number of function evaluations for n1qn1 optimization.

- print:

  Either a scalar print-frequency (\`0\` = suppress, \`1\` (default) =
  every evaluation, \`N\` = every Nth), OR a pre-built
  \[iterPrintControl()\] object. Equivalent to \`iterPrintControl(every
  = print, ncol = printNcol, useColor = useColor)\`.

- printNcol:

  Integer (or \`NULL\`) parameter columns per row before wrapping.
  \`NULL\` (default) uses \`floor((getOption("width") - 23) / 12)\`.

- scaleTo:

  Scale the initial parameter estimate to this value. By default this
  is 1. When zero or below, no scaling is performed.

- scaleObjective:

  Scale the initial objective function to this value. By default this is
  0 (meaning do not scale)

- normType:

  Parameter normalization/scaling used to get scaled initial values for
  `scaleType`, of the form `Vscaled = (Vunscaled-C1)/C2` (see [Feature
  Scaling](https://en.wikipedia.org/wiki/Feature_scaling); `rescale2`
  follows the
  [OptdesX](http://apmonitor.com/me575/uploads/Main/optimization_book.pdf)
  manual): `"rescale2"` scales all parameters to (-1, 1); `"rescale"`
  (min-max) scales to (0, 1); `"mean"` centers on the mean with range
  (0, 1); `"std"` standardizes by mean/sd; `"len"` scales to unit
  (Euclidean) length; `"constant"` performs no normalization (`C1=0`,
  `C2=1`).

- scaleType:

  The scaling scheme for nlmixr2: `"nlmixr2"` (default) scales as
  `(current-init)*scaleC[i] + scaleTo`, with `scaleTo` from `normType`
  and scales from `scaleC`; `"norm"` uses the simple scaling from
  `normType`; `"mult"` scales multiplicatively as
  `current/init*scaleTo`; `"multAdd"` scales linearly
  (`(current-init)+scaleTo`) for parameters in an exponential block
  (e.g. `exp(theta)`) and multiplicatively otherwise.

- scaleCmax:

  Maximum value of the scaleC to prevent overflow.

- scaleCmin:

  Minimum value of the scaleC to prevent underflow.

- scaleCband:

  Length-2 increasing pair \`c(low, high)\` (default \`c(0.1, 10)\`).
  The derivative-based scaling constant of a linear \`theta\`
  (\`1/\|init\|\`), or of a transformed one whose transform has no band
  of its own, is kept when it lands inside this band, and otherwise
  replaced by the parameter's native magnitude \`\|init\|\`, so a small
  initial estimate (a covariate coefficient, say) does not get a huge
  constant. Transformed thetas are guarded to bands of their own
  transform, which catch \`log()\` at init \`1\`, \`logit\` at the
  interval midpoint and \`factorial\`/\`gamma\` at a digamma zero. The
  constants of residual-error parameters and those given in \`scaleC\`
  are used as they are.

- scaleLinear:

  How a linear (untransformed) \`theta\` is scaled under \`scaleType =
  "nlmixr2"\`. \`"abs"\` (default) uses \`\|init\|\`, as NONMEM does;
  \`"inverse"\` uses \`1/\|init\|\` when it lands inside \`scaleCband\`
  and \`\|init\|\` otherwise. A \`theta\` starting at 0 keeps its
  zero-theta scale either way; under \`"abs"\` a mixture proportion (a
  log-odds) uses 1.

- scaleC:

  Scaling constant used with `scaleType="nlmixr2"`; when not specified,
  chosen by parameter type to keep gradient sizes similar on a log
  scale: \`1\` for exp()-transformed/power/boxCox/ yeoJohnson
  parameters, \`0.5\*abs(est)\` for additive/proportional/ lognormal
  error parameters, \`abs(1/digamma(est+1))\` for factorials, and
  \`log(abs(est))\*abs(est)\` for log-scale parameters. May be set
  explicitly per parameter if these defaults don't apply well.

- scaleC0:

  Number to adjust the scaling factor by if the initial gradient is
  zero.

- derivEps:

  Forward difference tolerances (relative, absolute); step size
  `h = abs(x)*derivEps[1] + derivEps[2]`.

- derivMethod:

  Derivative method for the outer problem: "switch", "central", or
  "forward". "switch" starts forward and toggles to central when
  `abs(delta(OFV)) <= derivSwitchTol`.

- derivSwitchTol:

  The tolerance to switch forward to central differences.

- covDerivMethod:

  indicates the method for calculating the derivatives while calculating
  the covariance components (Hessian and S).

- covMethod:

  Method for calculating the covariance. `"r,s"` (the default) is the
  sandwich estimator (see below). `"analytic"` uses the exact analytic
  observed-information R-matrix (reported as \\R^{-1}\\) and
  additionally returns the residual and `Omega` standard errors; it
  covers FOCEI/FOCE fits with additive, proportional, or combined error,
  mu-referenced/covariate/other structural parameters (and
  non-mu-referenced etas), and SD-scale inter-occasion variability, and
  emits a message and falls back to the finite-difference Hessian for
  anything out of scope (FO, `nAGQ > 1`, censoring, DV-transformed
  error, bounded-parameter transforms, non-SD `iovXform`, or a
  pure-proportional variance that vanishes at a near-zero prediction).
  The finite-difference methods use R (the Hessian) and S (the sum of
  individual gradient cross-products at the empirical Bayes estimates):
  `"r,s"` sandwich (`solve(R)%*%S%*%solve(R)`), `"r"` Hessian-based
  (`solve(R)`), `"s"` cross-product-based (`solve(S)`), or `""` to skip
  the covariance step. When the model has priors and `covMethod` is not
  given, `"r"` is used: S has no prior term. `"sa"` (SAEM Louis
  stochastic-approximation FIM) and `"imp"` (importance-sampling
  Monte-Carlo observed information) are also accepted for any method;
  they are computed post-fit at the converged estimates by the decoupled
  recompute engine.

- covSolveTol:

  absolute/relative ODE tolerance for the covariance solves – the
  perturbed solves behind the finite-difference methods (every probe and
  the stencil centre it is compared against) and the
  augmented-sensitivity solves behind `covMethod="analytic"`. `NULL`
  (default) derives them from the fit's own tolerances: the
  finite-difference solves use `atol` and `rtol` each times 1e-3, capped
  at 1e-7 (at the default `sigdig = 3`, `rtol = 1e-9` and
  `atol = 1e-11`), and the analytic augmented solves use
  `max(1e-12, min(1e-8, 10^-(sigdig + 6)))`. The inner problems of the
  finite-difference probes are tightened the same way, whichever
  `innerOpt` runs them: `trustFterm` and `trustMterm`, `epsilon`
  (n1qn1), and the `innerLbfgs*` tolerances (lbfgsb3c) each times 1e-3,
  capped at 1e-9. No derived tolerance goes below 1e-12 unless the fit's
  own already is. A number sets `atol = rtol = covSolveTol` for both
  kinds of solve. Estimation itself always runs at the fit's tolerances.
  When the finite-difference standard errors look noisy (they change
  with small changes to the steps or the estimates, or disagree with
  `covMethod="analytic"`), a tighter value such as `1e-10` or `1e-12`
  can help: every probe's solve error enters the differences.

- covFallback:

  what each `covMethod` falls back to when it gives no usable
  covariance: a named list, one element per method, each the ordered
  methods to try instead (the whole list, not followed further). The
  default is the established behaviour: `"r,s"` falls to `"r"` then
  `"s"` (whichever matrix is usable), `"r"` to `"s"`, `"analytic"` to
  the finite-difference `"r,s"`, `"r"` and `"s"`, and `"s"` to nothing.
  A list may also name `"sa"` and `"imp"`, which are computed after the
  fit when the finite-difference methods before them gave no covariance.
  A list you give replaces the default: a method it does not name has no
  fallback. The `"r,s"` check of a doubtful sandwich (see `covSmall`)
  only picks a listed method. The methods tried and why each was not
  used are in `fit$env$covTried`.

- covSaNBurn, covSaNEm, covSaNCov, covSaSeed, covSaWarmStart,
  covSaAutoStop:

  options of an `"sa"` covariance computed after the fit
  (`covMethod = "sa"`, or an `"sa"` listed in `covFallback`): the
  `nBurn`, `nEm`, `nSaCov`, `seed`, `warmStart` and `saCovAutoStop` of
  [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md),
  with the same defaults.

- covImpNIter, covImpIsample, covImpSeed, covImpCrossLegs:

  options of an `"imp"` covariance computed after the fit
  (`covMethod = "imp"`, or an `"imp"` listed in `covFallback`): the
  `nIter`, `isample`, `impSeed` and `covCrossLegs` of
  [`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md),
  with the same defaults.

- covPrecursor:

  what a finite-difference covariance may start from, in order of
  preference: `"fd"`, a full-stage R this fit computed under other
  settings
  ([`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  with another
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)),
  and `"analytic"`, the analytic covariance the fit holds. The first one
  the fit holds seeds the full stage's step searches with its diagonal;
  every step still passes the same acceptance test. A fresh fit holds
  neither, so this matters for
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md).
  `NULL` uses none. How it served is in `fit$env$covPrecursorUsed` and
  the fit print.

- covShortcut:

  with a precursor (see `covPrecursor`), predict the full R from the
  measured diagonal and the precursor's correlations, check the
  prediction against the objective along four fixed directions, and skip
  measuring the off-diagonals when it agrees to 1% in each (the record
  says "accepted"); otherwise they are measured as usual ("fell back").
  `FALSE` (default) always measures them.

- covGrad:

  follows `fast` (default: `TRUE` for `fast = TRUE`, `FALSE` otherwise);
  `TRUE` or `FALSE` given explicitly is kept. On a `fast = TRUE` fit,
  the full covariance (`covFull = TRUE`) takes `S` from the exact
  per-subject scores of the analytic gradient and `R` (half the Hessian
  of the objective) from central differences of the exact analytic
  gradient (relative step `1e-4` at the predicted modes, `1e-3` where
  the modes are re-converged, see below): `2 * npar` gradients and one
  at the estimate (for the scores), instead of the objective's step
  search and `npar^2` stencil. For FOCEI and FOCE the gradient at a
  perturbed parameter is taken at the individual modes predicted to
  first order from the estimate's (`d eta-hat / d theta` comes with the
  gradient), with no inner re-solve there; the predictor's error is even
  in the step and cancels in the central difference. The covariance
  step's (tightened) ODE tolerance is used for these gradients. The
  exact Laplace and AGQ, and a fit with no predictor, re-converge the
  modes at the perturbed points instead, with the relative step `1e-3`
  (the predicted-mode route also falls back to it when a perturbed point
  cannot be predicted). It changes how `R` and `S` are computed, not
  which of them `covMethod` installs. `fit$env$covRGrad` is `TRUE` when
  it served. A fit it does not cover (`fast = FALSE`, `covFull = FALSE`,
  a mixture, a prior or a penalty, a subject on the finite-difference
  gradient, or an asymmetric differenced Hessian) takes the usual
  finite-difference covariance; that is silent when `covGrad` was not
  given, and one message when `covGrad = TRUE` was.

  Singular or non-identifiable models: the exact `R` and `S` can differ
  from the stencil's where the objective is flat, so the covariance
  method that is installed (`covMethod = "r,s"` falls back to `"r"`,
  `"|r|"` and so on) or the standard errors can change. A model with
  collinear parameters can get no standard errors at all, with a message
  that names the parameters. The stencil can be the better route there:
  a Poisson Laplace fit gave standard errors of 0.18 / 0.23 / 0.04 with
  the stencil and 5.3 / 5.3 / 1.05 with the exact gradient.
  `covGrad = FALSE` gives the previous covariance.

- corWarn:

  warn when two estimates' correlation is at least this in absolute
  value after the covariance step; `NA` or `Inf` turns the warning off.

- covFull:

  shape of `fit$cov`. `TRUE` (default) installs the full theta +
  residual sigma + Omega covariance (assembled analytically for
  `covMethod="analytic"`, or by central finite differences over the same
  parameter set otherwise). For the finite-difference methods it follows
  `covMethod`: `"r,s"` is the full sandwich
  `solve(Rfull) %*% Sfull %*% solve(Rfull)`, `"s"` is `solve(Sfull)`,
  `"r"` is `solve(Rfull)`. `FALSE` installs only the structural-theta
  block (the historical shape). The installed shape is named by
  `fit$covMethod` – `"r,s (full)"` versus `"r,s"` – and the other shape
  is cached, so
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  swaps between them without recomputing either. Both shapes come from
  one finite-difference computation over the full parameter set (the
  structural-theta shape is its theta block), at the steps `gillKcov`,
  `gillStepCov` and `gillFtolCov` choose, so `rmatNorm`, `smatNorm` and
  `covGillF` do not apply; the theta-only stage runs separately (with
  them) for a mixture, a mu-referenced model, a generalized
  log-likelihood, `gillKcov = 0` or `covDerivMethod = "forward"`.

- fast:

  When `TRUE`, compute the outer (population) gradient analytically from
  Almquist (2015) sensitivity equations instead of by finite
  differences, and use the Eq-48 random-effect extrapolation for the
  next inner-problem starting values. Requires an analytic-scope model.
  Conditionally Gaussian endpoints route through the general (f,R)
  assembler, which covers more than the plain add/prop case – multiple
  endpoints, combined and power error, both-sides transforms and
  estimated boxCox/yeoJohnson lambdas. A single non-Gaussian
  (`ll()`/generalized) endpoint instead differentiates the log-density
  directly, giving an exact inner Hessian and analytic outer gradient.
  Out of scope are `linCmt()`, `fo`, a theta mu-referenced by several
  random effects, and (for the non-Gaussian path) multiple endpoints,
  censoring or `nAGQ > 1`; those fall back to the finite-difference
  gradient with a message (linCmt() and out-of-scope log-likelihood
  models downgrade to `fast=FALSE` up front). When unspecified, the
  outer optimizer defaults to `"trust"` for FOCEi and FOCE and
  `"nlminb"` for AGQ and `adjointGrad` (vs `"bobyqa"` for `fast=FALSE`);
  pairing `fast=TRUE` with a derivative-free `outerOpt` reverts to
  `fast=FALSE`. The `*f` methods (e.g. `foceif`) default this to `TRUE`.
  With the default `outerOpt="trust"` the curvature comes from the
  damped-BFGS update (`outerTrustHessian="auto"`); the exact outer
  Hessian is `outerTrustHessian="analytic"`, and `"hybrid"` reseeds BFGS
  from it.

- dropZeroSens:

  When `TRUE`, the inner and outer sensitivity models leave out
  structurally zero sensitivity states (zero initial value, no direct
  parameter term and depending only on other zero states), for example
  the depot's sensitivity to clearance. The default is
  `getOption("nlmixr2est.dropZeroSens", TRUE)` (the old option
  `nlmixr2est.sensPrune` is still read when it is unset). It needs an
  rxode2 whose `.rxSens()` has `prune=`; otherwise it has no effect.
  `matExp()`/`indLin()`, `linCmt()` and lag-variable models, data with
  replace/multiply events or a compartment turned off, and fits with a
  registered estimation interceptor, stay unpruned.

- sensPrune:

  Deprecated alias of `dropZeroSens`: a supplied value is used as
  `dropZeroSens` and a message says so once per session. Giving both
  with different values is an error.

- outerShare:

  When `TRUE` (default), the outer model of the `fast=TRUE` gradient
  writes each repeated sub-expression once, which shortens the set-up of
  large models; the gradient is the same to round-off. It needs an
  rxode2 whose `.rxSens()` has `share=`, and has no effect with
  `adjointGrad=TRUE`.

- priorMethod:

  Which of the shared prior kernel's three omega conventions
  (nlmixr2/rxode2#1270) to evaluate an `ini({})` `prior()` under –
  `"general"` (textbook Bayesian), `"nwpri"` (NONMEM's own
  `$PRIOR NWPRI`), or `"tnpri"` (the Monolix/NONMEM-own-estimation
  joint-normal convention on omega). The default, `"auto"`, reads the
  convention off what the model's own `ini({})` actually wrote (an
  `invWishart()` degrees-of- freedom prior on an omega block means
  `"nwpri"`; a normal prior directly on an omega element means
  `"tnpri"`; anything else, including a
  [`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html) prior, means
  `"general"`) – deliberately never a fixed default, since the identical
  `invWishart(nu)` syntax means a different number under `"general"` and
  `"nwpri"`. Setting this explicitly forces that convention regardless
  of what auto-detection would have picked, and errors before any
  estimation starts if the model's priors are not representable under it
  (e.g. `priorMethod="tnpri"` on a model with an `invWishart()` prior).
  Ignored when the model has no prior at all.

  `"none"` builds no prior specification: the `ini({})` priors stay on
  the model but are not evaluated, so the objective is the plain
  (unpenalized) likelihood. It exists for callers that handled the
  priors somewhere else and only finalize through this control – a
  sampler that already drew from the posterior, say – where building a
  specification would at best be unused and at worst refuse a prior this
  kernel cannot evaluate but the caller could.

- fdOutlierZ:

  Cut of the Iglewicz-Hoaglin modified z-score that decides whether a
  finite-differenced subject's slope is an outlier against the exact
  analytic slopes, and so whether \`fdChartrand\` refines it. The
  conventional 3.5; lower it to make the pass fire more readily (and to
  exercise it), raise it to suppress it without turning \`fdChartrand\`
  off.

- fdOutlierScale:

  Test the outlier criterion on the \*\*per-observation\*\* slope
  (\`TRUE\`, the default) rather than the raw one. A per-subject slope
  scales with how much data that subject carries, so raw slopes from a
  3-observation and a 20-observation subject are not draws from one
  distribution – pooling them makes a legitimately large slope look like
  an outlier on unbalanced or sparse data. Only the test is scaled; the
  gradient itself is untouched. On balanced data this changes nothing,
  since dividing every slope by the same count leaves the modified
  z-score unchanged.

- fdRefine:

  Estimator used to recompute a finite-differenced slope once the
  outlier pass fires. On noisy, hard-to-solve likelihood surfaces the
  ordering is roughly \`"richardson"\` \< \`"lanczos"\` \<
  \`"chartrand"\`:

  \* \`"richardson"\` – Richardson extrapolation of central differences
  at \`h, h/v, h/v^2, ...\`, cancelling the \`h^2, h^4, ...\` truncation
  terms in turn. Cheapest, and right when the surface is smooth and only
  truncation matters. It extrapolates toward \`h -\> 0\`, which is
  \*into\* the noise, so it is the wrong instrument when the noise floor
  is what limits the difference. \* \`"lanczos"\` – the Lanczos
  generalized derivative, a least-squares slope through \`2m+1\` points.
  Same \`O(h^2)\` truncation as a central difference but lower variance,
  since independent evaluation noise averages down as points are added
  rather than being amplified. The middle rung. \* \`"chartrand"\`
  (default) – total-variation regularized differentiation over a wide
  interval, which absorbs curvature through the regularized derivative
  itself instead of assuming a stencil. Most expensive and most robust
  to a genuinely rough surface.

  All three apply identically: they are gated by the same outlier test,
  touch only the finite-differenced subjects, and never recompute a
  subject whose analytic gradient is available.

- fdLanczosM:

  Half-width \`m\` of the \`"lanczos"\` estimator (\`2m\` evaluations).

- fdRichardsonR:

  Depth of the \`"richardson"\` extrapolation table.

- fdRichardsonV:

  Step-shrink ratio \`v\` of the \`"richardson"\` estimator.

- fdChartrandAll:

  When the outlier pass fires for a parameter, refine \*\*every\*\*
  finite-differenced subject with the Chartrand TV derivative rather
  than only the outlying ones. Subjects whose augmented solve succeeded
  keep their exact analytic gradient either way – only finite
  differences are ever recomputed. Default \`FALSE\` (refine the
  outliers only).

- fdOutlierAny:

  Let an outlier among the \*\*exact analytic\*\* slopes fire the
  outlier pass as well, not only an outlier among the finite
  differences. Still only the finite differences are recomputed. Default
  \`FALSE\`.

- fdIndividualStep:

  For the per-subject finite-difference fallback of the analytic outer
  gradient (\`fast=TRUE\`), search the shi step size separately for
  every flagged subject (\`TRUE\`, the default) rather than once on the
  summed objective over them. The subjects that reach this path are the
  badly conditioned ones, so one shared step cannot suit them all; a
  per-subject search also supplies the population of converged peers a
  clamped step is repaired from. \`FALSE\` restores the single shared
  step, which costs fewer evaluations.

- fdChartrand:

  Refine finite-difference slopes that the robust outlier test flags
  (default `TRUE`). When a subject's per-parameter slope sits far
  outside the modified z-score interval of the others, its central
  difference is suspect; those slopes – and only those – are recomputed
  with a total-variation regularized derivative (Chartrand) on a wide
  interval. Set `FALSE` to keep the plain central difference.

  On by default because the outlier test is itself the gate: a
  well-behaved problem flags nothing and pays nothing, so the cost falls
  only on the complex fits where a slope really is an outlier – exactly
  where you would want the refinement, and where a user is least likely
  to know to ask for it. `fit$env$nFdOutlier` reports flagged parameters
  and refined slopes, so you can see whether it engaged for a given fit.

  Worth knowing when judging it: the measurements that originally
  motivated this refinement were taken while the likelihood and the Shi
  step selection were both faulty, so they do not evidence its value on
  current code, and it has not been observed to trigger on ordinary
  fits.

- foceEbeTol:

  Convergence tolerance on the score of the FOCE frozen-variance EBE
  re-solve, which the analytic outer gradient (`fast=TRUE`,
  `interaction=FALSE`) needs because FOCE's mode is not the inner
  problem's mode. `NULL` (default) uses `1e-9`; the first iteration uses
  a looser `1e-3` so an already-stationary eta is returned untouched.
  Unlike the solver and optimizer tolerances this is not derived from
  `sigdig` – it is a convergence target on an inner Newton rather than a
  precision request. It also bounds the Newton decrement at which a
  stalled subject is accepted at the ODE solve's noise floor rather than
  finite-differenced on its own. Set it explicitly to test whether a
  fit's finite-difference fallbacks are tolerance-driven.

- etaPolish:

  How the etas are finished for the analytic outer gradient
  (`fast=TRUE`). The inner optimizer stops at its own tolerance, but the
  analytic gradient is the exact derivative of the objective only at the
  eta mode, so without a polish the reported objective and its gradient
  carry an error of the order of that tolerance. `"none"` keeps the etas
  where the inner optimizer stopped. `"newton1"` takes one exact-Hessian
  Newton step per subject after the inner optimizer (step capped at 1,
  Hessian must be positive definite; for FOCEI and AGQ a subject whose
  objective would rise keeps its eta) and evaluates the objective and
  the gradient at the new eta. `"newton"` (default, from
  `getOption("nlmixr2est.etaPolish", "newton")`) takes exact-Hessian
  Newton steps to round-off (to `foceEbeTol` or the ODE solve's noise
  floor), so the objective and the gradient are taken at the same eta
  mode. The Hessian is the exact second-order one (no Gauss-Newton, no
  finite differences), so the modes apply to the forward-sensitivity
  route of `fast=TRUE`; other fits are not changed. With a polish and
  `nAGQ > 1` the quadrature nodes are evaluated once, at the polished
  eta. Passed on by
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  and
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md).

- hessEps:

  is a double value representing the epsilon for the Hessian
  calculation. This is used for the R matrix calculation.

- hessEpsLlik:

  is a double value representing the epsilon for the Hessian calculation
  when doing focei generalized log-likelihood estimation. This is used
  for the R matrix calculation.

- optimHessType:

  Hessian type for numeric-difference individual Hessians in generalized
  log-likelihood estimation: "central" (matches R's \`optimHess()\`,
  default) or "forward" (faster). The integer code a control stores is
  accepted too: 1 (central) or 3 (forward) in \`foceiControl()\`, 2
  (central) or 1 (forward) in the nlm-family controls.

- optimHessCovType:

  Hessian type for numeric-difference individual Hessians used for the
  covariance step/final likelihood: "central" (more accurate, used here)
  or "forward". The integer code a control stores is accepted too: 1
  (central) or 3 (forward) in \`foceiControl()\`.

- hessEtaStepMin:

  Floor on the finite-difference step used for the individual (eta)
  Hessian in generalized log-likelihood estimation, expressed as a
  fraction of that random effect's own standard deviation
  (`sqrt(diag(Omega))`). Default `0.05`; `0` restores the plain absolute
  `shi21hMin` floor.

  The Shi (2021) step search is told the function's noise floor is
  `rxControl(atolSens=)`, but the inner gradient it differences comes
  out of a sensitivity solve that `rtolSens` governs as well, so the
  noise is understated and the search shrinks the step until the
  difference is taken inside it. `n1qn1` absorbs that – it uses this
  Hessian only as a warm-start seed and then corrects it by its own
  quasi-Newton updates as it iterates – but `innerOpt="trust"`
  re-derives it as its trust-region model Hessian at every trial point,
  with nothing to correct it, and adds its log-determinant to the
  reported objective. Flooring the step relative to the eta scale stops
  the runaway without paying for a tighter solve. It applies to every
  inner optimizer: the step a finite difference needs is a property of
  the problem, not of who consumes the Hessian.

- censOption:

  Treatment of the second derivative for censored (M2/M3/M4/BLQ)
  observations in the FOCEI family. `"gauss"` (the default) keeps the
  historic uncensored Gauss-Newton curvature, matching common PMx tools;
  `"laplace"` uses the exact censored second derivative of the objective
  (a proper Laplace inner Hessian and analytic covariance). Accepted by
  `saemControl`/`nlmControl` for a uniform interface but inert there –
  SAEM (stochastic EM) has no Laplace inner Hessian, and NLM uses a
  finite-difference Hessian that already reflects censoring exactly.

- eventType:

  Event gradient type for dosing events; Can be "central" or "forward".
  The integer code a control stores is accepted too: 2 (central) or 3
  (forward) in \`foceiControl()\`, 2 (central) or 1 (forward) in the
  nlm-family controls.

- eventSens:

  Controls how dosing/event-parameter (\`alag\`, \`F\`, \`rate\`,
  \`dur\`) sensitivities are computed for THETA/ETA gradients:
  \`"jump"\` (default) uses rxode2's analytic event sensitivities;
  \`"fd"\` uses the legacy finite-difference behavior. Also gates the
  analytic moving-boundary correction for a modeled \`alag()\`/\`f()\`
  on a \`linCmt()\` compartment; set \`"fd"\` if that model infuses a
  dose into the lagged/scaled compartment (rxode2/rxode2#1236), or if
  the regimen also doses an \*unlagged/unscaled\* compartment alongside
  the lagged/scaled one – a common design for estimating \`f()\` from
  paired IV+oral data (rxode2/rxode2#1237).

- centralDerivEps:

  Central difference tolerances (relative, absolute); step size
  `h = abs(x)*derivEps[1] + derivEps[2]`.

- lbfgsLmm:

  An integer giving the number of BFGS updates retained in the
  "L-BFGS-B" method, It defaults to 7.

- lbfgsPgtol:

  Projected-gradient convergence tolerance for "L-BFGS-B": iteration
  stops when `max(| proj g_i |) <= lbfgsPgtol`. Defaults to \`0\` (check
  suppressed).

- lbfgsFactr:

  Convergence factor for "L-BFGS-B": converges when the objective
  reduction is within `lbfgsFactr * .Machine$double.eps`. Derived from
  `sigdig` as `10^(-sigdig-2) / .Machine$double.eps`, two orders tighter
  than the other `sigdig`-derived tolerances. It tests the objective
  reduction of a SINGLE step rather than stationarity, so a target of
  `10^-sigdig` stops as soon as one step is small; the extra two orders
  are what make the analytic-gradient (`fast=TRUE`) methods reach the
  same optimum as the derivative-free default.

- eigen:

  A boolean indicating if eigenvectors are calculated to include a
  condition number calculation.

- condWarn:

  warn when the condition number of the covariance's correlation matrix
  exceeds this; `NA` or `Inf` turns the warning off.

- diagXform:

  Transformation used on the diagonal of `chol(solve(omega))` (the
  FOCEi-estimated parameters): one of `"sqrt"` (default), `"log"`, or
  `"identity"`.

- iovXform:

  Transformation used on the diagonal of the IOV: one of `"sd"`,
  `"var"`, `"logsd"`, or `"logvar"`. This parameterizes the magnitude
  theta of the `"theta"` `iovMethod`; it has no effect under `"omega"`,
  where the magnitude is fixed at one and the variability is carried by
  the omega block itself, or under saem, which estimates the occasion
  variance directly.

- iovMethod:

  How inter-occasion variability is expanded before estimation: one of
  `"auto"` (default), `"theta"` or `"omega"`.

  `"theta"` is the long-standing expansion: each occasion parameter
  becomes a magnitude theta, with one unit-variance eta per occasion
  fixed to it. That shape cannot represent a correlation between two
  occasion parameters.

  `"omega"` instead fixes the magnitude theta at one and estimates the
  per-occasion eta blocks directly, occasion one being the block and the
  rest repeating it (NONMEM's `$OMEGA BLOCK(n) SAME`). The correlation
  then lives in the estimated block.

  `"auto"` picks `"omega"` when the IOV block has any off-diagonal
  element, since `"theta"` provably cannot represent one, and `"theta"`
  otherwise. `"omega"` may be asked for on a diagonal block as well, so
  the two can be compared on the same model. The choice is made per
  LEVEL of variability, so a correlation on `occ` does not change how an
  unrelated diagonal `occ2` is expanded.

  `"omega"` is only available for estimation methods that honour the
  repeated block (the FOCEi family). `saem` and the variational,
  nonparametric and importance-sampling methods estimate omega
  elsewhere, so they continue to refuse a correlated occasion block
  rather than silently estimate each occasion on its own.

  The two are the same statistical model – at an occasion variance of
  one, where the parameterizations coincide, they agree on the objective
  to machine precision, and evaluated at matched random effects they
  agree to ~2e-8 at any variance. They are not interchangeable in
  practice: `"theta"` hands FOCEi's inner optimizer unit-scale etas and
  so converges the inner problem better when the occasion variance is
  far from one. That is why `"auto"` keeps `"theta"` unless a
  correlation forces `"omega"`.

- sumProd:

  Is a boolean indicating if the model should change multiplication to
  high precision multiplication and sums to high precision sums using
  the PreciseSums package. By default this is `FALSE`.

- optExpression:

  Optimize the rxode2 expression to speed up calculation. By default
  this is turned on.

- literalFix:

  boolean, substitute fixed population values as literals and re-adjust
  ui and parameter estimates after optimization; Default is \`TRUE\`.

- literalFixRes:

  boolean, substitute fixed population values as literals and re-adjust
  ui and parameter estimates after optimization; Default is \`TRUE\`.

- ci:

  Confidence level for some tables. By default this is 0.95 or 95%
  confidence.

- useColor:

  Logical (or \`NULL\`) emit ANSI bold/color escapes in the iteration
  print. \`NULL\` (default) defers to \[crayon::has_color()\].

- boundTol:

  Tolerance for boundary issues.

- calcTables:

  This boolean is to determine if the foceiFit will calculate tables. By
  default this is `TRUE`

- noAbort:

  Boolean to indicate if you should abort the FOCEi evaluation if it
  runs into troubles. (default TRUE)

- interaction:

  Boolean indicate FOCEi should be used (TRUE) instead of FOCE (FALSE)

- foce:

  Controls how FOCE (`interaction = FALSE`) evaluates the residual
  variance R in the inner objective; ignored for FOCEi. Either
  `"nonmem"` (default) or `"foce+"`:

  - `"nonmem"` freezes R at the `eta = 0` population prediction and
    holds it constant across the inner optimization. This follows
    NONMEM's residual-variance convention for FOCE without interaction.

  - `"foce+"` evaluates R at the current conditional `eta` (the live
    variance), keeping the truncated FOCE inner score, which is refined
    before evaluating the marginal objective. It retains the
    live-variance convention used in nlmixr2est 6.0.1 and earlier. It
    differs from NONMEM's FOCE without interaction and omits the
    variance derivatives included in FOCEI.

- cholSEtol:

  tolerance for Generalized Cholesky Decomposition. Defaults to
  suggested (.Machine\$double.eps)^(1/3)

- cholAccept:

  Tolerance to accept a Generalized Cholesky Decomposition for a R or S
  matrix.

- resetEtaP:

  P-value for resetting an individual ETA to 0 during optimization,
  based on a z-test of `chol(omega^-1) %*% eta` or `eta/sd(allEtas)`.
  \`0\` = never reset, \`1\` = always reset.

- resetThetaP:

  P-value for resetting mu-referenced THETAs based on ETA drift, checked
  at the start and near a local minimum (see `resetThetaCheckPer`).
  \`0\` = never reset (the default); \`1\` is not allowed. Defaults to
  off: when the etas cannot re-center the reset repeats without progress
  and can error the fit out, and where it converges it reaches a worse
  optimum than leaving it off.

- resetThetaFinalP:

  represents the p-value for resetting the population mu-referenced
  THETA parameters based on ETA drift during optimization, and resetting
  the optimization one final time. \`0\` = never reset (the default);
  see `resetThetaP`.

- diagOmegaBoundUpper:

  Upper bound of the diagonal omega matrix, as
  `diag(omega)*diagOmegaBoundUpper`. \`1\` = no upper bound.

- diagOmegaBoundLower:

  Lower bound of the diagonal omega matrix, as
  `diag(omega)/diagOmegaBoundLower`. \`1\` = no lower bound.

- cholSEOpt:

  Boolean indicating if the generalized Cholesky should be used while
  optimizing.

- cholSECov:

  Boolean indicating if the generalized Cholesky should be used while
  calculating the Covariance Matrix.

- fo:

  is a boolean indicating if this is a FO approximation routine.

- covTryHarder:

  If the R matrix is non-positive definite and cannot be corrected to be
  non-positive definite try estimating the Hessian on the unscaled
  parameter space.

- outerOpt:

  optimization method for the outer problem Fast `"nlminb"` fits use
  gradients only by default. Set `outerTrustHessian="analytic"` to
  request the analytical outer Hessian for supported Gaussian
  FOCE/FOCE+/FOCEI/AGQ models, restarting with gradients only if
  curvature is unavailable. `"trust"` is a trust-region Newton method
  (RcppTrust) built on that same Hessian; see `outerTrustHessian`; it is
  the default for fast FOCEi and FOCE (with the BFGS curvature unless
  `outerTrustHessian` says otherwise). A parameter whose steps keep
  leaving the box is held on its bound. Other optimizers can be added
  with
  [`foceiOuterOptRegister()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiOuterOptRegister.md);
  `outerOpt` may also be an optimizer function itself.

- outerOptFallback:

  Bounded derivative-free outer optimizer (a registered name) that
  replaces a gradient-based `outerOpt` when `fast=TRUE` and the first
  outer gradient is not analytic: a finite-difference gradient of the
  inner problem's noisy objective can stop a gradient-based optimizer
  early. `"none"` keeps `outerOpt`.

- innerOpt:

  optimization method for the inner (per-subject eta) problem:
  \`"auto"\` (default), \`"trust"\` (RcppTrust trust-region Newton,
  using an exact Gauss-Newton+Omega^-1 Hessian every iteration),
  \`"n1qn1"\` (quasi-Newton, gets a Hessian only once as a warm-start
  seed), \`"lbfgsb3c"\` (thread-safe L-BFGS-B from \`lbfgsb3c\`,
  controlled by the \`innerLbfgs\*\` arguments), \`"steihaug"\`
  (RcppTrust truncated conjugate-gradient trust region on the same
  Hessian as \`"trust"\`, using the \`trust\*\` controls) or
  \`"newuoa"\` (RcppTrust derivative-free NEWUOA). \`"auto"\` never
  picks the last three.

  \`"auto"\` picks \`"n1qn1"\` for a generalized-likelihood endpoint
  (\`dnorm()\`, \`ll()\`, \`dpois()\`, ...) and \`"trust"\` for
  everything else. Such an endpoint has no Gauss-Newton shortcut, so the
  inner eta Hessian is finite-differenced; \`"trust"\` rebuilds it at
  every trial point, which costs 2\*neta inner solves each time, while
  \`"n1qn1"\` builds it once as a warm-start seed and corrects it with
  its own quasi-Newton updates. On everything else \`"trust"\` is
  typically the faster of the two.

- innerHessian:

  Inner optimization curvature: \`"focei"\` (default) or
  \`"conditional"\`. Full conditional curvature requires fast Gaussian
  FOCEI. Inner trust uses it at each trial; n1qn1 uses it with
  \`warm="calc"\`. Value, gradient and full curvature share one
  sensitivity solve. The marginal objective's FOCEI curvature is
  unchanged. It is not supported with registered external likelihood
  contributions.

- detHessian:

  Curvature entering the objective's Laplace log-determinant:
  \`"focei"\` (default), the Gauss-Newton expected information, or
  \`"conditional"\`, the full conditional Hessian (the observed
  information at the conditional mode, as NONMEM's LAPLACE).
  \`"conditional"\` requires fast Gaussian FOCEI; the analytic outer
  gradient then carries the matching third-order terms, and the analytic
  covariance falls back to finite differences.

- hessianMethod:

  For a non-normal-endpoint model (any distribution other than `norm`),
  the per-subject inner Hessian has no Gaussian Gauss-Newton shortcut
  and falls back to a finite difference of the gradient every
  \`innerOpt="trust"\` Newton step (\`calcEtaHessian()\`,
  \`src/inner.cpp\`). \`"fd"\` (default) recomputes this Hessian from
  scratch every Newton step via finite difference. \`"bfgs"\` is the
  damped BFGS update (Nocedal & Wright, \*Numerical Optimization\*, 2nd
  ed., 2006, Procedure 18.2), always positive definite; \`"sr1"\` is the
  Symmetric Rank-1 update (Nocedal & Wright; Murtagh & Sargent,
  \*Comput. J.\* 13, 1970), not forced positive definite; \`"bofill"\`
  is Bofill's (1994, \*J. Comput. Chem.\* 15, 1-11)
  SR1/Powell-Symmetric-Broyden blend. All three are built from
  consecutive Newton steps' already-computed gradients (no extra
  evaluations), seeded from one \`"fd"\`-style Hessian on the first
  Newton step of each inner solve.

  Unlike \`trustControl(hessianMethod=)\`'s analogous OUTER-theta option
  (where \`"sr1"\` is the default), this inner Hessian is not just a
  step-direction aid: \`LikInner2()\` (\`src/inner.cpp\`) adds this
  Hessian's log-determinant directly into the reported Laplace
  objective, which the OUTER optimizer then searches over. A
  quasi-Newton estimate built from the handful of Newton steps one
  subject's inner solve takes is accurate enough to guide the step but
  not accurate enough to serve as that objective term – confirmed on a
  real one-compartment IV model fit as a general `ll()`/\`dnorm()\`
  endpoint: \`"bfgs"\`/\`"sr1"\`/\`"bofill"\` all converged to the same
  wrong \`Vc\` (about 90 against a simulated 70 and a plain
  (non-\`ll()\`) \`focei\` fit's 67, with a \*worse\* reported objective
  than \`"fd"\`'s correct answer) – the biased log-determinant misleads
  the outer search into a worse point it reports as better. \`"fd"\`'s
  fresh finite difference has no such bias, so it stays the default here
  even though \`"bfgs"\`/\`"sr1"\`/\`"bofill"\` remain available (and
  are genuinely faster, per this package's own small benchmark,
  \`inst/benchmarks/benchmark-focei-hessian-method.R\`) for a caller who
  has verified their model does not depend on this Hessian's precision.
  Has no effect for normal-endpoint models (the Gauss-Newton inner
  Hessian is used unconditionally there). Only meaningful with
  \`innerOpt="trust"\`, which the default \`innerOpt="auto"\` does not
  pick for these models – so setting this needs \`innerOpt="trust"\`
  pinned as well. Asking for \`"bfgs"\`/\`"sr1"\`/\`"bofill"\` under any
  other inner optimizer is an error rather than a silent no-op:
  \`foceiControl()\` refuses a pinned \`innerOpt\`, and the fit refuses
  one \`"auto"\` resolves to \`"n1qn1"\`.

- trustConf:

  confidence level defining the \`innerOpt="trust"\` trust-region
  radius: since eta ~ N(0, Omega), the radius (in
  sqrt(diag(Omega))-scaled units) is \`sqrt(qchisq(trustConf,
  df=neta))\`, the boundary of the \`trustConf\`-level eta confidence
  region. Default 0.975.

- trustRinit:

  initial \`innerOpt="trust"\` trust-region radius. \`NULL\` (default)
  derives it from \`trustConf\`.

- trustRmax:

  maximum \`innerOpt="trust"\` trust-region radius. \`NULL\` (default)
  derives it from \`trustConf\`.

- trustFterm, trustMterm:

  \`innerOpt="trust"\`'s own function-value and predicted-decrease
  convergence tolerances for the per-subject Newton solve. \`NULL\`
  (default) uses \`10^(-sigdig-2)\`, two orders tighter than the plain
  \`10^(-sigdig)\` most tolerances here use, for the same reason
  \`lbfgsFactr\` is: the inner solve is the function the outer problem
  differentiates, so this tolerance sets the objective's noise floor and
  a finite-difference outer gradient cannot resolve a step below it.
  Left at the plain \`10^(-sigdig)\`, an \`nAGQ=2\` \`theo_sd\` fit
  stopped at an objective of 134.46 against 118.52, and took longer
  doing it – the noisy gradient misleads the outer search as well as
  lengthening it. Deliberately NOT derived from \`epsilon\`
  (\`"n1qn1"\`'s own, unrelated "precision of estimate" tolerance) –
  tying \`"trust"\`'s stopping criterion to a value picked for a
  different optimizer is exactly the coupling these parameters exist to
  remove. Has no effect unless \`innerOpt="trust"\`.

- trustPolish:

  logical; when \`TRUE\`, each converged \`innerOpt="trust"\` solve
  re-enters once from its ETAs with the squared
  \`trustFterm\`/\`trustMterm\` (floored at \`1e-10\`; not under a
  quasi-Newton \`hessianMethod\`). This makes the objective nearly
  independent of the warm-start ETAs and can help a fit that stops short
  of its minimum (#1152). The \`"bobyqa"\` outer search then also
  restarts once from where it stops, which costs about twice the outer
  evaluations. \`FALSE\` (default) keeps the plain trust solve and a
  single outer search.

- steihaugPolish, newuoaPolish:

  logical; the \`trustPolish\` polish for a converged
  \`innerOpt="steihaug"\` solve (the same re-entry) or
  \`innerOpt="newuoa"\` solve (up to 4 Newton steps, down to
  \`trustFterm\`). \`FALSE\` (default) keeps the plain solve.

- newuoaRhoend:

  final NEWUOA trust-region radius for \`innerOpt="newuoa"\`, in
  sqrt(diag(Omega)) units. \`NULL\` (default) uses \`sqrt(rtol)\` of the
  FOCEi ODE solve (\`rxControl\`), the precision that solve can resolve
  a minimum to.

- bobyqaStationary:

  logical; when \`TRUE\` (default), a normal exit of the \`"bobyqa"\`
  outer search is checked with a central-difference gradient and a
  downhill probe. If the probe lowers the objective by more than
  \`10^(1-sigdig)\`, bobyqa restarts from there (up to 3 times, within
  \`maxOuterIterations\`). This catches a search that stops in a narrow
  valley short of the minimum (#1196); \`FALSE\` skips the check.

- scaleAdapt:

  maximum number of times the \`"bobyqa"\` outer search restarts on a
  scale adapted to the curvature where it stopped, one unit per marginal
  standard error. It restarts while each restart gains more than
  \`10^(1-sigdig)\`. \`NULL\` (default) uses 3 when a \`theta\` is
  scaled as linear (see \`scaleLinear\`) and 0 otherwise; \`0\` turns it
  off.

- innerLbfgsLmm:

  number of BFGS updates retained by the \`innerOpt="lbfgsb3c"\`
  L-BFGS-B solve; a whole number of at least 1. Defaults to 5.

- innerLbfgsFactr, innerLbfgsPgtol:

  \`innerOpt="lbfgsb3c"\`'s own L-BFGS-B objective-reduction factor and
  projected-gradient tolerance, separate from the outer
  \`lbfgsFactr\`/\`lbfgsPgtol\`. \`NULL\` (default) derives them from
  \`sigdig\`: \`innerLbfgsFactr\` is \`10^(-sigdig-2) /
  .Machine\$double.eps\` (floored at 1) and \`innerLbfgsPgtol\` is
  \`10^(-sigdig-2)\`, the same scale as \`trustFterm\`.

- innerLbfgsAbstol, innerLbfgsReltol:

  \`innerOpt="lbfgsb3c"\`'s absolute and relative eta-change tolerances,
  separate from the outer \`abstol\`/\`reltol\`. \`NULL\` (default) uses
  \`10^(-sigdig-2)\`. With \`innerOpt="lbfgsb3c"\`,
  \`maxInnerIterations\` caps the function evaluations of each solve.

- outerTrustHessian:

  Curvature source for `outerOpt="trust"` or `"nlminb"`. For `"nlminb"`,
  `"auto"`, `"hybrid"` and `"bfgs"` leave curvature to its BFGS
  approximation; `"analytic"` and `"fd"` request a Hessian. For
  `"trust"`, `"auto"` (default) is `"bfgs"`, which reached the
  exact-Hessian optimum in less time. `"hybrid"` is the damped-BFGS
  update reseeded from the analytical outer Hessian on its first
  curvature call and every `outerTrustHybridEvery` after. `"analytic"`
  uses the analytical outer Hessian at every iteration. Both require
  `fast=TRUE` and fall back to the BFGS update if the Hessian is refused
  mid-fit. When the BFGS or hybrid matrix leaves the Newton decrement at
  the end of a converged run in doubt, the exact Hessian there (for
  `"bfgs"`, a finite-difference Hessian of the gradient) decides whether
  the fit stopped short of a stationary point (and a restart starts from
  it). `"bfgs"` needs no theta-theta second-order sensitivities and is
  the damped BFGS update (Nocedal & Wright, Numerical Optimization 2nd
  ed., Procedure 18.2) built from consecutive gradients, so it adds no
  evaluations during the run (only the end-point check above). `"fd"`
  differences the outer gradient, costing one extra population gradient
  per parameter per iteration.

- outerTrustRinit, outerTrustRmax:

  Initial and maximum trust-region radius for `outerOpt="trust"`, in the
  scaled-parameter space the outer problem optimizes in. `NULL`
  (default) derives `outerTrustRinit` from
  [`RcppTrust::bobyqa()`](https://nlmixr2.github.io/RcppTrust/reference/bobyqa.html)'s
  own default-rhobeg formula and `outerTrustRmax` as
  `8 * outerTrustRinit`.

- outerTrustFterm, outerTrustMterm:

  Function-value and predicted-decrease convergence tolerances for
  `outerOpt="trust"`. `NULL` (default) uses `10^(-sigdig-2)`;
  `outerTrustMterm` defaults to `outerTrustFterm`.

- outerTrustRelStep:

  Relative step handed to the analytical outer Hessian, and used for the
  `outerTrustHessian="fd"` gradient difference and the BFGS end-point
  check.

- outerTrustRestarts:

  How many times `outerOpt="trust"` may re-enter the trust region from
  its own reported solution when the Newton decrement there says the
  point is not stationary. A collapsing trust region satisfies the
  solver's own convergence test at a point that is not a minimum;
  re-entering restores the initial radius. `maxOuterIterations` is the
  total across restarts, not per restart.

- outerTrustHybridEvery:

  For `outerTrustHessian="hybrid"`, the analytical outer Hessian is
  computed on every `outerTrustHybridEvery`-th call that needs curvature
  (roughly every that many accepted steps), starting with the first; the
  damped-BFGS update serves the calls in between. `1` uses the exact
  Hessian at every such call.

- rhobeg:

  Initial trust region radius for the bobyqa outer optimizer (with
  \`rhoend\`, must satisfy \`0 \< rhoend \< rhobeg\`). Default \`0.2\`
  (20 \`abs(upper-lower)/2\`. (bobyqa)

- rhoend:

  Final trust region radius. If not defined, \`10^(-sigdig)\` is used.
  (bobyqa)

- npt:

  Number of points for bobyqa's quadratic approximation to the
  objective; must be in \`\[n+2, (n+1)(n+2)/2\]\`. Defaults to \`2\*n +
  1\`. (bobyqa)

- rel.tol:

  Relative tolerance before nlminb stops (nlmimb). \`NULL\` (default)
  uses \`10^(-sigdig)\`, or \`10^(-sigdig-2)\` with \`fast=TRUE\`, whose
  analytic gradient can resolve the tighter optimum.

- x.tol:

  X tolerance for nlmixr2 optimizer

- eval.max:

  Number of maximum evaluations of the objective function (nlmimb)

- iter.max:

  Maximum number of iterations allowed (nlmimb)

- abstol:

  Absolute tolerance for nlmixr2 optimizer (BFGS)

- reltol:

  tolerance for nlmixr2 (BFGS)

- resetHessianAndEta:

  is a boolean representing if the individual Hessian is reset when ETAs
  are reset using the option `resetEtaP`.

- muModel:

  Mu-referenced-FOCEI-family regression variant: `"none"` (default,
  ordinary FOCEI); `"lin"` (`mfocei`/`mfoce`/`magq`/`mlaplace`) profiles
  mu-referenced population thetas and covariate coefficients out of the
  outer optimizer via closed-form OLS regression of each subject's
  back-calculated value on the covariates (`muModelTol`/
  `muModelMaxCycles`); `"irls"` (`ifocei`/`ifoce`/`iagq`/`ilaplace`)
  reweights that by inner-optimization curvature. Bounded mu parameters
  are regression-updated with a clamped step (`muModelClampRetries`); a
  user-fixed ([`fix()`](https://rdrr.io/r/utils/fix.html)) mu theta is
  never updated.

- muRefCovAlg:

  When \`TRUE\` (default), algebraic expressions that can be
  mu-referenced are internally rewritten as mu-referenced covariates and
  restored after optimization. Mirrors
  `saemControl(muRefCovAlg=)`/`nlmeControl(muRefCovAlg=)`; for
  `foceiControl()` only takes effect when `muModel != "none"`. This
  includes the mu5/mu6/mu7 forms (\`(1 + clSex\*SEX)\`, \`(WT/70)^clWt\`
  and \`tcl\*exp(eta.cl)\`), see `saemControl(muRefCovAlg=)`.

- muModelTol:

  Convergence tolerance for the mu-referenced-FOCEI-family "re-optimize
  etas, then regress" cycle (`muModel != "none"`): repeats until the max
  mu-group theta change drops below this value or `muModelMaxCycles` is
  reached.

- muModelMaxCycles:

  Maximum number of "re-optimize etas, regress" cycles per outer
  iteration (see `muModel`, `muModelTol`).

- muModelClampRetries:

  Maximum number of active-set re-solve passes per group per regression
  update when a bounded mu-referenced parameter must be clamped to its
  bound (see `muModel`); on hitting the cap the current clamped-feasible
  solution is used.

- stateTrim:

  Trim state amounts/concentrations to this value.

- shi21maxOuter:

  The maximum number of steps for the optimization of the
  forward-difference step size. When not zero, use this instead of Gill
  differences.

- shi21maxInner:

  The maximum number of steps for the optimization of the individual
  Hessian matrices in the generalized likelihood problem. When 0,
  un-optimized finite differences are used.

- shi21maxInnerCov:

  The maximum number of steps for the optimization of the individual
  Hessian matrices in the generalized likelihood problem for the
  covariance step. When 0, un-optimized finite differences are used.

- shi21maxFD:

  The maximum number of steps for the optimization of the forward
  difference step size when using dosing events (lag time, modeled
  duration/rate and bioavailability)

- shi21hMax:

  Upper bound on the adaptive shi21 finite-difference step size for
  FOCEi gradients (both the inner eta and outer theta/covariate finite
  differences). The step-size search never probes a parameter by more
  than this on its estimation scale; a larger value lets the gradient of
  a flat, small-magnitude parameter (e.g. a covariate coefficient
  near 0) clear the ODE-solver noise floor, at the cost of risking a
  degenerate solve at the probe.

- shi21hMin:

  Lower bound on the adaptive shi21 finite-difference step size for
  FOCEi gradients. The floor is limited by the ODE solver tolerance
  (atol/rtol), not machine precision; below it the finite difference is
  dominated by solver noise.

- gillK:

  Max steps to determine the optimal forward/central difference step
  size per parameter (Gill 1983). \`0\` = no optimal step size
  determined.

- gillStep:

  When looking for the optimal forward difference step size, this is
  This is the step size to increase the initial estimate by. So each
  iteration the new step size = (prior step size)\*gillStep

- gillFtol:

  The gillFtol is the gradient error tolerance that is acceptable before
  issuing a warning/error about the gradient estimates.

- gillRtol:

  The relative tolerance used for Gill 1983 determination of optimal
  step size.

- gillKcov:

  Max steps to determine the optimal forward/central difference step
  size per parameter (Gill 1983) during the covariance step. \`0\` = no
  optimal step size determined.

- gillKcovLlik:

  Same as `gillK` but for the generalized focei log-likelihood method
  (Gill 1986).

- gillStepCovLlik:

  Same as above but during generalized focei log-likelihood

- gillStepCov:

  When looking for the optimal forward difference step size, this is
  This is the step size to increase the initial estimate by. So each
  iteration during the covariance step is equal to the new step size =
  (prior step size)\*gillStepCov

- gillFtolCov:

  The gillFtol is the gradient error tolerance that is acceptable before
  issuing a warning/error about the gradient estimates during the
  covariance step.

- gillFtolCovLlik:

  Same as above but applied during generalized log-likelihood
  estimation.

- rmatNorm:

  A parameter to normalize gradient step size by the parameter value
  during the calculation of the R matrix of the theta-only stage (see
  `covFull`)

- rmatNormLlik:

  A parameter to normalize gradient step size by the parameter value
  during the calculation of the R matrix if you are using generalized
  log-likelihood Hessian matrix.

- smatNorm:

  A parameter to normalize gradient step size by the parameter value
  during the calculation of the S matrix of the theta-only stage (see
  `covFull`)

- smatNormLlik:

  A parameter to normalize gradient step size by the parameter value
  during the calculation of the S matrix if you are using the
  generalized log-likelihood.

- covGillF:

  Use the Gill calculated optimal Forward difference step size for the
  instead of the central difference step size during the central
  difference gradient calculation of the theta-only stage (see
  `covFull`).

- optGillF:

  Use the Gill calculated optimal Forward difference step size for the
  instead of the central difference step size during the central
  differences for optimization.

- covSmall:

  Small number used to compare covariance estimates (sandwich vs R/S
  matrix) before rejecting one as too small to be the final covariance
  estimate.

- adjLik:

  When \`TRUE\`, adjusts the likelihood by the 2\*pi constant nlmixr2's
  objective function otherwise omits (to match NONMEM), more closely
  matching nlme/SAS likelihood approximations. The objective function
  itself always matches NONMEM regardless.

- gradTrim:

  The parameter to adjust the gradient to if the \|gradient\| is very
  large.

- maxOdeRecalc:

  Maximum number of times to reduce the ODE tolerances and try to
  resolve the system if there was a bad ODE solve.

- odeRecalcFactor:

  The ODE recalculation factor when ODE solving goes bad, this is the
  factor the rtol/atol is reduced

- gradCalcCentralSmall:

  A small number that represents the value where \|grad\| \<
  gradCalcCentralSmall where forward differences switch to central
  differences.

- gradCalcCentralLarge:

  A large number that represents the value where \|grad\| \>
  gradCalcCentralLarge where forward differences switch to central
  differences.

- etaNudge:

  When n1qn1 optimization of an ETA (starting at zero) misbehaves, reset
  the Hessian and nudge the ETA up by this value, then down if it still
  doesn't move. Defaults to \`qnorm(1-0.05/2)\*1/sqrt(3)\`. Falls back
  to `etaNudge2`, then to zero (stop optimizing) if unsuccessful.

- etaNudge2:

  This is the second eta nudge. By default it is
  qnorm(1-0.05/2)\*sqrt(3/5), which is the n=3 quadrature point
  (excluding zero) times by the 0.95% normal region

- etaRestart:

  Number of Omega draws the inner restart cascade tries once the
  \`etaNudge\`/\`etaNudge2\` restarts are spent and the ETA solve is
  still not converged. Every nudge sets EVERY ETA to the same constant,
  which explores poorly when the inner problem has more than one basin;
  a draw from Omega is a starting point from the distribution the ETAs
  actually come from. The draws are taken once per fit, seeded from
  \`seed\` (so the objective stays a function of theta alone and the fit
  stays reproducible), and are only read after an inner solve has
  already failed – a fit whose inner solves converge never pays for
  them. Use 0 to disable.

  This applies to \`innerOpt="trust"\` (the default for a normal
  endpoint), which reports a convergence verdict per solve. \`n1qn1\`
  reports none, so its own restart cascade is unchanged.

- finalEtaTol:

  When the final objective is more than this above the lowest objective
  the outer optimizer evaluated, the final ETAs are re-solved from that
  evaluation's ETAs, keeping per subject whichever start gives the lower
  objective. Warm-started ETAs can fall into a secondary mode during the
  search and stay there. Only applies with a warm start (\`mceta \<
  0\`). Use \`Inf\` to disable.

- aboveStartTol:

  Warn (in \`\$runInfo\`) when the final objective is above the
  objective at the initial estimates by more than this fraction of its
  magnitude (at least 0.1 objective units). Use \`NA\` or \`Inf\` to
  disable.

- etaPriorWeight:

  Weight on the random-effect prior of the individual (inner) objective:
  a positive scalar, or one value per eta (named by eta, or in omega
  diagonal order). The prior becomes \`eta' W Omega^-1 W eta\` with \`W
  = diag(sqrt(etaPriorWeight))\`: a scalar multiplies the prior term,
  and the precision between two etas is scaled by \`sqrt(w_i \* w_j)\`.
  Values below 1 loosen the prior and values above 1 tighten it; \`1\`
  (default) leaves the fit unchanged. Only for fits without outer
  iterations (\`est = "posthoc"\`); the reported objective is then not a
  marginal likelihood.

- stopFile:

  Path of a file that, once created, stops the estimation gracefully:
  the run ends at its current state (for FOCEi, the lowest objective
  evaluated so far), removes the file, notes the stop in \`\$runInfo\`
  and returns the fit. \`NULL\` (default) does not poll.

- maxTime:

  Wall-clock limit in seconds, counted from the start of the estimation.
  Once it is reached the optimization ends as for \`stopFile\` and the
  fit is finalized from its current state; the covariance step and
  tables are not limited. \`NULL\` (default) sets no limit.

- shrinkEtaWarn:

  Warn (in \`\$runInfo\`) when an eta's SD shrinkage is at or above this
  percentage. Use \`NA\` or \`Inf\` to disable.

- odeSettleCheck:

  When \`TRUE\`, an ODE model's ETAs and objective are re-solved at the
  final estimates with every ODE tolerance 10x tighter, and
  \`\$runInfo\` notes an objective that moves by more than
  \`odeSettleTol\` or is not finite. The tighter objective is kept as
  \`fit\$odeSettleObjf\`. Skipped for models without ODEs (e.g.
  \`linCmt()\`), fits with \`maxOuterIterations = 0\` and a non-finite
  fit objective.

- odeSettleTol:

  The objective change that \`odeSettleCheck\` reports.

- collapseProbe:

  When \`TRUE\`, an omega flagged by \`omegaCollapseWarn\` is raised
  back to its initial estimate and the problem re-fit from there; the
  fit with the lower objective is kept.

- ebeCheck:

  When \`TRUE\`, each subject's final EBE is probed at \`+/-
  ebeCheckStep\` Omega standard deviations along every eta, and
  \`\$runInfo\` notes subjects where a probe lowers the individual
  objective (-2LL) by more than \`ebeCheckTol\`, as at a kink in the
  prediction. The per-subject results are kept as
  \`fit\$ebeStationarity\`.

- ebeCheckStep:

  The probe step of \`ebeCheck\`, in Omega standard deviations.

- ebeCheckTol:

  The individual objective decrease that \`ebeCheck\` reports.

- ebeRestart:

  When \`TRUE\` (implies \`ebeCheck\`), each flagged subject's EBE moves
  to a compass-search minimum of its individual objective started from
  its best probe point. The final objective is taken at those EBEs, so
  it can rise or fall; the thetas are not re-estimated. The covariance
  step still re-optimizes the ETAs from there.

- nRetries:

  If FOCEi doesn't fit with the current parameter estimates, randomly
  sample new parameter estimates and restart the problem. This is
  similar to 'PsN' resampling.

- seed:

  Integer seed (default \`42\`) used to make a FOCEi fit reproducible
  and self-contained. The fit (including the \`mceta\` Monte-Carlo
  initial-ETA draws, which pull from rxode2's threefry engine) runs
  inside \[rxode2::rxWithSeed()\], so it neither depends on the ambient
  RNG state nor advances/leaks it – repeated fits in the same session,
  and fits following other estimation methods, give identical results.

- resetThetaCheckPer:

  represents objective function % percentage below which resetThetaP is
  checked.

- etaMat:

  Initial (or final) ETA estimates; can also be a prior fit, whose final
  ETAs are then used as initial values. By default, uses the last fit's
  ETAs if supplied, else all ETAs start at zero (\`NULL\`). \`NA\`
  disables reuse from a prior fit.

- repeatGillMax:

  If the tolerances were reduced when calculating the initial Gill
  differences, the Gill difference is repeated up to a maximum number of
  times defined by this parameter.

- stickyRecalcN:

  The number of bad ODE solves before reducing the atol/rtol for the
  rest of the problem.

- outerMaxOdeRecalc:

  Maximum number of times to reduce the ODE tolerances for a single
  subject and retry when the analytic outer (augmented sensitivity)
  solve fails. Tracked separately from \`maxOdeRecalc\`, which governs
  the inner problem. A subject that solves after loosening still
  contributes an analytic gradient instead of dropping the whole
  gradient to finite differences.

- outerOdeRecalcFactor:

  The factor the atol/rtol is loosened by on each analytic outer retry;
  the outer counterpart of \`odeRecalcFactor\`.

- outerStickyRecalcN:

  The number of bad analytic outer solves for a subject before its
  loosened tolerance is kept for the rest of the problem; the outer
  counterpart of \`stickyRecalcN\`.

- indTolRelax:

  When \`TRUE\` (default), only subjects whose ODE solve produced
  NaN/Inf have their tolerances relaxed, and the relaxed tolerance
  persists across optimizer calls (sticky). When \`FALSE\`, all subjects
  have their tolerances relaxed on each retry and tolerances are reset
  afterward.

- gradProgressOfvTime:

  This is the time for a single objective function evaluation (in
  seconds) to start progress bars on gradient evaluations

- addProp:

  Type of additive-plus-proportional error: \`"combined1"\`, where
  standard deviations add: \$\$y = f + (a + b\times f^c) \times
  \varepsilon\$\$; or \`"combined2"\`, where variances add: \$\$y = f +
  \sqrt{a^2 + b^2\times f^{2\times c}} \times \varepsilon\$\$. Here y =
  observed, f = predicted, a = additive sd, b = proportional/power sd, c
  = power exponent (1 in the proportional case).

- propZero:

  How a residual error that scales the prediction treats a prediction of
  exactly 0. \`"focei"\` (default) uses the prediction as is: a residual
  variance of 0 is taken as 1 and a tiny one is floored, as the FOCEi
  likelihood always has, for every endpoint and estimation method.
  \`"legacy"\` keeps each method's earlier handling (for example a
  \`dnorm()\` endpoint's unguarded variance, or rxode2ll's
  \`llikNorm()\` in the nlm family).

- badSolveObjfAdj:

  The objective function adjustment when the ODE system cannot be
  solved. It is based on each individual bad solve.

- compress:

  Should the object have compressed items

- rxControl:

  \`rxode2\` ODE solving options during fitting, created with
  \`rxControl()\`. The solver's adaptive steps set the objective's noise
  floor, which grows with \`rtol\` and the number of observations. For a
  non-stiff model, \`rxControl(method = "dop853")\` gives a much
  smoother objective than the default \`"liblsoda"\` at the same
  \`rtol\`.

- sigdigTable:

  Significant digits in the final output table. If not specified
  (\`NULL\`), it defaults to \`sigdig\`.

- fallbackFD:

  Fallback to the finite differences if the sensitivity equations do not
  solve.

- smatPer:

  Percentage of failed per-individual parameter gradients (replaced with
  the overall parameter gradient) out of the total (\`ntheta\*nsub\`)
  above which the S matrix is considered bad.

- sdLowerFact:

  Factor multiplying the estimate when the lower bound is zero for a
  standard-deviation error parameter (add.sd, prop.sd, etc); e.g.
  estimate 0.15 with lower bound 0 assumes a lower bound of 0.00015.
  \`0\` disables this.

- zeroGradFirstReset:

  When \`TRUE\` (default), reset a zero first gradient to
  \`sqrt(.Machine\$double.eps)\` instead of erroring; \`FALSE\` errors;
  \`NA\` ignores it only on the last reset attempt.

- zeroGradRunReset:

  When \`TRUE\` (default), reset a zero gradient encountered mid-run to
  \`sqrt(.Machine\$double.eps)\` instead of erroring.

- zeroGradBobyqa:

  When \`TRUE\` (default), a zero-gradient reset switches to the
  gradient-free bobyqa method; \`NA\` only does so for the first zero
  gradient.

- freezeFlatTheta:

  When \`TRUE\`, the outer gradient is evaluated once before optimizing;
  a theta with \`\|g\| \<= 1e-8\` and \`\|g\| \<= 1e-6\*max\|g\|\` is
  warned about and fixed at its initial value. Nothing is fixed when the
  whole gradient is flat. Default \`FALSE\`.

- mceta:

  Monte Carlo sampling for the best initial ETA estimate (based on
  \`omega\`): \`-2\` (default) uses the Almquist (2015) Eq-48
  extrapolation \`eta^0 = eta\* + (d eta\*/d theta)(theta_new -
  theta_old)\` when the analytic gradient supplies \`d eta\*/d theta\`
  (\`fast = TRUE\`), accepting the extrapolated eta only when it is
  within the standardized-eta reset bound (else keeping the last eta, or
  resetting to 0 when that is also out of bound); \`-1\` jumps between
  the extrapolated eta and eta=0, keeping the better; both \`-2\` and
  \`-1\` fall back to keeping the last eta when no analytic \`d eta\*/d
  theta\` is available (\`fast = FALSE\`). \`0\` uses eta=0 for each
  inner optimization, as NONMEM does; the default \`-2\` differs from
  NONMEM here, since it starts from the last (or extrapolated) eta
  rather than eta=0. For \`n\>0\`, eta=0 and n-1 etas sampled from omega
  are each evaluated and the best (by inner objective) starts the inner
  optimization. A start that is lowest before optimization need not
  reach the lowest optimum, so a subject can converge to a worse local
  optimum than eta=0 would have reached and the objective can end above
  that of \`mceta = 0\`; \`mcetaOpt = TRUE\` avoids this. The carried
  last eta is deliberately not one of the \`n\>0\` candidates – it is
  the previous iteration's converged conditional mode, so it would win
  for every subject and \`n\>0\` would reduce to the keep-last behavior
  of \`-1\`/\`-2\`. The search is skipped while the outer gradient is
  being differenced, where the eta is pinned to the central evaluation's
  mode.

- mcetaOpt:

  When \`TRUE\` and \`mceta \>= 1\`, the inner problem is solved from
  every sampled eta and then from eta=0, and the lowest converged
  optimum is kept (compared on the marginal objective the fit reports),
  so the objective never ends above that of \`mceta = 0\`. It costs one
  inner optimization per start instead of one per subject, so it is off
  by default; \`FALSE\` optimizes only the best starting point.

- mcetaTrace:

  When \`TRUE\` and \`mceta \>= 1\`, each printed outer iteration is
  followed by a line summarizing the \`mceta\` multistart since the last
  print (starts at eta=0 and at draws, draws that won, marginal
  re-rankings) and its cumulative inner-solve time. The same counts are
  always kept in \`fit\$mcetaInfo\`.

- warm:

  Seeding of the n1qn1 inner-optimization Hessian: \`"calc"\` (default)
  warm-starts each inner problem with the eta Hessian calculated at the
  starting eta and the current theta; since theta moves between outer
  evaluations it is always recalculated, never reused from an earlier
  round. \`"save"\` restarts from the curvature n1qn1 built during the
  subject's previous inner solve. \`"none"\` lets n1qn1 initialize its
  own diagonal Hessian. Ignored by \`innerOpt = "trust"\`, which always
  supplies its own exact Hessian.

- nAGQ:

  Number of Gauss-Hermite adaptive quadrature points. \`0\` disables
  AGQ; \`1\` is equivalent to Laplace. Cost grows quickly with ETAs:
  once the EBE is found, expect \`nAGQ^neta\` (even \`nAGQ\`) or
  \`(nAGQ^neta)-1\` (odd \`nAGQ\`) additional evaluations per subject.

- agqLow:

  The lower bound for adaptive quadrature log-likelihood. By default
  this is -Inf; in the original nlmixr's gnlmm it was -700.

- agqHi:

  The upper bound for adaptive quadrature log-likelihood. By default
  this is Inf; in the original nlmixr's gnlmm was 400.

- agqRule:

  Quadrature rule used when \`nAGQ \> 1\`: \`"hermite"\` (adaptive
  Gauss-Hermite, \`nAGQ\` nodes per eta), \`"legendre"\`
  (Gauss-Legendre, \`nAGQ\` nodes per eta over \`agqNsd\` conditional
  standard deviations) or \`"stieltjes"\` (radial shells set by
  \`agqGrid\`; \`nAGQ\` is then only the switch). Every rule is centred
  on the EBE and scaled by the eta Hessian, so all are exact when the
  model is linear in the etas with an eta-independent residual variance.

- agqNsd:

  Half-width, in conditional standard deviations, of the
  \`agqRule="legendre"\` integration box.

- agqGrid:

  The \`agqRule="stieltjes"\` grid \`c(nr, ns, r0, r1)\`, as in NONMEM's
  \`GRID=\`: \`nr\` equal shells over the radial probability interval
  \`\[r0, r1\]\` plus a central region \`\[0, r0\]\` and, unless \`r1 \>
  0.9999\`, a tail region; \`ns\` directions per quadrant of each pair
  of etas. The default \`ns = 2\` differs from NONMEM's
  \`GRID=(3,1,.6,.9)\`: one direction per quadrant is too sparse for a
  grid that does not follow the EBE.

- agqCenter:

  Where the quadrature grid sits. \`"mode"\` (default) re-centres it on
  each subject's EBE and eta Hessian at every evaluation. \`"start"\`
  centres it on the EBE and Hessian at the first evaluation of the run
  (again after a theta-reset restart) and then keeps it fixed, so the
  objective no longer moves with the conditional etas (the integrating
  stage of NONMEM's \`STIELTJES\`). \`"prior"\` uses one grid on \`N(0,
  Omega)\` for every subject, which needs a fine grid when the data are
  informative. Only \`"mode"\` has an analytic gradient and covariance.

- agqCheck:

  When \`TRUE\`, an \`est="agq"\` fit's objective is re-evaluated at the
  final estimates with \`nAGQ\` and \`nAGQ + 2\` nodes per eta, without
  re-optimizing, and \`\$runInfo\` notes a change larger than
  \`agqCheckTol\`. The result is kept as \`fit\$agqCheck\` and the
  per-subject contributions as \`fit\$agqCheckInd\`. Skipped (with a
  note) for \`agqRule="stieltjes"\` and when the finer grid has more
  than 1e4 nodes, and skipped for fits with \`maxOuterIterations = 0\`.

- agqCheckTol:

  The objective change that \`agqCheck\` reports.

- agqRefine:

  When \`TRUE\` (implies \`agqCheck = TRUE\`), a single-eta
  \`est="agq"\` fit whose objective moves by more than \`agqCheckTol\`
  is re-fit from its estimates with \`nAGQ + 2\`, repeated until the
  check passes or \`nAGQ\` would exceed \`agqRefineMax\`. Each step is
  noted in \`\$runInfo\`.

- agqRefineMax:

  The largest \`nAGQ\` that \`agqRefine\` re-fits with.

- sensMethod:

  Method used to compute the ODE parameter sensitivities. \`"forward"\`
  uses the classic variational (forward) sensitivity ODEs; \`"default"\`
  is the same thing.

- linCmtSensCarry:

  \`"auto"\` (default) substitutes the exact sensitivity-carry gradient
  for a \`linCmt()\` parameter driven by both an eta and a time-varying
  covariate (needs an rxode2 with the carry sentinels; silently keeps
  the standard gradient otherwise). A model needing more carry columns
  than rxode2 has is solved as ODEs. \`"none"\` always keeps the
  standard gradient.

- zeroTheta:

  Positive magnitude (default \`0.001\`) used to move a population
  parameter (\`theta\`) whose initial estimate is exactly \`0\` off
  zero: to \`+zeroTheta\` when it is within the parameter's bounds,
  otherwise \`-zeroTheta\`; if neither is within the bounds an error is
  raised. The move is not used as the parameter's scale: a linear theta
  that starts at \`0\` is scaled by a typical magnitude instead,
  \`1/sd()\` of the covariate it multiplies (e.g. \`theta\*WT\`) or 1.
  Fixed parameters (including those fixed at \`0\`) are left untouched.

- zeroThetaStep:

  Largest one-step (Newton) move, in typical magnitudes, from the start
  of a theta that began at \`0\` (default \`100\`). Before the outer
  optimization starts, the objective is evaluated on either side of the
  start and the start moves to the one-step estimate \`-g/H\` when that
  lowers the objective. \`0\` disables it.

- boundedTransform:

  When \`TRUE\` (default), bounded parameters are transformed for
  unbounded optimization methods and back-transformed for final
  estimates. \`FALSE\` optimizes on the original scale with bounds
  passed to the optimizer. \`NA\` transforms for optimization but skips
  the final back-transform.

- omegaCollapseWarn:

  Warn (in \`\$runInfo\`) when a free diagonal omega ends below this
  fraction of its initial estimate, or at its \`diagOmegaBoundLower\` or
  \`diagOmegaBoundUpper\` bound. Use \`NA\` or \`0\` to disable.

- thetaBoundWarn:

  Warn (in \`\$runInfo\`) when an estimated theta ends within this
  tolerance of a finite \`lower\`/\`upper\` bound, relative to the bound
  range (or, for a one-sided bound, to the larger of the bound's size
  and the initial estimate's distance from it). Use \`NA\` or \`0\` to
  disable.

- zeroGradWarn:

  When \`TRUE\` (default), warn (in \`\$runInfo\`) when an estimated
  theta's last recorded outer gradient is exactly zero. Only
  gradient-based outer optimizers record a gradient; FOCEi's
  finite-difference gradient resets a zero instead of ending on it.

- sigmaSkip:

  When \`TRUE\` (default), the analytic (\`fast = TRUE\`) gradient and
  covariance skip the zero prediction sensitivities of the
  residual-error parameters; \`FALSE\` builds them anyway.

- muRefExt:

  When \`TRUE\` (default), the analytic (\`fast = TRUE\`) gradient and
  covariance reuse the eta sensitivities for structural thetas acting
  only through an eta-carrying parameter (extended mu-referencing);
  \`FALSE\` integrates their own sensitivity equations.

- atolCheck:

  When \`TRUE\` (default), warn before estimating an ODE model when an
  uncensored observation is within \`1e3 \* atol\` of zero.

- adjointGrad:

  When \`TRUE\`, the analytic gradient of FOCE/FOCEI is formed with
  rxode2's discrete adjoint instead of forward sensitivities in the
  structural parameters (\`fast = TRUE\` and \`etaPolish = "none"\`
  unless given; the default outer optimizer is then \`"nlminb"\`; \`est
  = "afoceif"\` is \`est = "focei"\` with this on, where a \`fast\` or
  \`etaPolish\` equal to its default also takes the adjoint default).
  The model is solved once by liblsoda for the states and their
  random-effect sensitivities with the steps recorded; one backward
  sweep over exactly those steps (the reversal of the solver's own
  steps) gives the exact inner Hessian, the log-determinant derivative
  and the gradient of the structural parameters that have no random
  effect (mu-referenced parameters and covariate coefficients need
  none). The gradient is the forward one up to the solver tolerance; it
  pays off for models with about five or more states and several
  structural parameters without a random effect. A fit the route does
  not cover (another solver, an eta in a bioavailability or lag of a
  steady-state, rate-infusion or mixed bolus/infusion record, \`SS =
  2\`, a lag time with steady-state or \`ADDL\` doses, a modeled rate or
  duration with steady-state doses or an eta, replace/multiply records,
  \`linCmt()\`, \`delay()\`, an \`mtime()\` or time switch that moves
  with a parameter, a lag, rate or duration reading time, AGQ or
  \`ll()\` endpoints, an analytic outer Hessian, an estimated
  boxCox/yeoJohnson lambda with \`LIMIT\` (M2/M4) data, an \`etaPolish\`
  other than \`"none"\`, ...) says so once and keeps the forward
  gradient. A fixed \`mtime()\` (from constants or subject-constant
  covariates) is covered; one that moves would need the time-jump term
  of the switch in the backward sweep, which rxode2's adjoint does not
  have. A subject rxode2 declines at run time is said once and takes the
  per-subject finite difference of a failed subject while the others
  keep the adjoint gradient (the fit starts again on the forward
  gradient when more than a quarter of the subjects are declined). A
  subject whose reversal passes through steps past the stability limit
  of their formula is verified by rxode2's per-subject check (the
  reversed \`d x / d eta\` against the forward tangents of the same
  solve); one that fails it is solved again by the same solver at 10,
  100, ... up to 100000 times tighter tolerance, and only one that still
  fails takes the finite difference. The tolerance a subject needed is
  where its later gradients start.
  `options(nlmixr2est.adjointCheck = FALSE)` leaves such subjects
  declined. With \`est = "laplace"\` or an \`ll()\` endpoint the exact
  Laplace gradient is formed the same way: the log-density is the model
  output, the adjoint model carries one contracted second-order state
  per state (weighted by the inverse of the inner Hessian the objective
  computed), and one solve and one sweep give the log-determinant
  derivative and the gradient of every structural parameter. The
  per-subject reversal check, the tolerance ladder and the per-subject
  finite difference above are the same there. Censored observations of a
  Gaussian, \`t\` or \`cauchy\` endpoint (transformed or not) are
  covered, and those of other \`ll()\` endpoints keep their own density,
  as in the objective. Censored \`t\` endpoints with an estimated
  \`nu\`, an eta in a modeled bioavailability or lag, steady-state doses
  the engine does not cross and \`linCmt()\` keep the forward gradient
  there. An eta in a modeled duration is covered without steady-state
  doses, and a modeled rate is covered when rxode2 forms its
  second-order jump. The objective is evaluated with the first-order
  mode correction (the Lagrangian at the computed mode, half the
  multiplier times the inner score is added: the log-determinant's
  first-order error in the inner mode is cancelled with the multiplier
  of the last gradient call; `options(nlmixr2est.objLagrangian = FALSE)`
  turns it off).

## Value

The control object that changes the options for the FOCEi family of
estimation methods

## Details

Custom outer optimizers receive `control$hessian(par, relStep=1e-3)`. It
settles the requested point and assembles the reported objective's
Hessian in the existing C++ sensitivity pool. Third-order terms are
obtained by differencing second-order sensitivities in ETA directions.
The result uses optimizer coordinates and objective scaling and retains
negative curvature. This requires `fast=TRUE`. M2/M3/M4 censoring uses
the analytical-SE `censOption="gauss"` convention. Censored `"laplace"`
curvature, priors, clipped AGQ and estimated transformations are
unsupported. Unsuccessful inner solves and an active variance floor also
make curvature unavailable.

Uses R's L-BFGS-B ([`optim`](https://rdrr.io/r/stats/optim.html)) for
the outer problem and BFGS
[`n1qn1`](https://nlmixr2.github.io/n1qn1c/reference/n1qn1.html)
(restoring the prior individual Hessian) for the inner problem, which is
left unscaled since eta estimates start near zero. The covariance step
is performed on the unscaled problem, so its condition number may differ
from the scaled problem's.

## References

Gill, P.E., Murray, W., Saunders, M.A., & Wright, M.H. (1983). Computing
Forward-Difference Intervals for Numerical Optimization. Siam Journal on
Scientific and Statistical Computing, 4, 310-321.

Shi, H.M., Xie, Y., Xuan, M.Q., & Nocedal, J. (2021). Adaptive
Finite-Difference Interval Estimation for Noisy Derivative-Free
Optimization.

## See also

[`optim`](https://rdrr.io/r/stats/optim.html)

[`n1qn1`](https://nlmixr2.github.io/n1qn1c/reference/n1qn1.html)

[`rxSolve`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)

Other Estimation control:
[`nlmixr2NlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md),
[`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)

## Author

Matthew L. Fidler
