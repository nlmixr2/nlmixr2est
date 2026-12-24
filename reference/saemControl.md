# Control Options for SAEM

Control Options for SAEM

## Usage

``` r
saemControl(
  seed = 99,
  nBurn = 200,
  nEm = 300,
  emStepExp = 1,
  nBurnMin = 150L,
  nBurnMax = 500L,
  autoStop = FALSE,
  stopWindow = 50L,
  stopConsecutive = 4L,
  stopRtol = 0.001,
  stopAtol = 1e-04,
  saCovAutoStop = TRUE,
  plateauStop = FALSE,
  plateauWindow = 50L,
  plateauTol = 0.001,
  plateauMinFrac = 0.5,
  stopFile = NULL,
  maxTime = NULL,
  nmc = "auto",
  nu = c(2, 2, 2),
  nuFirst = 20L,
  nu1B = 0L,
  nb1B = 10L,
  kappa1B = 1,
  rmcmc = 0.5,
  rwProposal = c("diag", "omega"),
  mcmcAcceptWarn = c(0.05, 0.8),
  print = 1L,
  trace = 0,
  covMethod = c("sa", "analytic", "linFim", "fim", "r,s", "r", "s", "imp", ""),
  covMethodDeferred = NA_character_,
  covFallback = list(sa = c("linFim", "Ha"), fim = c("linFim", "Ha"), analytic =
    c("linFim", "Ha"), linFim = "Ha"),
  covFull = TRUE,
  covNewtonWarn = 1,
  nSaCov = 500L,
  nmcCov = 0L,
  calcTables = TRUE,
  logLik = FALSE,
  nnodesGq = 3,
  nsdGq = 1.6,
  optExpression = TRUE,
  literalFix = FALSE,
  fixedNoEta = c("hold", "converge"),
  adjObf = TRUE,
  sumProd = FALSE,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  tol = NULL,
  itmax = 30,
  type = c("newuoa", "nelder-mead"),
  powRange = 10,
  lambdaRange = 3,
  odeRecalcFactor = 10^(0.5),
  maxOdeRecalc = 5L,
  indTolRelax = TRUE,
  perSa = 0.75,
  perNoCor = 0.75,
  perFixOmega = 0.1,
  perFixResid = 0.1,
  compress = TRUE,
  rxControl = NULL,
  sigdig = NULL,
  sigdigTable = NULL,
  shrinkEtaWarn = 30,
  ci = 0.95,
  muRefCov = TRUE,
  muRefCovAlg = TRUE,
  handleUninformativeEtas = TRUE,
  revisitUninformativeEtas = FALSE,
  iovXform = c("sd", "var", "logsd", "logvar"),
  iovMethod = c("twoLevel", "collapsed", "theta"),
  boundedTransform = TRUE,
  atolCheck = TRUE,
  eventSens = c("jump", "fd"),
  mixProbMethod = c("regress", "regularized", "annealed"),
  mixProbStepExp = 1,
  mixProbPriorN = 20,
  mixSampleMethod = c("parallel", "msaem"),
  nonMuTheta = c("regress", "eta"),
  nonMuThetaOpt = c("newton", "nelderMead", "newuoa", "optimize"),
  nonMuThetaSweeps = 2L,
  nonMuThetaMaxEval = 20L,
  nonMuThetaTol = 1e-04,
  nonMuThetaStart = c("all", "half"),
  nonMuThetaEvery = 1L,
  muNonCentered = FALSE,
  omegaNonCentered = FALSE,
  nonCenteredPhase = c("all", "burnin"),
  phi1ThetaMaxEval = 50L,
  phi1ThetaEvery = 1L,
  phi1Hessian = FALSE,
  residWarmStart = TRUE,
  censOption = c("gauss", "laplace"),
  ebe = c("mode", "saem"),
  ebeMaxEval = 200L,
  ebeTol = NULL,
  burnRtol = NA,
  etaMat = NULL,
  ...,
  covImpNIter = 1L,
  covImpIsample = 300L,
  covImpSeed = 42L,
  covImpCrossLegs = 2L,
  corWarn = 0.95,
  thetaBoundWarn = 1e-04,
  condWarn = 1000,
  nmcEm = NULL,
  priorMethod = c("auto", "general", "nwpri", "tnpri", "none")
)
```

## Arguments

- seed:

  Random Seed for SAEM step. (Needs to be set for reproducibility.) By
  default this is 99.

- nBurn:

  Number of iterations in the first phase, ie the MCMC/Stochastic
  Approximation steps. This is equivalent to Monolix's `K_0` or `K_b`.
  `"auto"` ends the burn-in once no parameter still trends (see
  `nBurnMin`).

- nEm:

  Number of iterations in the Expectation-Maximization (EM) Step. This
  is equivalent to Monolix's `K_1`.

- emStepExp:

  Step-size exponent of the EM phase: the k-th EM iteration moves the
  parameters by `1/(k + 1)^emStepExp` of the way to their new estimate
  (`1/k^emStepExp` when `nBurn = 0`); the burn-in always takes the full
  step. Default 1; Monolix uses 0.7, which decays more slowly. Must be
  in (0.5, 1\] for the stochastic approximation to converge.

- nBurnMin, nBurnMax:

  With `nBurn = "auto"`, the shortest and longest burn-in. From
  `nBurnMin` on, the burn-in ends at the first iteration where no theta,
  log omega variance, omega correlation or log residual scale trends
  over the last 100 iterations (a slope t-test on 5 batch means,
  two-sided 5%). A burn-in that reaches `nBurnMax` names the parameters
  still trending in `$runInfo`; the burn-in length used is noted there
  too. The phases set as a fraction of the burn-in (`perSa`, `perNoCor`,
  `perFixOmega`, `perFixResid`) are fractions of `nBurnMin`.

- autoStop:

  Boolean (default \`FALSE\`); stop the EM phase early once the
  parameter trajectory is stationary. The window only sees EM iterations
  (after \`nBurn\`; when the non-mu thetas are sampled, as with
  \`nonMuTheta = "eta"\` or \`nonMuThetaStart = "half"\`, also after
  their variance annealing starts at half of \`nBurn + nEm\`), so
  \`nEm\` becomes a maximum. A \`covMethod="sa"\` covariance phase still
  runs at the stopped estimate. The stop is recorded in
  \`fit\$saemAutoStop\`.

- stopWindow:

  Number of recent EM iterates \`autoStop\` compares; the older half
  mean is compared with the newer half mean.

- stopConsecutive:

  Number of consecutive stationary windows needed to stop.

- stopRtol, stopAtol:

  Relative and absolute drift tolerances. A parameter is stationary when
  its half-mean drift is at most \`max(stopAtol, stopRtol \* max(1,
  \|older mean\|), 2 \* mcse)\`, where \`mcse\` is the Monte-Carlo
  standard error of the drift estimated from the window.

- saCovAutoStop:

  Boolean (default \`TRUE\`); stop the \`covMethod="sa"\` covariance
  phase early once the diagonal of its running Fisher information passes
  the same window test (\`stopWindow\`, \`stopConsecutive\`,
  \`stopRtol\`, \`stopAtol\`), so \`nSaCov\` becomes a maximum. The stop
  is recorded in \`fit\$saemSaCovStop\`.

- plateauStop:

  When `TRUE`, end the EM phase early once every estimated theta, omega
  and residual parameter has plateaued; the fit's run information notes
  the stop iteration. Default `FALSE`.

- plateauWindow:

  Number of EM iterations the plateau must span.

- plateauTol:

  Largest relative change (range over the window divided by the
  parameter's magnitude) allowed for every parameter at a plateau.
  Thetas below 1 in magnitude use the absolute change.

- plateauMinFrac:

  Fraction of the `nEm` iterations that always run before a plateau can
  stop the EM phase.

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

- nmc:

  Number of Markov Chains. The default `"auto"` uses 3 chains for 25
  subjects or fewer, sparse sampling (see
  [`rxode2::rxSparseRich()`](https://nlmixr2.github.io/rxode2/reference/rxSparseRich.html);
  the sparsest endpoint decides), a `mix()` model or residual parameters
  sampled through temporary etas, 1 for 50 or more richly sampled
  subjects, and 2 otherwise. `"monolix"` uses Monolix's automatic rule,
  `ceiling(50 / N)` chains for `N` subjects. A number fixes the chain
  count. More chains make the MC integration more accurate at the cost
  of more computation. In Monolix this is equivalent to `L`.

- nu:

  This is a vector of 3 integers. They represent the numbers of
  transitions of the three different kernels used in the
  Hasting-Metropolis algorithm. The default value is `c(2,2,2)`,
  representing 40 for each transition initially (each value is
  multiplied by \`nuFirst\`). When unset, a residual error model that
  depends on an eta uses `c(4,4,4)`, since its chains mix more slowly.

  The first value represents the initial number of multi-variate Gibbs
  samples are taken from a normal distribution.

  The second value represents the number of uni-variate, or multi-
  dimensional random walk Gibbs samples are taken.

  The third value represents the number of bootstrap/reshuffling or
  uni-dimensional random samples are taken.

- nuFirst:

  Multiplier of every kernel's transitions (\`nu\`) in the first
  iteration only, between 1 and 1000; default \`20\`. Lowering it
  shortens the first iteration, which costs about \`nuFirst\` ordinary
  ones.

- nu1B:

  Sweeps per iteration of NONMEM's proposal kernel mode 1B
  (\`ISAMPLE_M1B\`), run after the first kernel: independence proposals
  from each subject's running conditional mean and covariance of its
  random effects. \`0\` (default) turns it off.

- nb1B:

  Iteration at which \`nu1B\` starts, once the subjects' moments have
  accumulated (NONMEM starts after the 10th iteration).

- kappa1B:

  Power of the gain \`n^-kappa1B\` that accumulates the mode 1B moments
  (NONMEM's \`IKAPPA\`); \`1\` is a simple average over iterations.

- rmcmc:

  Scale of the random-walk proposals (kernels 2 and 3) relative to the
  current between-subject SD. Smaller values raise the MCMC acceptance
  rate (see \`\$mcmcAccept\`); larger values lower it.

- rwProposal:

  Shape of the joint random-walk proposal (kernel 2): \`"diag"\`
  (default) scales each coordinate by \`rmcmc\` times its
  between-subject SD; \`"omega"\` uses \`rmcmc^2\` times the full omega
  block, so correlated random effects move together.

- mcmcAcceptWarn:

  Acceptance-rate range \`c(low, high)\`; when the mean acceptance of
  the random-walk kernels over the last 100 post-burn-in iterations
  falls outside it, the fit notes it in \`\$runInfo\`. \`NULL\` or
  \`NA\` turns the note off.

- print:

  Either a scalar print-frequency (\`0\` = suppress, \`1\` (default) =
  every evaluation, \`N\` = every Nth), OR a pre-built
  \[iterPrintControl()\] object. Equivalent to \`iterPrintControl(every
  = print, ncol = printNcol, useColor = useColor)\`.

- trace:

  An integer indicating if you want to trace(1) the SAEM algorithm
  process. Useful for debugging, but not for typical fitting.

- covMethod:

  Method for calculating covariance. In this discussion, R is the
  Hessian matrix of the objective function. The S matrix is the sum of
  each individual's gradient cross-product (evaluated at the individual
  empirical Bayes estimates).

  "`sa`" (default) Use the stochastic-approximation Fisher Information
  Matrix. After estimation, a dedicated covariance phase (`nSaCov`
  iterations) holds the parameters at the converged estimate and keeps
  resimulating the individual parameters, Monte-Carlo averaging the
  Louis observed-information integrand into a converged FIM decoupled
  from the cooling schedule (the approach used by Monolix; Kuhn &
  Lavielle 2005). Always includes every estimated population parameter
  (theta, the `Omega` diagonal variances, and residual).

  "`analytic`" Compute the FOCEI analytic observed-information
  covariance at the converged SAEM estimates. When the model is out of
  analytic-covariance scope (e.g. `linCmt()`, a non-normal likelihood,
  or a non-SD IOV parameterization) or the result is not positive
  definite, it falls back to the linearized Fisher information
  (`linFim`) with a message.

  "`linFim`" Use the Linearized Fisher Information Matrix to calculate
  the covariance.

  "`fim`" Use the Fisher Information Matrix accumulated during SAEM
  estimation to calculate the covariance. Like `sa` it inverts the
  observed information to a full theta + `Omega` diagonal + residual
  covariance, but uses the (noisier) estimation-phase matrix rather than
  a dedicated cov phase.

  For both `fim` and `sa` the simulation-based Fisher information covers
  the structural theta, the `Omega` diagonal variances, and additive
  residual error. Off-diagonal `Omega` covariances and
  proportional/combined residual error are not estimated reliably by the
  simulation FIM (the complete-data correction is unstable when
  between-subject variability dominates the residual), so those
  variance-block standard errors are spliced in from the linearized FIM
  (`linFim`).

  Neither is used for a general log-likelihood endpoint (`ll()`), which
  has no residual error to anchor the complete-data correction; such a
  model goes straight to `linFim` with a message. This includes a
  residual error with modeled components
  (`a <- add.sd*exp(eta.sd); cp ~ add(a)`), which saem fits as
  `cp ~ add(a) + dnorm()`.

  "`r,s`", "`r`" and "`s`" compute no R or S matrix in `saem`: all three
  invert the structural-theta block of the estimation-phase information
  matrix (`fit$saem$Ha`, the matrix `fim` inverts in full). The result
  covers the estimated mu-referenced thetas only, conditional on the
  `Omega` and residual parameters; a theta without a random effect has
  no row in it and gets no standard error. It is installed as
  `fit$covMethod == "Ha"`, or `"|Ha|"` when the block was not positive
  definite and was replaced by `sqrtm(Ha %*% Ha)`. For the
  finite-difference R and S covariances at the SAEM estimates use
  `setCov(fit, "r,s")`. An integer `covMethod` is a
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  slot: `0` is no covariance, `1`, `2` and `3` are `"r,s"`, `"r"` and
  `"s"`.

  "" Does not calculate the covariance step.

- covMethodDeferred:

  Internal. When a foreign covariance ("sa"/"imp") is requested, it is
  stashed here and computed post-fit at the converged estimates by the
  decoupled recompute engine
  ([`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  uses the same path); `NA` otherwise.

- covFallback:

  what each `covMethod` falls back to when it gives no usable
  covariance: a named list, one element per method, each the ordered
  methods to try instead (`"sa"`, `"fim"`, `"linFim"` or `"Ha"`, the
  inverse of the information matrix's theta block). The default is the
  established behaviour: `"sa"`, `"fim"` and `"analytic"` fall to
  `"linFim"` then `"Ha"`, and `"linFim"` to `"Ha"`. A list you give
  replaces the default: a method it does not name has no fallback.

- covFull:

  Boolean (default `TRUE`) indicating the covariance should include
  every estimated population parameter – the structural and residual
  thetas plus the `Omega` variance/covariance elements – named
  `om.<eta>` / `cov.<eta>.<eta>`. When `FALSE` the legacy
  structural-theta-only covariance is reported. Ignored by
  `covMethod="sa"`, which is always full.

- covNewtonWarn:

  Warn (in \`\$runInfo\`) when the Newton decrement of the FOCEi
  objective at the estimate, \`0.5 \* g' H^-1 g\` in OFV units, exceeds
  this value: the standard errors then belong to no optimum. The value
  is kept as \`fit\$covNewtonDecrement\`. Use \`NA\` or \`Inf\` to skip
  it.

- nSaCov:

  Number of iterations in the dedicated stochastic-approximation
  covariance phase used by `covMethod="sa"`, a whole number of at least
  1 (default `500`). These iterations run at the converged estimate
  (parameters frozen) and only resimulate the individual parameters to
  build the observed Fisher information; a larger value gives a less
  noisy covariance. Ignored by other covariance methods.

- nmcCov:

  Number of Markov chains in the `covMethod="sa"` covariance phase. `0`
  (default) keeps the `nmc` estimation chains; a larger value adds
  chains for that phase only, started from the estimation chains. Not
  used by mixture or general-likelihood models.

- calcTables:

  This boolean is to determine if the foceiFit will calculate tables. By
  default this is `TRUE`

- logLik:

  boolean indicating that log-likelihood should be calculate by Gaussian
  quadrature.

- nnodesGq:

  number of nodes to use for the Gaussian quadrature when computing the
  likelihood with this method (defaults to 3; 1 is the Laplacian
  likelihood; at most 25)

- nsdGq:

  span (in SD) over which to integrate when computing the likelihood by
  Gaussian quadrature. Defaults to 3 (eg 3 times the SD)

- optExpression:

  Optimize the rxode2 expression to speed up calculation. By default
  this is turned on.

- literalFix:

  boolean, substitute fixed population values as literals and re-adjust
  ui and parameter estimates after optimization; Default is \`TRUE\`.

- fixedNoEta:

  How a \`fix()\`ed theta without an eta is handled when \`literalFix =
  FALSE\`: \`"hold"\` (default) keeps it at its fixed value for every
  subject throughout the fit; \`"converge"\` samples it per subject like
  the other thetas without an eta, so it moves during the fit and only
  arrives at the fixed value at the end (the earlier behavior).

- adjObf:

  is a boolean to indicate if the objective function should be adjusted
  to be closer to NONMEM's default objective function. By default this
  is `TRUE`

- sumProd:

  Is a boolean indicating if the model should change multiplication to
  high precision multiplication and sums to high precision sums using
  the PreciseSums package. By default this is `FALSE`.

- addProp:

  Type of additive-plus-proportional error: \`"combined1"\`, where
  standard deviations add: \$\$y = f + (a + b\times f^c) \times
  \varepsilon\$\$; or \`"combined2"\`, where variances add: \$\$y = f +
  \sqrt{a^2 + b^2\times f^{2\times c}} \times \varepsilon\$\$. Here y =
  observed, f = predicted, a = additive sd, b = proportional/power sd, c
  = power exponent (1 in the proportional case).

- propZero:

  How a residual error that scales the prediction treats a prediction of
  exactly 0. \`"focei"\` (default) uses the prediction as is, as every
  other estimation method does: a residual variance of 0 is taken as 1
  and a tiny one is floored. \`"legacy"\` is the rule of earlier
  versions, which takes a zero prediction as 1 in the proportional term.

- tol:

  This is the tolerance for the regression models used for complex
  residual errors (ie add+prop etc)

- itmax:

  This is the maximum number of iterations for the regression models
  used for complex residual errors. The number of iterations is
  itmax\*number of parameters

- type:

  indicates the type of optimization for the residuals; Can be one of
  c("nelder-mead", "newuoa")

- powRange:

  This indicates the range that powers can take for residual errors; By
  default this is 10 indicating the range is c(-10, 10)

- lambdaRange:

  This indicates the range that Box-Cox and Yeo-Johnson parameters are
  constrained to be; The default is 3 indicating the range c(-3,3)

- odeRecalcFactor:

  The ODE recalculation factor when ODE solving goes bad, this is the
  factor the rtol/atol is reduced

- maxOdeRecalc:

  Maximum number of times to reduce the ODE tolerances and try to
  resolve the system if there was a bad ODE solve.

- indTolRelax:

  When \`TRUE\` (default), only subjects whose ODE solve produced
  NaN/Inf have their tolerances relaxed, and the relaxed tolerance
  persists across optimizer calls (sticky). When \`FALSE\`, all subjects
  have their tolerances relaxed on each retry and tolerances are reset
  afterward.

- perSa:

  This is the percent of the time the \`nBurn\` iterations in phase runs
  runs a simulated annealing.

- perNoCor:

  This is the percentage of the MCMC phase of the SAEM algorithm where
  the variance/covariance matrix has no correlations. By default this is
  0.75 or 75 Monte-carlo iteration.

- perFixOmega:

  This is the percentage of the \`nBurn\` phase where the omega values
  are unfixed to allow better exploration of the likelihood surface.
  After this time, the omegas are fixed during optimization.

- perFixResid:

  This is the percentage of the \`nBurn\` phase where the residual
  components are unfixed to allow better exploration of the likelihood
  surface.

- compress:

  Should the object have compressed items

- rxControl:

  \`rxode2\` ODE solving options during fitting, created with
  \`rxControl()\`. The solver's adaptive steps set the objective's noise
  floor, which grows with \`rtol\` and the number of observations. For a
  non-stiff model, \`rxControl(method = "dop853")\` gives a much
  smoother objective than the default \`"liblsoda"\` at the same
  \`rtol\`.

- sigdig:

  Specifies the "significant digits" that the ODE solving requests. This
  is `NULL` by default, and while it is `NULL` it has no effect at all:
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  uses the standard `atol`/`rtol` (and the standard sensitivity and
  steady-state tolerances). `sigdig` only changes a tolerance when you
  ask for it explicitly.

  When it is supplied, the tolerances are derived with one
  solver-independent formula – the same for stiff, non-stiff and
  auto-switching solvers. The `rtol` exponent IS `sigdig` and `atol`
  sits three orders below it:

  - `rtol = 10^(-sigdig)`, `atol = 10^(-sigdig-3)`

  - the sensitivity tolerances match the main solve, so
    `rtolSens = rtol` and `atolSens = atol` (gradients and covariances
    are built from them)

  - the steady-state tolerances run one order looser than the
    corresponding main tolerance, so `ssRtol = ssRtolSens = 10*rtol` and
    `ssAtol = ssAtolSens = 10*atol`

  Each of these is set only when you did not pass that tolerance
  yourself; a tolerance you supply always wins. Because they are
  resolved independently, an explicit `atol`/`rtol` overrides the main
  solve but does *not* propagate to the sensitivity or steady-state
  tolerances – set those directly if you need them changed too.

  This mapping matches how `nlmixr2est` derives solver tolerances from
  its optimization `sigdig`, so a `sigdig` used for estimation and the
  same `sigdig` used for a plain
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  mean the same thing. Note it is keyed to `sigdig` as a request for
  that many significant digits, and is looser than the `atol`/`rtol`
  defaults for small `sigdig` – at `sigdig = 4` it gives `rtol = 1e-4`
  against a default `rtol = 1e-6`. Raise `sigdig`, or set `atol`/`rtol`
  directly, when you want a tighter solve.

- sigdigTable:

  Significant digits in the final output table. If not specified
  (\`NULL\`), it defaults to \`sigdig\`.

- shrinkEtaWarn:

  Warn (in \`\$runInfo\`) when an eta's SD shrinkage is at or above this
  percentage. Use \`NA\` or \`Inf\` to disable.

- ci:

  Confidence level for some tables. By default this is 0.95 or 95%
  confidence.

- muRefCov:

  This controls if mu-referenced covariates in \`saem\` are handled
  differently than non mu-referenced covariates. When \`TRUE\`,
  mu-referenced covariates have special handling. When \`FALSE\`
  mu-referenced covariates are treated the same as any other input
  parameter.

- muRefCovAlg:

  This controls if algebraic expressions that can be mu-referenced are
  treated as mu-referenced covariates by:

  1\. Creating a internal data-variable \`nlmixrMuDerCov#\` for each
  algebraic mu-referenced expression

  2\. Change the algebraic expression to \`nlmixrMuDerCov# \*
  mu_cov_theta\`

  3\. Use the internal mu-referenced covariate for saem

  4\. After optimization is completed, replace \`model()\` with old
  \`model()\` expression

  5\. Remove \`nlmixrMuDerCov#\` from nlmix2 output

  In general, these covariates should be more accurate since it changes
  the system to a linear compartment model. Therefore, by default this
  is \`TRUE\`.

  Every mu-referenced method (not with \`fast = TRUE\`) also fits these
  forms as their mu-referenced equivalents, also when written over
  several lines, and reports the parameters as written:

  \* mu5: \`exp(tcl + eta.cl) \* (1 + clSex\*SEX)\` (0/1 \`SEX\`) as
  \`exp(tcl + eta.cl + log(1 + clSex)\*SEX)\`;

  \* mu6: \`exp(tcl + eta.cl) \* (WT/70)^clWt\` as \`exp(tcl + eta.cl +
  clWt\*log(WT/70))\`;

  \* mu7: \`tcl \* exp(eta.cl)\` as \`exp(log(tcl) + eta.cl)\`
  (\`-exp(log(-tcl) + eta.cl)\` when \`tcl\` is negative; refused when
  finite bounds straddle 0).

- handleUninformativeEtas:

  boolean that tells nlmixr2's saem to calculate uninformative etas and
  handle them specially (default is \`TRUE\`).

- revisitUninformativeEtas:

  boolean (default \`FALSE\`); when \`TRUE\` the uninformative-eta test
  is run a second time at the end of burn-in and that verdict replaces
  the first. The test asks whether perturbing an eta moves the subject's
  prediction, and it is otherwise only run at the \*initial\* estimates
  – so those decide, for the whole fit, which etas \`saem\` may sample.
  Re-running it once \`theta\` has moved decides on the estimates the
  data supports instead. It reuses the fit's own model evaluation, so it
  costs a few extra solves at a single iteration and leaves the random
  number stream unchanged; where it changes no verdict the fit is
  identical. It is off by default because the two verdicts only disagree
  when \`theta\` moved a long way during burn-in, which usually means it
  has not settled – and the second verdict can freeze an eta for the
  rest of the fit. Skipped for mixture models and when
  \`handleUninformativeEtas=FALSE\`.

- iovXform:

  Transformation used on the diagonal of the IOV: one of `"sd"`,
  `"var"`, `"logsd"`, or `"logvar"`. This parameterizes the magnitude
  theta of the `"theta"` `iovMethod`; it has no effect under `"omega"`,
  where the magnitude is fixed at one and the variability is carried by
  the omega block itself, or under saem, which estimates the occasion
  variance directly.

- iovMethod:

  How inter-occasion variability (\`iov.x ~ v \| occ\`) is estimated.
  `"theta"` uses the shared pre-processing rewrite; for saem it gives
  each occasion level its own eta, all sharing one variance estimated in
  closed form, and so covers models `"twoLevel"` does not (a
  non-mu-referenced parameter, several occasion variables). `"twoLevel"`
  (the default) keeps the occasion term as a second variance component
  and estimates it with the closed-form updates of Panhard and Samson
  (2009), which is what the SAEM kernel is built around for every other
  variance. `"collapsed"` additionally uses that paper's own sampler:
  one parameter per occasion carrying `mu + b_i + c_ik` together, with a
  compound-symmetric prior, instead of sampling `b_i` and `c_ik`
  separately. It targets the same estimates and differs only in how well
  the chain mixes; with only one observed occasion level it falls back
  to `"twoLevel"`. A model the newer handling does not cover falls back
  to `"theta"` on its own.

- boundedTransform:

  When \`TRUE\` (default), bounded parameters are transformed for
  unbounded optimization methods and back-transformed for final
  estimates. \`FALSE\` optimizes on the original scale with bounds
  passed to the optimizer. \`NA\` transforms for optimization but skips
  the final back-transform.

- atolCheck:

  When \`TRUE\` (default), warn before estimating an ODE model when an
  uncensored observation is within \`1e3 \* atol\` of zero.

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

- mixProbMethod:

  For mixture models (\`mix()\`, more than one component), stabilizes
  the mixing-probability estimate against collapsing onto a single
  component (the responsibility used to update it is itself weighted by
  the current mixing probability, which can create a runaway feedback
  loop). Three options:

  \* \`"regress"\` (default): treat per-subject mixture membership as a
  fixed regressor. Each subject is hard-classified to a component up
  front, held fixed, and fed into the solve (via the existing
  mixture-index regressor), skipping the per-iteration soft-EM
  responsibility step entirely. Avoids the responsibility feedback loop
  / collapse by construction and is lower-bias; on heavily overlapping
  components it is higher-variance (an early misclassification is not
  revisited), so prefer \`"regularized"\` when membership is genuinely
  uncertain. When the classification leaves a component empty, the fit
  falls back to \`"regularized"\` with a warning.

  \* \`"regularized"\`: blend \`mixProbPriorN\` pseudo-subjects,
  distributed per the initial mixing probability, into the
  responsibility average each iteration (Dirichlet/MAP-EM-style).
  Prevents collapse even in difficult cases, at the cost of some bias
  toward the initial guess; may need larger \`nBurn\`/\`nEm\`.

  \* \`"annealed"\`: give the mixing-probability update its own decaying
  step-size schedule (\`mixProbStepExp\`) instead of the
  full-replacement step used during \`nBurn\`. Lower bias, but does not
  by itself fix a systematic (non-noise-driven) collapse.

- mixProbStepExp:

  Only used when \`mixProbMethod="annealed"\`. Decay exponent for the
  mixing-probability step size (\`1/iteration^mixProbStepExp\`), applied
  from iteration 1. Default 1; smaller values decay more slowly.

- mixProbPriorN:

  Only used when \`mixProbMethod="regularized"\`. Number of
  pseudo-subjects blended into the responsibility average each
  iteration. Larger values are more robust to collapse but bias the
  estimate more and need more \`nBurn\`/\`nEm\`. Default 20.

- mixSampleMethod:

  For mixture models with per-component etas (split-ETA, e.g. \`cl \<-
  mix(tcl1 + eta.cl1, p1, tcl2 + eta.cl2)\`), controls the
  MCMC/sufficient-statistic architecture for the individual random
  effects, independent of \`mixProbMethod\`. BSV (\`\$omega\`) for split
  components is unreliable under \`"parallel"\` regardless of
  \`mixProbMethod\`.

  \* \`"parallel"\` (default): one full MCMC chain per component per
  subject per iteration, blended post hoc by responsibility. Mirrors
  NONMEM's \`\$MIX\` and correctly estimates BSV shared across
  components, but cannot cleanly separate per-component BSV for
  split-ETA models (each "wrong-hypothesis" chain still explores its
  non-owned column(s) as unconstrained prior noise).

  \* \`"msaem"\` (experimental): the MSAEM algorithm (Lavielle &
  Mbogning 2014), as used by Monolix. Simulates one random-effects
  trajectory per subject per iteration (label marginalized out via a
  closed-form responsibility) instead of parallel per-component chains,
  so no post-hoc blending is needed. Not compute-matched to
  \`"parallel"\` at equal \`nmc\` – set \`nmc\` to roughly \`nMix\`
  times the \`"parallel"\` chain count for a fair comparison. Uses a
  model-aware stratified initialization for split-ETA components that
  reliably achieves full theta/fixed-effect separation. Split-ETA BSV
  recovery is improved (two numerical bugs fixed: an \`IGamma2_phi1\`
  blowup that locked variance to exactly zero, and an inverted
  responsibility sign) but still not reliable – it often settles at a
  safety-floor value rather than the true variance. Prefer
  \`"parallel"\` unless specifically evaluating this method.

- nonMuTheta:

  Controls how a population \`theta\` that is not mu-referenced (does
  not appear linearly with an eta – the SAEM \`phi0\` fixed effects) is
  estimated.

  \* \`"regress"\` (default): keep the parameter as a plain
  directly-estimated \`theta\` regressor. Each iteration \`phi0\` is
  estimated by a bounded direct optimization of the observation
  likelihood (robust coordinate descent within a local trust region,
  honoring the \`ini\` bounds), held fixed rather than drawn
  stochastically with a shrinking variance (it is not MCMC-sampled while
  the refinement owns it). This recovers population parameters that have
  no associated random effect more accurately, at some extra runtime
  (the objective re-solves the ODE).

  \* \`"eta"\`: the historic SAEM treatment (the parameter is carried
  through the stochastic \`phi0\` block).

- nonMuThetaOpt:

  Optimizer for the \`nonMuTheta="regress"\` refinement. \`"newton"\`
  (default) takes one step-halved Newton step from exact sensitivities
  of the model (Gauss-Newton information for Gaussian endpoints, BHHH
  for general likelihoods); models it cannot differentiate use
  \`"nelderMead"\` (bobyqa for general-likelihood fits) instead, as the
  fit's M-step note in \`\$runInfo\` reports. Normal-model \`mix()\`
  fits do not regress their non-mu thetas; they keep the stochastic
  update. \`"nelderMead"\` (Monolix's derivative-free search and
  settings) and \`"newuoa"\` each run one optimization over all free
  \`phi0\` coordinates under the \`nonMuThetaMaxEval\` budget, so they
  move \`phi0\` toward the optimum rather than reaching it; \`"newuoa"\`
  needs at least two free coordinates, otherwise \`"optimize"\` is used.
  \`"optimize"\` is coordinate descent with R's golden-section
  \`optimize()\`.

- nonMuThetaSweeps:

  Number of coordinate-descent sweeps per refinement for
  \`nonMuThetaOpt="optimize"\` (default 2).

- nonMuThetaMaxEval:

  Objective-evaluation budget of one refinement per free non-mu theta
  (default 20, Monolix's 20 x number of parameters), used by
  \`nonMuThetaOpt="nelderMead"\`, \`"newuoa"\` and the
  general-likelihood bobyqa refinement. \`newuoa\` and bobyqa spend
  \`2n+1\` evaluations on their first quadratic model, so their budget
  is never below 20 per free non-mu theta. For \`"newton"\` it caps the
  step-halving evaluations.

- nonMuThetaTol:

  Convergence tolerance of the \`nonMuTheta="regress"\` refinement
  (default \`1e-4\`): the absolute objective tolerance of
  \`"nelderMead"\`, \`newuoa\`'s \`rhoend\`, or the \`optimize()\`
  \`tol\`.

- nonMuThetaStart:

  When the \`nonMuTheta="regress"\` refinement starts: \`"all"\`
  (default) refines from the first iteration, in every phase; \`"half"\`
  starts at half of \`nBurn + nEm\`, as before, with \`phi0\` updated
  stochastically until then; a general likelihood (\`ll()\`, \`tte()\`)
  starts by half of \`nBurn\` at the latest.

- nonMuThetaEvery:

  Run the \`nonMuTheta="regress"\` refinement every \`nonMuThetaEvery\`
  iterations instead of every iteration (default 1). In between,
  \`phi0\` keeps its last refined value.

- muNonCentered:

  Boolean (default \`FALSE\`); after the M-step, shift each free
  intercept-only mu-referenced mean with every subject's eta held fixed,
  scored on the data likelihood by one BHHH step with NONMEM's
  step-halving rule (an interweaved, non-centered update; Yu and Meng
  2011). The ordinary SAEM mean update barely moves a mean whose random
  effect is small relative to the data's information about it; this step
  does. It costs a few model solves per iteration, and on well-informed
  random effects it changes nothing. Non-mixture fits only.

- omegaNonCentered:

  Boolean (default \`FALSE\`); the scale counterpart of
  \`muNonCentered\`: rescale each estimated mu-referenced random effect
  with every subject's standardized deviation held fixed, scored on the
  data likelihood by one BHHH step. Chains, \`Omega\` and SAEM's
  sufficient statistics are rescaled together. Non-mixture fits only.

- nonCenteredPhase:

  When \`muNonCentered\`/\`omegaNonCentered\` run: \`"all"\` (every
  iteration) or \`"burnin"\` (only while the stochastic approximation
  gain is 1, so the estimation phase is plain SAEM).

- phi1ThetaMaxEval:

  Objective-evaluation budget (bobyqa's \`maxfun\`) of one
  general-likelihood phi1 (mu-referenced theta) refinement (default 50,
  and never below 20 per free coordinate). Applies only when the fit has
  a general-likelihood (\`ll()\`/\`t()\`/ \`cauchy()\`) endpoint;
  ignored otherwise. Each evaluation solves the FOCEi-style phi1-inner
  sensitivity model across every chain-replicated row, so it is the
  dominant per-iteration cost while this refinement is active – larger
  than \`nonMuThetaMaxEval\`'s default because the objective is also
  more expensive per call.

- phi1ThetaEvery:

  Run the general-likelihood phi1 refinement every \`phi1ThetaEvery\`
  iterations instead of every iteration (default 1). In between, phi1's
  mu keeps its last refined value (mirrors \`nonMuThetaEvery\`).

- phi1Hessian:

  Boolean (default \`FALSE\`); include the Laplace \`log\|H\|\`
  eta-Hessian correction in the general-likelihood phi1 refinement's
  objective (\`-2\*loglik + log\|H\|\` instead of plain \`-2\*loglik\`).
  Opt-in: an ablation check found the correction was not what fixed a
  diverging Gaussian general-likelihood twin – the direct bobyqa
  optimization of the exact joint log-likelihood was already sufficient
  on its own, replacing the historic noisy Robbins-Monro
  stochastic-approximation recursion over MCMC-sampled phi. For a
  heavy-tailed endpoint (\`t()\`/\`cauchy()\`), \`log\|H\|\` can instead
  dominate the objective and cause divergence (its own curvature decays
  far from the data, unlike a normal's), so it defaults off. Set
  \`TRUE\` only to experiment with the Hessian-corrected form; when it
  builds, the exact analytic eta-Hessian is used, else a
  finite-difference one (e.g. for \`linCmt()\`).

- residWarmStart:

  Boolean (default \`TRUE\`); warm-start the residual-error parameters
  from the observed per-endpoint moments at the initial predictions
  (additive SD from \`sqrt(mean(err^2))\`, proportional SD from
  \`sqrt(mean((err/f)^2))\`), the same moment estimate \`est="npag"\`
  uses. Gives the stochastic step a better starting residual scale. Set
  \`FALSE\` to start from the \`ini\`-block residual values instead.

- censOption:

  Treatment of the second derivative for censored (M2/M3/M4/BLQ)
  observations in the FOCEI family. `"gauss"` (the default) keeps the
  historic uncensored Gauss-Newton curvature, matching common PMx tools;
  `"laplace"` uses the exact censored second derivative of the objective
  (a proper Laplace inner Hessian and analytic covariance). Accepted by
  `saemControl`/`nlmControl` for a uniform interface but inert there –
  SAEM (stochastic EM) has no Laplace inner Hessian, and NLM uses a
  finite-difference Hessian that already reflects censoring exactly.

- ebe:

  Individual estimates reported as \`fit\$eta\`: \`"mode"\` (default) is
  each subject's conditional mode, found with NEWUOA after the last SAEM
  iteration; \`"saem"\` is SAEM's approximate conditional mean. The SAEM
  etas are always available as \`fit\$etaSaem\`.

- ebeMaxEval:

  Maximum objective evaluations per subject for the conditional-mode
  search (default 200).

- ebeTol:

  Final NEWUOA trust-region radius of the conditional-mode search, in
  standard-deviation units of each eta. \`NULL\` (default) uses
  \`sqrt(rtol)\` of the SAEM ODE solve (\`rxControl\`), the precision
  that solve can resolve a minimum to.

- burnRtol:

  Relative ODE tolerance of the burn-in (\`nBurn\`) solves; the absolute
  tolerance is loosened by the same factor. The EM phase, the covariance
  and everything after run at the \`rxControl()\` tolerance. \`NA\`
  (default) uses \`10^(-sigdig - 1)\` (\`sigdig\` floored at 2, so never
  looser than \`1e-3\`), or \`1e-4\` when \`sigdig\` is unset. Any value
  is raised to at least \`10\` times the \`rxControl()\` \`rtol\`
  (capped at \`0.1\`), so the burn-in always solves looser than the EM
  phase; \`NULL\` keeps the burn-in at the full tolerance.

- etaMat:

  Etas to start every MCMC chain at: a prior fit (its EBEs), a data
  frame with an \`ID\` column, or a matrix with one row per subject in
  ID order (or IDs as row names). Columns are matched by eta name when
  named. \`NULL\` (default) starts the chains from random draws around
  the population mean.

- ...:

  Other arguments to control SAEM.

- covImpNIter, covImpIsample, covImpSeed, covImpCrossLegs:

  options of an `"imp"` covariance computed after the fit
  (`covMethod = "imp"`, or an `"imp"` listed in `covFallback`): the
  `nIter`, `isample`, `impSeed` and `covCrossLegs` of
  [`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md),
  with the same defaults.

- corWarn:

  warn when two estimates' correlation is at least this in absolute
  value after the covariance step; `NA` or `Inf` turns the warning off.

- thetaBoundWarn:

  Warn (in \`\$runInfo\`) when an estimated theta ends within this
  tolerance of a finite \`lower\`/\`upper\` bound, relative to the bound
  range (or, for a one-sided bound, to the larger of the bound's size
  and the initial estimate's distance from it). Use \`NA\` or \`0\` to
  disable.

- condWarn:

  warn when the condition number of the covariance's correlation matrix
  exceeds this; `NA` or `Inf` turns the warning off.

- nmcEm:

  Number of Markov chains kept after the burn-in: the burn-in runs
  \`nmc\` chains, then the EM phase and any \`"sa"\` covariance phase
  keep the first \`nmcEm\`. \`NULL\` (default) keeps \`nmc\`. Must not
  exceed a numeric \`nmc\`; with \`"auto"\` or \`"monolix"\` it is
  capped at the chain count chosen for the data. Ignored for mixture
  models.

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

## Value

List of options to be used in
[`nlmixr2`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
fit for SAEM.

## References

Kuhn E, Lavielle M (2005). "Maximum likelihood estimation in nonlinear
mixed effects models." Computational Statistics & Data Analysis, 49(4),
1020-1038.
[doi:10.1016/j.csda.2004.07.002](https://doi.org/10.1016/j.csda.2004.07.002)

Jiang L, Roy A, Balasubramanian K, Davis D, Drusvyatskiy D, Na S (2025).
"Online Covariance Estimation in Nonsmooth Stochastic Approximation."
arXiv:2502.05305.
[doi:10.48550/arXiv.2502.05305](https://doi.org/10.48550/arXiv.2502.05305)

## See also

Other Estimation control:
[`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
[`nlmixr2NlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)

## Author

Wenping Wang & Matthew L. Fidler
