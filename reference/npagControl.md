# Control for the npag (nonparametric adaptive grid) method

A wrapper around \[impmapControl()\] that reuses the shared FOCEI family
plumbing for the nonparametric adaptive grid engine. The nonparametric
support-point knobs are added in a later milestone.

## Usage

``` r
npagControl(
  points = NULL,
  cycles = 100L,
  gammaOptimize = TRUE,
  residOptimize = c("alternate", "final", "none"),
  muExpand = FALSE,
  gridWidth = 4,
  gridBounds = c("auto", "ini", "both"),
  dfScan = -1L,
  cores = NULL,
  rhoend = 1e-04,
  nonMuThetaOpt = c("newton", "bobyqa"),
  gamma,
  df,
  ...
)
```

## Arguments

- points:

  Initial Sobol grid size (support points). \`NULL\` (default) picks it
  automatically from the number of support-point dimensions (etas):
  \`max(2028, 512 \* n_eta)\` – a fixed grid (Pmetrics uses 2028) covers
  a low-dimensional model but grows sparse and can collapse in high
  dimensions, so the auto size floors at 2028 and scales up per added
  eta. Supply an integer to override.

- cycles:

  Maximum adaptive-grid cycles.

- gammaOptimize:

  Use a global assay-error multiplier as a per-cycle warm start for the
  overall residual magnitude, folded into the variance-scale
  coefficients (\`add\`/\`prop\`/\`lnorm\`). The per-endpoint values,
  the add/prop ratio, and the transform/autocorrelation parameters come
  from `residOptimize`. Only valid for normal endpoints; censoring and
  transform-both-sides are supported. Unrelated to \[impmapControl()\]'s
  \`gamma\`, which inflates an importance-sampling proposal's variance
  and has no meaning here.

- residOptimize:

  How to estimate the residual-error thetas (every endpoint's
  \`add\`/\`prop\`/\`lnorm\`, each transform \`lambda\`, each \`ar\`)
  with the support points and weights held fixed, using bounded
  [`RcppTrust::bobyqa`](https://nlmixr2.github.io/RcppTrust/reference/bobyqa.html)
  on the EXTENDED LEAST SQUARES objective \`sum_obs((f-dv)^2/r +
  log(r))\` at the posterior-mean etas. The \`log(r)\` term keeps the
  residual from drifting to zero on a flexible support (which the
  marginal likelihood would reward), giving the saem/focei residual;
  each variance scale is warm-started from the per-endpoint moment
  (additive SD from \`sqrt(mean(err^2))\`, proportional from
  \`sqrt(mean((err/f)^2))\`, on the transform- both-sides scale).
  `"alternate"` (default) optimizes every cycle (block- coordinate
  ascent); `"final"` optimizes once at the converged support; `"none"`
  holds them at their initial values. Fixed residual parameters are
  always held. After the residual thetas converge, a final adaptive-grid
  pass re-optimizes the support with them held constant so the support
  remains the nonparametric MLE (D(F) ~ 0) for the fitted residual.

- muExpand:

  how to estimate non-mu structural fixed-effect parameters (a theta
  with no eta, e.g. \`ke \<- exp(tke)\`; npag's grid otherwise covers
  only mu-referenced and residual/likelihood parameters). \`FALSE\`
  (default) estimates them directly as "regressors" (see
  \`nonMuThetaOpt\`). \`TRUE\` instead uses the saem-style mu-expansion:
  inject a pseudo-eta (\`ke \<- exp(tke + eta.tke)\`), grid-estimate,
  and recover it as a fixed effect at finalization (support-mean folded
  into the theta, injected random effect collapsed). The regressor
  default usually identifies these parameters more sharply than the
  grid.

- gridWidth:

  support-point box half-width, in initial-eta SDs, for the
  \`gridBounds="auto"\` grid (default 4). A narrower box focuses the
  initial Sobol grid on the plausible region – useful for
  high-dimensional models where a wide box wastes points on
  near-zero-density support (which can collapse the fit).

- gridBounds:

  how to set the initial support-point box: \`"auto"\` (default) uses
  \`+/- gridWidth \* initial eta SD\`; \`"ini"\` uses each mu-referenced
  parameter's ini-block lower/upper bounds where finite (else auto);
  \`"both"\` uses the ini bounds when present and auto otherwise. For a
  high-dimensional model, bounded ini estimates + \`"ini"\` keep the
  grid in range.

- dfScan:

  Size of the Sobol scan used for the D(F) global-optimality
  certificate: \`-1\` (default) auto-sizes it to \`max(2048, 2 \*
  points)\`, \`0\` skips the certificate (\`npagDF\` is \`NA\`), and a
  positive value sets an explicit scan size. The scan does not affect
  the fit, only the reported certificate; a smaller scan is faster.

- cores:

  Number of threads used for the parallel per-subject conditional-
  likelihood solves. \`NULL\` (default) uses the current \`rxode2\`
  thread count (\`rxode2::getRxThreads()\`); an integer sets the thread
  count for the fit (restored afterwards). Results are independent of
  the thread count.

- rhoend:

  Final trust-region radius (\`rhoend\`) of the inner bounded \`bobyqa\`
  that fits the residual-error thetas each cycle. A fixed default of
  \`1e-4\`, matching the optimizer convergence tolerance
  \`10^(-sigdig)\` at \`sigdig = 4\` (npag has no \`sigdig\`, so this is
  not derived from it).

- nonMuThetaOpt:

  How the structural "regressor" thetas (non-mu, no eta) are fit against
  the marginal likelihood with the support held. \`"newton"\` (default)
  takes one step-halved Newton step per cycle from exact theta
  sensitivities (event jump sensitivities for
  \`alag\`/\`F\`/\`rate\`/\`dur\`), together with the residual thetas
  that have them; \`"bobyqa"\` optimizes them with the residual thetas
  on the extended-least-squares objective, re-deriving the
  posterior-mean etas at each candidate. A \`mix()\` model's component
  parameters take the Newton step too (its proportions keep their own
  update); models where a regressor has no theta sensitivity (e.g. a
  mu-referenced covariate coefficient) use \`"bobyqa"\`.

- gamma, df:

  Declared only so they are REJECTED rather than partially matched.
  \`gamma\` is a prefix of \`gammaOptimize\`, so without an explicit
  formal R bound \`gamma = 2\` to it and silently turned the assay-error
  optimisation off; \`df\` is an importance-sampling proposal control a
  nonparametric engine never builds. Passing either is an error.

- ...:

  Parameters passed to \[impmapControl()\], for the shared FOCEI-family
  scaffolding only (the inner MAP problem, mu-referencing, the residual
  error model, threads). The importance-sampling controls are
  \*\*rejected\*\* rather than accepted: \`isample\`, \`df\`, \`auto\`,
  \`iaccept\`, \`gamma\`, \`qr\`, \`sir\` and the rest configure a
  proposal density that a nonparametric engine never builds, so passing
  one is an error rather than a silent no-op. Where an np control does
  the job the message names it (\`nIter\` -\> \`cycles\`, \`ctol\` -\>
  \`rhoend\`). The `"imp"`/`"sa"` covariance computed after the fit is
  tuned with the \`covImp\*\`/\`covSa\*\` options of \[foceiControl()\].

  Note \`gamma\` is NOT \`gammaOptimize\`: \`gamma\` is impmap's
  proposal-variance inflation (NONMEM \`ISCALE\`), while
  \`gammaOptimize\` is a global assay-error multiplier on the residual
  magnitude. They are unrelated, and \`gamma\` is a prefix of
  \`gammaOptimize\`, so it is rejected explicitly to stop R's partial
  matching from silently binding one to the other.

## Value

An \`impmapControl\` object tagged for the npag engine.

## Details

Note: the npag objective is the nonparametric marginal log-likelihood
and uses a different constant convention than NONMEM/FOCEI, so its
\`-2LL\` is NOT comparable to nlmixr2's FOCEI/SAEM/FOCE \`-2LL\`.
Compare npag runs to each other or to Pmetrics NPAG.

Note on residual error with a flexible support distribution: the
residual parameters are estimated against the nonparametric objective
(see `residOptimize`) with the support-point distribution held fixed.
Because that distribution is flexible, it can absorb variability a
parametric model (FOCEI/SAEM) would attribute to residual error –
especially the additive term of a combined additive+proportional model
at low concentrations. As a result the additive coefficient of a
combined error model may be estimated smaller (sometimes toward zero)
than the corresponding parametric fit, while the proportional term and
per-endpoint magnitudes are recovered well. This is an expected property
of nonparametric estimation, not a convergence failure; use
`residOptimize = "none"` to hold the residual parameters at their
initial values if a fixed error model is desired.

## Author

Matthew L. Fidler

## Examples

``` r

npagControl()
#> $maxOuterIterations
#> [1] 5000
#> 
#> $maxInnerIterations
#> [1] 1000
#> 
#> $n1qn1nsim
#> [1] 10001
#> 
#> $iterPrintControl
#> $every
#> [1] 1
#> 
#> $ncol
#> [1] 4
#> 
#> $headerEvery
#> [1] 10
#> 
#> $useColor
#> [1] TRUE
#> 
#> $simple
#> [1] FALSE
#> 
#> attr(,"class")
#> [1] "iterPrintControl" "list"            
#> 
#> $lbfgsLmm
#> [1] 7
#> 
#> $lbfgsPgtol
#> [1] 0
#> 
#> $lbfgsFactr
#> [1] 4.5036e+10
#> 
#> $scaleTo
#> [1] 1
#> 
#> $epsilon
#> [1] 0.001
#> 
#> $derivEps
#> [1] 2.980232e-07 2.980232e-07
#> 
#> $derivMethod
#> [1] 3
#> 
#> $covDerivMethod
#> [1] 1
#> 
#> $covMethod
#> [1] 2
#> 
#> $covType
#> [1] "analytic"
#> 
#> $covMethodDeferred
#> [1] NA
#> 
#> $covMethodExplicit
#> [1] TRUE
#> 
#> $covSolveTol
#> NULL
#> 
#> $covFallback
#> $covFallback$`r,s`
#> [1] "r" "s"
#> 
#> $covFallback$r
#> [1] "s"
#> 
#> $covFallback$s
#> character(0)
#> 
#> $covFallback$analytic
#> [1] "r,s" "r"   "s"  
#> 
#> 
#> $covPrecursor
#> [1] "fd"       "analytic"
#> 
#> $covShortcut
#> [1] FALSE
#> 
#> $covGrad
#> [1] FALSE
#> 
#> $corWarn
#> [1] 0.95
#> 
#> $covFull
#> [1] TRUE
#> 
#> $fast
#> [1] FALSE
#> 
#> $dropZeroSens
#> [1] TRUE
#> 
#> $outerShare
#> [1] TRUE
#> 
#> $priorMethod
#> [1] "auto"
#> 
#> $fdOutlierZ
#> [1] 3.5
#> 
#> $fdOutlierScale
#> [1] 1
#> 
#> $fdRefine
#> [1] "chartrand"
#> 
#> $fdLanczosM
#> [1] 2
#> 
#> $fdRichardsonR
#> [1] 2
#> 
#> $fdRichardsonV
#> [1] 2
#> 
#> $fdChartrandAll
#> [1] 0
#> 
#> $fdOutlierAny
#> [1] 0
#> 
#> $fdIndividualStep
#> [1] 1
#> 
#> $fdChartrand
#> [1] 1
#> 
#> $centralDerivEps
#> [1] 2.980232e-07 2.980232e-07
#> 
#> $eigen
#> [1] 1
#> 
#> $condWarn
#> [1] 1000
#> 
#> $diagXform
#> [1] "sqrt"
#> 
#> $iovXform
#> [1] "sd"
#> 
#> $iovMethod
#> [1] "auto"
#> 
#> $sumProd
#> [1] FALSE
#> 
#> $optExpression
#> [1] TRUE
#> 
#> $literalFix
#> [1] TRUE
#> 
#> $literalFixRes
#> [1] TRUE
#> 
#> $outerOpt
#> [1] -1
#> 
#> $ci
#> [1] 0.95
#> 
#> $sigdig
#> [1] 3
#> 
#> $sigdigTable
#> [1] 3
#> 
#> $scaleObjective
#> [1] 0
#> 
#> $boundTol
#> [1] 0.05
#> 
#> $calcTables
#> [1] TRUE
#> 
#> $noAbort
#> [1] 1
#> 
#> $interaction
#> [1] 1
#> 
#> $foce
#> [1] "nonmem"
#> 
#> $foceType
#> [1] 0
#> 
#> $cholSEtol
#> [1] 6.055454e-06
#> 
#> $foceEbeTol
#> [1] 1e-09
#> 
#> $etaPolish
#> [1] "newton"
#> 
#> $hessEps
#> [1] 6.055454e-06
#> 
#> $hessEpsLlik
#> [1] 6.055454e-06
#> 
#> $optimHessType
#> [1] 1
#> 
#> $optimHessCovType
#> [1] 1
#> 
#> $hessEtaStepMin
#> [1] 0.05
#> 
#> $censOption
#> [1] 0
#> 
#> $cholAccept
#> [1] 0.001
#> 
#> $resetEtaSize
#> [1] 1.439531
#> 
#> $resetThetaSize
#> [1] Inf
#> 
#> $resetThetaFinalSize
#> [1] Inf
#> 
#> $diagOmegaBoundUpper
#> [1] 5
#> 
#> $diagOmegaBoundLower
#> [1] 100
#> 
#> $cholSEOpt
#> [1] 0
#> 
#> $cholSECov
#> [1] 0
#> 
#> $fo
#> [1] 0
#> 
#> $covTryHarder
#> [1] 0
#> 
#> $outerOptFun
#> function (par, fn, gr, lower = -Inf, upper = Inf, control = list(), 
#>     ...) 
#> {
#>     .ctl <- .controlMaxfun(control)
#>     if (is.null(.ctl$npt)) {
#>         .ctl$npt <- length(par) * 2 + 1
#>     }
#>     .ctl$iprint <- 0L
#>     .ctl <- .ctl[names(.ctl) %in% c("npt", "rhobeg", "rhoend", 
#>         "iprint", "maxfun")]
#>     .ret <- RcppTrust::bobyqa(par, fn, control = .ctl, lower = lower, 
#>         upper = upper)
#>     .ret <- .bobyqaRetryIfStuck(par, fn, lower, upper, .ctl, 
#>         .ret)
#>     if (isTRUE(control$trustPolish)) {
#>         .ret <- .bobyqaRestart(fn, lower, upper, .ctl, .ret)
#>     }
#>     if (isTRUE(control$bobyqaStationary) && !is.null(.ctl$rhobeg)) {
#>         .tol <- if (is.null(control$sigdig)) 
#>             0.01
#>         else 10^(1 - .sigdigTol(control$sigdig))
#>         .ret <- .bobyqaStationary(fn, lower, upper, .ctl, .ret, 
#>             tol = .tol, record = control$outerRecord, hold = control$outerHold)
#>     }
#>     if (isTRUE(control$scaleAdapt > 0L) && !is.null(.ctl$rhobeg)) {
#>         .tol <- if (is.null(control$sigdig)) 
#>             0.01
#>         else 10^(1 - .sigdigTol(control$sigdig))
#>         .ret <- .bobyqaAdapt(fn, lower, upper, .ctl, .ret, tol = .tol, 
#>             maxLeg = control$scaleAdapt, record = control$outerRecord, 
#>             hold = control$outerHold)
#>     }
#>     .ret$x <- .ret$par
#>     .ret$message <- .ret$msg
#>     .ret$convergence <- .ret$ierr
#>     .ret$value <- .ret$fval
#>     .ret
#> }
#> <bytecode: 0x560aeb570bb8>
#> <environment: namespace:nlmixr2est>
#> 
#> $rhobeg
#> [1] 0.2
#> 
#> $rhoend
#> [1] 1e-04
#> 
#> $npt
#> NULL
#> 
#> $rel.tol
#> [1] 0.001
#> 
#> $x.tol
#> [1] 0.001
#> 
#> $eval.max
#> [1] 4000
#> 
#> $iter.max
#> [1] 2000
#> 
#> $innerOpt
#> [1] 4
#> 
#> $hessianMethod
#> [1] 1
#> 
#> $innerHessian
#> [1] "focei"
#> 
#> $detHessian
#> [1] "focei"
#> 
#> $trustConf
#> [1] 0.975
#> 
#> $trustRinit
#> NULL
#> 
#> $trustRmax
#> NULL
#> 
#> $trustFterm
#> [1] 1e-05
#> 
#> $trustMterm
#> [1] 1e-05
#> 
#> $trustPolish
#> [1] FALSE
#> 
#> $steihaugPolish
#> [1] FALSE
#> 
#> $newuoaPolish
#> [1] FALSE
#> 
#> $newuoaRhoend
#> [1] 0.001
#> 
#> $bobyqaStationary
#> [1] TRUE
#> 
#> $scaleAdapt
#> [1] NA
#> 
#> $innerLbfgsLmm
#> [1] 5
#> 
#> $innerLbfgsFactr
#> [1] 4.5036e+10
#> 
#> $innerLbfgsPgtol
#> [1] 1e-05
#> 
#> $innerLbfgsAbstol
#> [1] 1e-05
#> 
#> $innerLbfgsReltol
#> [1] 1e-05
#> 
#> $outerTrustHessian
#> [1] "auto"
#> 
#> $outerTrustRinit
#> NULL
#> 
#> $outerTrustRmax
#> NULL
#> 
#> $outerTrustFterm
#> NULL
#> 
#> $outerTrustMterm
#> NULL
#> 
#> $outerTrustRelStep
#> [1] 0.001
#> 
#> $outerTrustRestarts
#> [1] 3
#> 
#> $outerTrustHybridEvery
#> [1] 5
#> 
#> $abstol
#> [1] 0.001
#> 
#> $reltol
#> [1] 0.001
#> 
#> $derivSwitchTol
#> [1] 0.002
#> 
#> $resetHessianAndEta
#> [1] 0
#> 
#> $muModel
#> [1] "lin"
#> 
#> $muRefCovAlg
#> [1] TRUE
#> 
#> $muModelTol
#> [1] 1e-05
#> 
#> $muModelMaxCycles
#> [1] 20
#> 
#> $muModelClampRetries
#> [1] 10
#> 
#> $stateTrim
#> [1] Inf
#> 
#> $gillK
#> [1] 10
#> 
#> $gillKcov
#> [1] 10
#> 
#> $gillKcovLlik
#> [1] 10
#> 
#> $gillRtol
#> [1] 1.490116e-08
#> 
#> $gillStep
#> [1] 4
#> 
#> $gillStepCov
#> [1] 2
#> 
#> $gillStepCovLlik
#> [1] 4.5
#> 
#> $scaleType
#> [1] 2
#> 
#> $normType
#> [1] 1
#> 
#> $scaleC
#> NULL
#> 
#> $scaleCmin
#> [1] 1e-05
#> 
#> $scaleCband
#> [1]  0.1 10.0
#> 
#> $scaleLinear
#> [1] "abs"
#> 
#> $scaleCmax
#> [1] 1e+05
#> 
#> $scaleC0
#> [1] 1e+05
#> 
#> $outerOptTxt
#> [1] "bobyqa"
#> 
#> $outerOptGradient
#> [1] FALSE
#> 
#> $outerOptBounded
#> [1] TRUE
#> 
#> $outerOptHessian
#> [1] FALSE
#> 
#> $outerOptFallback
#> [1] "bobyqa"
#> 
#> $outerOptDefault
#> [1] TRUE
#> 
#> $relTolDefault
#> [1] TRUE
#> 
#> $covGradDefault
#> [1] TRUE
#> 
#> $dropZeroSensDefault
#> [1] TRUE
#> 
#> $rmatNorm
#> [1] 1
#> 
#> $rmatNormLlik
#> [1] 1
#> 
#> $smatNorm
#> [1] 1
#> 
#> $smatNormLlik
#> [1] 1
#> 
#> $covGillF
#> [1] 1
#> 
#> $optGillF
#> [1] 1
#> 
#> $gillFtol
#> [1] 0
#> 
#> $gillFtolCov
#> [1] 0
#> 
#> $gillFtolCovLlik
#> [1] 0
#> 
#> $covSmall
#> [1] 1e-05
#> 
#> $adjLik
#> [1] TRUE
#> 
#> $gradTrim
#> [1] Inf
#> 
#> $gradCalcCentralSmall
#> [1] 1e-04
#> 
#> $gradCalcCentralLarge
#> [1] 10000
#> 
#> $etaNudge
#> [1] 1.131586
#> 
#> $etaNudge2
#> [1] 1.518182
#> 
#> $etaRestart
#> [1] 4
#> 
#> $finalEtaTol
#> [1] 1
#> 
#> $etaPriorWeight
#> [1] 1
#> 
#> $aboveStartTol
#> [1] 0.01
#> 
#> $stopFile
#> NULL
#> 
#> $maxTime
#> NULL
#> 
#> $shrinkEtaWarn
#> [1] 30
#> 
#> $odeSettleCheck
#> [1] FALSE
#> 
#> $odeSettleTol
#> [1] 0.1
#> 
#> $omegaCollapseWarn
#> [1] 0.001
#> 
#> $collapseProbe
#> [1] FALSE
#> 
#> $thetaBoundWarn
#> [1] 1e-04
#> 
#> $zeroGradWarn
#> [1] TRUE
#> 
#> $ebeCheck
#> [1] FALSE
#> 
#> $ebeCheckStep
#> [1] 0.1
#> 
#> $ebeCheckTol
#> [1] 0.01
#> 
#> $ebeRestart
#> [1] FALSE
#> 
#> $maxOdeRecalc
#> [1] 5
#> 
#> $odeRecalcFactor
#> [1] 3.162278
#> 
#> $nRetries
#> [1] 3
#> 
#> $seed
#> [1] 42
#> 
#> $resetThetaCheckPer
#> [1] 0.1
#> 
#> $etaMat
#> NULL
#> 
#> $repeatGillMax
#> [1] 1
#> 
#> $stickyRecalcN
#> [1] 4
#> 
#> $outerMaxOdeRecalc
#> [1] 5
#> 
#> $outerOdeRecalcFactor
#> [1] 3.162278
#> 
#> $outerStickyRecalcN
#> [1] 4
#> 
#> $indTolRelax
#> [1] TRUE
#> 
#> $eventType
#> [1] 2
#> 
#> $eventSens
#> [1] "jump"
#> 
#> $gradProgressOfvTime
#> [1] 10
#> 
#> $addProp
#> [1] "combined2"
#> 
#> $propZero
#> [1] "focei"
#> 
#> $badSolveObjfAdj
#> [1] 100
#> 
#> $compress
#> [1] FALSE
#> 
#> $rxControl
#> $scale
#> NULL
#> 
#> $method
#> liblsoda 
#>        2 
#> 
#> $atol
#> [1] 1e-08
#> 
#> $rtol
#> [1] 1e-06
#> 
#> $maxsteps
#> [1] 500000
#> 
#> $hmin
#> [1] 0
#> 
#> $hmax
#> [1] NA
#> 
#> $hini
#> [1] 0
#> 
#> $maxordn
#> [1] 12
#> 
#> $maxords
#> [1] 5
#> 
#> $covsInterpolation
#> locf 
#>    1 
#> 
#> $addCov
#> [1] TRUE
#> 
#> $returnType
#> rxSolve 
#>       0 
#> 
#> $sigma
#> NULL
#> 
#> $sigmaDf
#> NULL
#> 
#> $nCoresRV
#> [1] 1
#> 
#> $sigmaIsChol
#> [1] FALSE
#> 
#> $sigmaSeparation
#> [1] "auto"
#> 
#> $sigmaXform
#> identity 
#>        4 
#> 
#> $nDisplayProgress
#> [1] 10000
#> 
#> $amountUnits
#> [1] NA
#> 
#> $timeUnits
#> [1] "hours"
#> 
#> $addDosing
#> [1] FALSE
#> 
#> $stateTrim
#> [1] Inf
#> 
#> $updateObject
#> [1] FALSE
#> 
#> $omega
#> NULL
#> 
#> $omegaDf
#> NULL
#> 
#> $omegaIsChol
#> [1] FALSE
#> 
#> $omegaSeparation
#> [1] "auto"
#> 
#> $omegaXform
#> variance 
#>        6 
#> 
#> $nSub
#> [1] 1
#> 
#> $thetaMat
#> NULL
#> 
#> $thetaDf
#> NULL
#> 
#> $thetaIsChol
#> [1] FALSE
#> 
#> $nStud
#> [1] 1
#> 
#> $dfSub
#> [1] 0
#> 
#> $dfObs
#> [1] 0
#> 
#> $seed
#> NULL
#> 
#> $nsim
#> NULL
#> 
#> $minSS
#> [1] 10
#> 
#> $maxSS
#> [1] 10000
#> 
#> $strictSS
#> [1] 1
#> 
#> $infSSstep
#> [1] 12
#> 
#> $istateReset
#> [1] TRUE
#> 
#> $subsetNonmem
#> [1] TRUE
#> 
#> $hmaxSd
#> [1] 0
#> 
#> $maxAtolRtolFactor
#> [1] 0.1
#> 
#> $from
#> NULL
#> 
#> $to
#> NULL
#> 
#> $by
#> NULL
#> 
#> $length.out
#> NULL
#> 
#> $iCov
#> NULL
#> 
#> $keep
#> NULL
#> 
#> $keepF
#> character(0)
#> 
#> $drop
#> NULL
#> 
#> $warnDrop
#> [1] TRUE
#> 
#> $omegaLower
#> [1] -Inf
#> 
#> $omegaUpper
#> [1] Inf
#> 
#> $sigmaLower
#> [1] -Inf
#> 
#> $sigmaUpper
#> [1] Inf
#> 
#> $thetaLower
#> [1] -Inf
#> 
#> $thetaUpper
#> [1] Inf
#> 
#> $indLinPhiM
#> [1] 0
#> 
#> $indLinPhiTol
#> [1] 1e-07
#> 
#> $indLinMatExpType
#> Al-Mohy 
#>       3 
#> 
#> $indLinMatExpOrder
#> [1] 6
#> 
#> $idFactor
#> [1] TRUE
#> 
#> $mxhnil
#> [1] 0
#> 
#> $hmxi
#> [1] 0
#> 
#> $warnIdSort
#> [1] TRUE
#> 
#> $ssAtol
#> [1] 1e-07
#> 
#> $ssRtol
#> [1] 1e-05
#> 
#> $safeZero
#> [1] 1
#> 
#> $sumType
#> pairwise 
#>        1 
#> 
#> $prodType
#> long double 
#>           1 
#> 
#> $resample
#> NULL
#> 
#> $resampleID
#> [1] TRUE
#> 
#> $maxwhile
#> [1] 100000
#> 
#> $cores
#> [1] 0
#> 
#> $atolSens
#> [1] 1e-08
#> 
#> $rtolSens
#> [1] 1e-06
#> 
#> $ssAtolSens
#> [1] 1e-07
#> 
#> $ssRtolSens
#> [1] 1e-05
#> 
#> $simVariability
#> [1] NA
#> 
#> $nLlikAlloc
#> NULL
#> 
#> $useStdPow
#> [1] 0
#> 
#> $naTimeHandle
#> ignore 
#>      1 
#> 
#> $addlKeepsCov
#> [1] FALSE
#> 
#> $addlDropSs
#> [1] TRUE
#> 
#> $ssAtDoseTime
#> [1] TRUE
#> 
#> $ss2cancelAllPending
#> [1] FALSE
#> 
#> $naInterpolation
#> locf 
#>    1 
#> 
#> $keepInterpolation
#> na 
#>  2 
#> 
#> $safeLog
#> [1] 1
#> 
#> $safePow
#> [1] 1
#> 
#> $ssSolved
#> [1] TRUE
#> 
#> $linCmtSensType
#> auto 
#>  100 
#> 
#> $linCmtSensH
#> [1] 1e-04
#> 
#> $linCmtGillFtol
#> [1] 0
#> 
#> $linCmtGillK
#> [1] 20
#> 
#> $linCmtGillStep
#> [1] 4
#> 
#> $linCmtGillRtol
#> [1] 1.490116e-08
#> 
#> $linCmtShiErr
#> [1] 1.490116e-08
#> 
#> $linCmtShiMax
#> [1] 20
#> 
#> $linCmtScale
#> [1] 0 0 0 0 0 0 0
#> 
#> $linCmtHcmt
#> [1] 1
#> 
#> $linCmtHmeanI
#> geometric 
#>         2 
#> 
#> $linCmtHmeanO
#> geometric 
#>         2 
#> 
#> $linCmtSuspect
#> [1] 1e-06
#> 
#> $linCmtForwardMax
#> [1] 2
#> 
#> $indOwnAlloc
#> [1] -1
#> 
#> $maxExtra
#> [1] 1000
#> 
#> $tolFactor
#> NULL
#> 
#> $serializeFile
#> NULL
#> 
#> $dense
#> [1] FALSE
#> 
#> $cvodeLinSolver
#> dense 
#>     1 
#> 
#> $stiff2
#> [1] 0
#> 
#> $autoSwitchMaxStiff
#> [1] 10
#> 
#> $autoSwitchMaxNonstiff
#> [1] 3
#> 
#> $autoSwitchStiffFirst
#> [1] 0
#> 
#> $autoSwitchNonstifftol
#> [1] 0.9
#> 
#> $autoSwitchStifftol
#> [1] 0.9
#> 
#> $autoSwitchDtfac
#> [1] 2
#> 
#> $autoSwitchSwitchMax
#> [1] 5
#> 
#> $useLinCmt
#> [1] FALSE
#> 
#> $file
#> NULL
#> 
#> $chunkSize
#> NULL
#> 
#> $parallel
#> [1] 0
#> 
#> $.zeros
#> NULL
#> 
#> $zeroVarParamHandle
#> [1] "warn"
#> 
#> $indLinStepSearch
#> [1] 1
#> 
#> $indLinMaxIter
#> [1] 20
#> 
#> $indLinRichardson
#> [1] 2
#> 
#> $indLinIteration
#> [1] 3
#> 
#> $indLinJac
#> [1] 0
#> 
#> $indLinForcing
#> [1] 1
#> 
#> $usePrior
#> [1] NA
#> 
#> $priorPdRetry
#> [1] 10
#> 
#> $priorOmega
#> NULL
#> 
#> $priorOmegaEl
#> NULL
#> 
#> $priorSigmaEl
#> NULL
#> 
#> $linCmtSensPhi
#> [1] 2
#> 
#> $nonmem
#> [1] FALSE
#> 
#> $tieOrder
#> [1] "evid"
#> 
#> $rateAtDoseTime
#> [1] FALSE
#> 
#> $durAtDoseTime
#> [1] FALSE
#> 
#> $resetCancelsPending
#> [1] TRUE
#> 
#> $ssMethod
#> [1] 1
#> 
#> $doseAtRecord
#> [1] FALSE
#> 
#> $addlCovAtTime
#> [1] TRUE
#> 
#> $gpuBackend
#> [1] "auto"
#> 
#> $gpuDevice
#> NULL
#> 
#> $gpuPrecision
#> [1] "double"
#> 
#> $gpuBatch
#> [1] 16384
#> 
#> $.simNames
#> $.simNames[[1]]
#> NULL
#> 
#> $.simNames[[2]]
#> NULL
#> 
#> 
#> $ssCmt
#> NULL
#> 
#> $checkModeledRateDur
#> [1] TRUE
#> 
#> $addlDropPastObs
#> [1] TRUE
#> 
#> $compileCores
#> NULL
#> 
#> $lsodaSensBlock
#> [1] FALSE
#> 
#> $band
#> [1] "auto"
#> 
#> $ssReset
#> [1] FALSE
#> 
#> attr(,"class")
#> [1] "rxControl"
#> attr(,"nlmixr2estSigdigTol")
#> [1] "rtol"       "atol"       "rtolSens"   "atolSens"   "ssRtol"    
#> [6] "ssAtol"     "ssRtolSens" "ssAtolSens"
#> 
#> $genRxControl
#> [1] TRUE
#> 
#> $skipCov
#> NULL
#> 
#> $fallbackFD
#> [1] FALSE
#> 
#> $shi21maxOuter
#> [1] 0
#> 
#> $shi21maxInner
#> [1] 20
#> 
#> $shi21maxInnerCov
#> [1] 20
#> 
#> $shi21maxFD
#> [1] 20
#> 
#> $shi21hMax
#> [1] 2
#> 
#> $shi21hMin
#> [1] 1e-04
#> 
#> $smatPer
#> [1] 0.6
#> 
#> $sdLowerFact
#> [1] 0.001
#> 
#> $zeroGradFirstReset
#> [1] TRUE
#> 
#> $zeroGradRunReset
#> [1] TRUE
#> 
#> $zeroGradBobyqa
#> [1] TRUE
#> 
#> $freezeFlatTheta
#> [1] FALSE
#> 
#> $mceta
#> [1] -2
#> 
#> $mcetaOpt
#> [1] FALSE
#> 
#> $mcetaTrace
#> [1] FALSE
#> 
#> $warm
#> [1] 1
#> 
#> $nAGQ
#> [1] 0
#> 
#> $agqHi
#> [1] Inf
#> 
#> $agqLow
#> [1] -Inf
#> 
#> $agqRule
#> [1] "hermite"
#> 
#> $agqNsd
#> [1] 3
#> 
#> $agqGrid
#>  nr  ns  r0  r1 
#> 3.0 2.0 0.6 0.9 
#> 
#> $agqCenter
#> [1] "mode"
#> 
#> $agqCheck
#> [1] FALSE
#> 
#> $agqCheckTol
#> [1] 0.1
#> 
#> $agqRefine
#> [1] FALSE
#> 
#> $agqRefineMax
#> [1] 9
#> 
#> $sensMethod
#> [1] "default"
#> 
#> $linCmtSensCarry
#> [1] "auto"
#> 
#> $boundedTransform
#> [1] TRUE
#> 
#> $sigmaSkip
#> [1] TRUE
#> 
#> $muRefExt
#> [1] TRUE
#> 
#> $atolCheck
#> [1] TRUE
#> 
#> $adjointGrad
#> [1] FALSE
#> 
#> $zeroTheta
#> [1] 0.001
#> 
#> $zeroThetaStep
#> [1] 100
#> 
#> $covSaNBurn
#> [1] 100
#> 
#> $covSaNEm
#> [1] 100
#> 
#> $covSaNCov
#> [1] 500
#> 
#> $covSaSeed
#> [1] 99
#> 
#> $covSaWarmStart
#> [1] TRUE
#> 
#> $covSaAutoStop
#> [1] TRUE
#> 
#> $covImpNIter
#> [1] 1
#> 
#> $covImpIsample
#> [1] 300
#> 
#> $covImpSeed
#> [1] 42
#> 
#> $covImpCrossLegs
#> [1] 2
#> 
#> $impCov
#> [1] TRUE
#> 
#> $isample
#> [1] 300
#> 
#> $nIter
#> [1] 100
#> 
#> $mapIter
#> [1] 1
#> 
#> $nBurn
#> [1] 0
#> 
#> $burnFreezeOmega
#> [1] FALSE
#> 
#> $gamma
#> [1] 1
#> 
#> $gammaMethod
#> [1] "auto"
#> 
#> $gammaRule
#> [1] "target"
#> 
#> $df
#> [1] 0
#> 
#> $auto
#> [1] TRUE
#> 
#> $autoNonmemSparse
#> [1] FALSE
#> 
#> $autoDfPatience
#> [1] 2
#> 
#> $iscaleMin
#> [1] 0.1
#> 
#> $iscaleMax
#> [1] 10
#> 
#> $iaccept
#> [1] 0.4
#> 
#> $nConvWindow
#> [1] 20
#> 
#> $impSeed
#> [1] 42
#> 
#> $qr
#> [1] FALSE
#> 
#> $qrShift
#> [1] TRUE
#> 
#> $qrRefresh
#> [1] TRUE
#> 
#> $qrScramble
#> [1] "none"
#> 
#> $proposal
#> [1] "auto"
#> 
#> $propMixScale
#> [1] 1 9
#> 
#> $propMixWeight
#> [1] 0.9 0.1
#> 
#> $sir
#> [1] FALSE
#> 
#> $sirSample
#> [1] 30
#> 
#> $covNewtonWarn
#> [1] 1
#> 
#> $covCrossLegs
#> [1] 2
#> 
#> $est
#> [1] "npag"
#> 
#> $points
#> [1] NA
#> 
#> $cycles
#> [1] 100
#> 
#> $dfScan
#> [1] -1
#> 
#> $npCores
#> [1] NA
#> 
#> $gammaOptimize
#> [1] TRUE
#> 
#> $residOptimize
#> [1] "alternate"
#> 
#> $muExpand
#> [1] FALSE
#> 
#> $nonMuThetaOpt
#> [1] "newton"
#> 
#> $gridWidth
#> [1] 4
#> 
#> $gridBounds
#> [1] "auto"
#> 
#> attr(,"class")
#> [1] "impmapControl"
```
