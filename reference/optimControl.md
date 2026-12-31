# nlmixr2 optim defaults

nlmixr2 optim defaults

## Usage

``` r
optimControl(
  method = c("Nelder-Mead", "BFGS", "CG", "L-BFGS-B", "SANN", "Brent"),
  trace = 0,
  fnscale = 1,
  parscale = 1,
  ndeps = 0.001,
  maxit = 10000,
  abstol = NULL,
  reltol = NULL,
  alpha = 1,
  beta = 0.5,
  gamma = 2,
  REPORT = NULL,
  warn.1d.NelderMead = TRUE,
  type = NULL,
  lmm = 5,
  factr = NULL,
  pgtol = 0,
  temp = 10,
  tmax = 10,
  stickyRecalcN = 4,
  maxOdeRecalc = 5,
  odeRecalcFactor = 10^(0.5),
  indTolRelax = TRUE,
  eventType = c("central", "forward"),
  shiErr = (.Machine$double.eps)^(1/3),
  shi21maxFD = 20L,
  solveType = c("grad", "fun"),
  useColor = NULL,
  printNcol = NULL,
  print = 1L,
  normType = c("rescale2", "mean", "rescale", "std", "len", "constant"),
  scaleType = c("nlmixr2", "norm", "mult", "multAdd"),
  scaleCmax = 1e+05,
  scaleCmin = 1e-05,
  scaleC = NULL,
  scaleTo = 1,
  gradTo = 1,
  rxControl = NULL,
  optExpression = TRUE,
  sumProd = FALSE,
  literalFix = TRUE,
  literalFixRes = TRUE,
  returnOptim = FALSE,
  stopFile = NULL,
  maxTime = NULL,
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  eventSens = c("jump", "fd"),
  sensMethod = c("default", "forward"),
  calcTables = TRUE,
  compress = FALSE,
  covMethod = c("r", "optim", ""),
  adjObf = TRUE,
  aboveStartTol = 0.01,
  ci = 0.95,
  sigdig = 3,
  sigdigTable = NULL,
  boundedTransform = TRUE,
  ...,
  corWarn = 0.95,
  thetaBoundWarn = 1e-04,
  zeroGradWarn = TRUE,
  condWarn = 1000
)
```

## Arguments

- method:

  The method to be used. See ‘Details’. Can be abbreviated.

- trace:

  Non-negative integer. If positive, tracing information on the progress
  of the optimization is produced. Higher values may produce more
  tracing information: for method \`"L-BFGS-B"\`, there are six levels
  of tracing. See \`optim()\` for more information

- fnscale:

  An overall scaling to be applied to the value of \`fn\` and \`gr\`
  during optimization. If negative, turns the problem into a
  maximization problem. Optimization is performed on \`fn(par)/fnscale\`

- parscale:

  A vector of scaling values for the parameters. Optimization is
  performed on \`par/parscale\` and these should be comparable in the
  sense that a unit change in any element produces about a unit change
  in the scaled value. Not used (nor needed) for \`method = "Brent"\`

- ndeps:

  A vector of step sizes for the finite-difference approximation to the
  gradient, on \`par/parscale\` scale. Defaults to \`1e-3\`

- maxit:

  The maximum number of iterations. Defaults to \`100\` for the
  derivative-based methods, and \`500\` for \`"Nelder-Mead"\`.

- abstol:

  The absolute convergence tolerance. Only useful for non-negative
  functions, as a tolerance for reaching zero.

- reltol:

  Relative convergence tolerance. The algorithm stops if it is unable to
  reduce the value by a factor of \`reltol \* (abs(val) + reltol)\` at a
  step

- alpha:

  Reflection factor for the \`"Nelder-Mead"\` method.

- beta:

  Contraction factor for the \`"Nelder-Mead"\` method

- gamma:

  Expansion factor for the \`"Nelder-Mead"\` method

- REPORT:

  The frequency of reports for the \`"BFGS"\`, \`"L-BFGS-B"\` and
  \`"SANN"\` methods if \`control\$trace\` is positive. Defaults to
  every 10 iterations for \`"BFGS"\` and \`"L-BFGS-B"\`, or every 100
  temperatures for \`"SANN"\`

- warn.1d.NelderMead:

  a logical indicating if the (default) \`"Nelder-Mead"\` method should
  signal a warning when used for one-dimensional minimization. As the
  warning is sometimes inappropriate, you can suppress it by setting
  this option to \`FALSE\`

- type:

  for the conjugate-gradients method. Takes value \`1\` for the
  Fletcher-Reeves update, \`2\` for Polak-Ribiere and \`3\` for
  Beale-Sorenson.

- lmm:

  is an integer giving the number of BFGS updates retained in the
  \`"L-BFGS-B"\` method, It defaults to \`5\`

- factr:

  controls the convergence of the \`"L-BFGS-B"\` method. Convergence
  occurs when the reduction in the objective is within this factor of
  the machine tolerance. \`NULL\` (default) uses \`10^(-sigdig-2) /
  .Machine\$double.eps\` (at least 1), two orders tighter than
  \`sigdig\`, as \`foceiControl(lbfgsFactr=)\` does.

- pgtol:

  helps control the convergence of the \`"L-BFGS-B"\` method. It is a
  tolerance on the projected gradient in the current search direction.
  This defaults to zero, when the check is suppressed

- temp:

  controls the \`"SANN"\` method. It is the starting temperature for the
  cooling schedule. Defaults to \`10\`.

- tmax:

  is the number of function evaluations at each temperature for the
  \`"SANN"\` method. Defaults to \`10\`.

- stickyRecalcN:

  The number of bad ODE solves before reducing the atol/rtol for the
  rest of the problem.

- maxOdeRecalc:

  Maximum number of times to reduce the ODE tolerances and try to
  resolve the system if there was a bad ODE solve.

- odeRecalcFactor:

  The ODE recalculation factor when ODE solving goes bad, this is the
  factor the rtol/atol is reduced

- indTolRelax:

  When \`TRUE\` (default), only subjects whose ODE solve produced
  NaN/Inf have their tolerances relaxed, and the relaxed tolerance
  persists across optimizer calls (sticky). When \`FALSE\`, all subjects
  have their tolerances relaxed on each retry and tolerances are reset
  afterward.

- eventType:

  Event gradient type for dosing events; Can be "central" or "forward".
  The integer code a control stores is accepted too: 2 (central) or 3
  (forward) in \`foceiControl()\`, 2 (central) or 1 (forward) in the
  nlm-family controls.

- shiErr:

  This represents the epsilon when optimizing the ideal step size for
  numeric differentiation using the Shi2021 method

- shi21maxFD:

  The maximum number of steps for the optimization of the forward
  difference step size when using dosing events (lag time, modeled
  duration/rate and bioavailability)

- solveType:

  controls whether \`optim\` uses nlmixr2's analytical gradients
  (event-related parameters like lag time/duration/rate/F use Shi2021
  finite differences instead). \`"gradient"\` supplies the gradient and
  lets \`optim\` compute the finite-difference Hessian; \`"fun"\` lets
  \`optim\` compute both by finite differences. Only applies to the
  gradient-based methods: "BFGS", "CG", "L-BFGS-B".

- useColor:

  Logical (or \`NULL\`) emit ANSI bold/color escapes in the iteration
  print. \`NULL\` (default) defers to \[crayon::has_color()\].

- printNcol:

  Integer (or \`NULL\`) parameter columns per row before wrapping.
  \`NULL\` (default) uses \`floor((getOption("width") - 23) / 12)\`.

- print:

  Either a scalar print-frequency (\`0\` = suppress, \`1\` (default) =
  every evaluation, \`N\` = every Nth), OR a pre-built
  \[iterPrintControl()\] object. Equivalent to \`iterPrintControl(every
  = print, ncol = printNcol, useColor = useColor)\`.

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

- scaleC:

  Scaling constant used with `scaleType="nlmixr2"`; when not specified,
  chosen by parameter type to keep gradient sizes similar on a log
  scale: \`1\` for exp()-transformed/power/boxCox/ yeoJohnson
  parameters, \`0.5\*abs(est)\` for additive/proportional/ lognormal
  error parameters, \`abs(1/digamma(est+1))\` for factorials, and
  \`log(abs(est))\*abs(est)\` for log-scale parameters. May be set
  explicitly per parameter if these defaults don't apply well.

- scaleTo:

  Scale the initial parameter estimate to this value. By default this
  is 1. When zero or below, no scaling is performed.

- gradTo:

  this is the factor that the gradient is scaled to before optimizing.
  This only works with scaleType="nlmixr2".

- rxControl:

  \`rxode2\` ODE solving options during fitting, created with
  \`rxControl()\`. The solver's adaptive steps set the objective's noise
  floor, which grows with \`rtol\` and the number of observations. For a
  non-stiff model, \`rxControl(method = "dop853")\` gives a much
  smoother objective than the default \`"liblsoda"\` at the same
  \`rtol\`.

- optExpression:

  Optimize the rxode2 expression to speed up calculation. By default
  this is turned on.

- sumProd:

  Is a boolean indicating if the model should change multiplication to
  high precision multiplication and sums to high precision sums using
  the PreciseSums package. By default this is `FALSE`.

- literalFix:

  boolean, substitute fixed population values as literals and re-adjust
  ui and parameter estimates after optimization; Default is \`TRUE\`.

- literalFixRes:

  boolean, substitute fixed population values as literals and re-adjust
  ui and parameter estimates after optimization; Default is \`TRUE\`.

- returnOptim:

  logical; when TRUE this will return the optim list instead of the
  nlmixr2 fit object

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

- sensMethod:

  Method used to compute the ODE parameter sensitivities. \`"forward"\`
  uses the classic variational (forward) sensitivity ODEs; \`"default"\`
  is the same thing.

- calcTables:

  This boolean is to determine if the foceiFit will calculate tables. By
  default this is `TRUE`

- compress:

  Should the object have compressed items

- covMethod:

  allows selection of "r", which uses nlmixr2's \`nlmixr2Hess()\` for
  the hessian calculation or "optim" which uses the hessian from
  \`stats::optim(.., hessian=TRUE)\`

- adjObf:

  is a boolean to indicate if the objective function should be adjusted
  to be closer to NONMEM's default objective function. By default this
  is `TRUE`

- aboveStartTol:

  Warn (in \`\$runInfo\`) when the final objective is above the
  objective at the initial estimates by more than this fraction of its
  magnitude (at least 0.1 objective units). Use \`NA\` or \`Inf\` to
  disable.

- ci:

  Confidence level for some tables. By default this is 0.95 or 95%
  confidence.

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

- sigdigTable:

  Significant digits in the final output table. If not specified
  (\`NULL\`), it defaults to \`sigdig\`.

- boundedTransform:

  When \`TRUE\` (default), bounded parameters are transformed for
  unbounded optimization methods and back-transformed for final
  estimates. \`FALSE\` optimizes on the original scale with bounds
  passed to the optimizer. \`NA\` transforms for optimization but skips
  the final back-transform.

- ...:

  Further arguments to be passed to `fn` and `gr`.

- corWarn:

  warn when two estimates' correlation is at least this in absolute
  value after the covariance step; `NA` or `Inf` turns the warning off.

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

- condWarn:

  warn when the condition number of the covariance's correlation matrix
  exceeds this; `NA` or `Inf` turns the warning off.

## Value

optimControl object for nlmixr2

## Author

Matthew L. Fidler

## Examples

``` r
# \donttest{
# A logit regression example with emax model

dsn <- data.frame(i=1:1000)
dsn$time <- exp(rnorm(1000))
dsn$DV=rbinom(1000,1,exp(-1+dsn$time)/(1+exp(-1+dsn$time)))

mod <- function() {
 ini({
   E0 <- 0.5
   Em <- 0.5
   E50 <- 2
   g <- fix(2)
 })
 model({
   v <- E0+Em*time^g/(E50^g+time^g)
   ll(bin) ~ DV * v - log(1 + exp(v))
 })
}

fit2 <- nlmixr(mod, dsn, est="optim", optimControl(method="BFGS"))
#>  
#>  
#>  
#>  
#> ℹ parameter labels from comments are typically ignored in non-interactive mode
#> ℹ Need to run with the source intact to parse comments
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of population log-likelihood model...
#> ✔ done
#> → calculate ∂(f)/∂(θ)
#> → finding duplicate expressions in nlm llik gradient...
#> → finding duplicate expressions in nlm pred-only...
#>  
#>  
#>  
#>  
#> → calculating covariance
#> ✔ done
#> → loading into symengine environment...
#> → pruning branches (`if`/`else`) of full model...
#> ✔ done
#> → finding duplicate expressions in EBE model...
#> → compiling EBE model...
#>  
#>  
#> ✔ done
#> ℹ inner Hessian by finite differences (no second-order model for this model)
#> → Calculating residuals/tables
#> ✔ done
fit2
#> ── nlmixr² log-likelihood optim with BFGS method ──
#> 
#>           OBJF      AIC      BIC Log-likelihood Condition#(Cov) Condition#(Cor)
#> lPop -692.3413 1151.536 1166.259      -572.7679        113.5603        27.45912
#> 
#> ── Time (sec value$time): ──
#> 
#>              setup   optimize covariance preprocess postprocess table compress
#> elapsed 0.05569147 0.09287634 1.6264e-05      0.039       0.005 0.014        0
#>              other
#> elapsed 0.05841592
#> 
#> ── (value$parFixed or value$parFixedDf): ──
#> 
#>       Est.    SE  %RSE Back-transformed(95%CI)
#> E0  -0.681 0.118  17.3 -0.681 (-0.912, -0.451)
#> Em    4.32 0.603  14.0       4.32 (3.14, 5.50)
#> E50   2.35 0.377  16.1       2.35 (1.61, 3.09)
#> g     2.00 FIXED FIXED                    2.00
#>  
#>   Covariance Type (value$covMethod): r (optim)
#>   Some strong fixed parameter correlations exist (value$cor) :
#>      cor:Em,E0 cor:E50,E0 cor:E50,Em 
#>     0.111       0.572      0.791  
#>  
#> 
#>   Censoring (value$censInformation): No censoring
#> 
#> ── Fit Data (object value is a modified tibble): ──
#> # A tibble: 1,000 × 5
#>   ID      TIME    DV  IPRED      v
#>   <fct>  <dbl> <dbl>  <dbl>  <dbl>
#> 1 1     0.0429     0 -0.410 -0.680
#> 2 1     0.0693     1 -1.09  -0.678
#> 3 1     0.0743     0 -0.411 -0.677
#> # ℹ 997 more rows
# }
```
