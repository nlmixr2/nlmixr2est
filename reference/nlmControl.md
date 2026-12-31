# nlmixr2 defaults controls for nlm

nlmixr2 defaults controls for nlm

## Usage

``` r
nlmControl(
  typsize = NULL,
  fscale = 1,
  print.level = 0,
  ndigit = NULL,
  gradtol = NULL,
  stepmax = NULL,
  steptol = NULL,
  iterlim = 10000,
  check.analyticals = FALSE,
  returnNlm = FALSE,
  stopFile = NULL,
  maxTime = NULL,
  solveType = c("hessian", "grad", "fun"),
  stickyRecalcN = 4,
  maxOdeRecalc = 5,
  odeRecalcFactor = 10^(0.5),
  indTolRelax = TRUE,
  eventType = c("central", "forward"),
  shiErr = (.Machine$double.eps)^(1/3),
  shi21maxFD = 20L,
  optimHessType = c("central", "forward"),
  hessErr = (.Machine$double.eps)^(1/3),
  shi21maxHess = 20L,
  censOption = c("gauss", "laplace"),
  eventSens = c("jump", "fd"),
  linCmtSensCarry = c("auto", "none"),
  sensMethod = c("default", "forward"),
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
  addProp = c("combined2", "combined1"),
  propZero = c("focei", "legacy"),
  calcTables = TRUE,
  compress = FALSE,
  covMethod = c("r", "nlm", ""),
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

- typsize:

  an estimate of the size of each parameter at the minimum.

- fscale:

  an estimate of the size of `f` at the minimum.

- print.level:

  this argument determines the level of printing which is done during
  the minimization process. The default value of `0` means that no
  printing occurs, a value of `1` means that initial and final details
  are printed and a value of 2 means that full tracing information is
  printed.

- ndigit:

  the number of significant digits in the function `f`.

- gradtol:

  a positive scalar giving the tolerance at which the scaled gradient is
  considered close enough to zero to terminate the algorithm. The scaled
  gradient is a measure of the relative change in `f` in each direction
  `p[i]` divided by the relative change in `p[i]`.

- stepmax:

  a positive scalar which gives the maximum allowable scaled step
  length. `stepmax` is used to prevent steps which would cause the
  optimization function to overflow, to prevent the algorithm from
  leaving the area of interest in parameter space, or to detect
  divergence in the algorithm. `stepmax` would be chosen small enough to
  prevent the first two of these occurrences, but should be larger than
  any anticipated reasonable step.

- steptol:

  A positive scalar providing the minimum allowable relative step
  length.

- iterlim:

  a positive integer specifying the maximum number of iterations to be
  performed before the program is terminated.

- check.analyticals:

  a logical scalar specifying whether the analytic gradients and
  Hessians, if they are supplied, should be checked against numerical
  derivatives at the initial parameter values. This can help detect
  incorrectly formulated gradients or Hessians.

- returnNlm:

  is a logical that allows a return of the \`nlm\` object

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

- solveType:

  controls whether \`nlm\` uses nlmixr2's analytical gradients
  (event-related parameters like lag time/duration/rate/F use Shi2021
  finite differences instead): \`"hessian"\` builds a Hessian from the
  analytical gradient via finite differences, \`"gradient"\` supplies
  the gradient and lets \`nlm\` compute the finite-difference Hessian,
  and \`"fun"\` lets \`nlm\` compute both by finite differences.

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

- optimHessType:

  Hessian type for numeric-difference individual Hessians in generalized
  log-likelihood estimation: "central" (matches R's \`optimHess()\`,
  default) or "forward" (faster). The integer code a control stores is
  accepted too: 1 (central) or 3 (forward) in \`foceiControl()\`, 2
  (central) or 1 (forward) in the nlm-family controls.

- hessErr:

  This represents the epsilon when optimizing the Hessian step size
  using the Shi2021 method.

- shi21maxHess:

  Maximum number of times to optimize the best step size for the hessian
  calculation

- censOption:

  Treatment of the second derivative for censored (M2/M3/M4/BLQ)
  observations in the FOCEI family. `"gauss"` (the default) keeps the
  historic uncensored Gauss-Newton curvature, matching common PMx tools;
  `"laplace"` uses the exact censored second derivative of the objective
  (a proper Laplace inner Hessian and analytic covariance). Accepted by
  `saemControl`/`nlmControl` for a uniform interface but inert there –
  SAEM (stochastic EM) has no Laplace inner Hessian, and NLM uses a
  finite-difference Hessian that already reflects censoring exactly.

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

- linCmtSensCarry:

  use the linCmt() sensitivity carry for a theta on a covariate-driven
  linCmt() parameter ("auto", the default) or keep the standard gradient
  ("none"); see \`foceiControl()\`'s argument of the same name.

- sensMethod:

  Method used to compute the ODE parameter sensitivities. \`"forward"\`
  uses the classic variational (forward) sensitivity ODEs; \`"default"\`
  is the same thing.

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

- calcTables:

  This boolean is to determine if the foceiFit will calculate tables. By
  default this is `TRUE`

- compress:

  Should the object have compressed items

- covMethod:

  "r" uses nlmixr2's \`nlmixr2Hess()\` for the hessian, or "nlm" uses a
  Hessian built from nlmixr2's analytical gradient (central differences
  over \`nlmixr2Gill83()\` steps) with \`solveType\` \`"hessian"\` or
  \`"grad"\`, and \`stats::nlm(.., hessian=TRUE)\`'s with \`"fun"\`;
  defaults to "nlm" when using nlmixr2's hessian/gradient for solving.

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

  additional arguments to be passed to `f`.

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

nlm control object

## Author

Matthew L. Fidler

## Examples

``` r
# \donttest{
# A logit regression example with emax model

dsn <- data.frame(i = 1:1000)
dsn$time <- exp(rnorm(1000))
dsn$DV <- rbinom(1000, 1, exp(-1 + dsn$time) / (1 + exp(-1 + dsn$time)))

mod <- function() {
  ini({
    E0 <- 0.5
    Em <- 0.5
    E50 <- 2
    g <- fix(2)
  })
  model({
    v <- E0 + Em * time^g / (E50^g + time^g)
    ll(bin) ~ DV * v - log(1 + exp(v))
  })
}

fit2 <- nlmixr(mod, dsn, est = "nlm")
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

print(fit2)
#> ── nlmixr² log-likelihood nlm ──
#> 
#>          OBJF      AIC      BIC Log-likelihood Condition#(Cov) Condition#(Cor)
#> lPop -697.539 1146.338 1161.061       -570.169        562.4522         75.8186
#> 
#> ── Time (sec $time): ──
#> 
#>              setup   optimize covariance preprocess postprocess table compress
#> elapsed 0.06512812 0.08761746 1.6846e-05      0.046       0.007 0.019        0
#>              other
#> elapsed 0.06023757
#> 
#> ── ($parFixed or $parFixedDf): ──
#> 
#>       Est.    SE  %RSE Back-transformed(95%CI)
#> E0  -0.611 0.120  19.7 -0.611 (-0.847, -0.376)
#> Em    5.76  1.43  24.8       5.76 (2.96, 8.57)
#> E50   3.10 0.739  23.8       3.10 (1.65, 4.55)
#> g     2.00 FIXED FIXED                    2.00
#>  
#>   Covariance Type ($covMethod): r (nlm)
#>   Some strong fixed parameter correlations exist ($cor) :
#>      cor:Em,E0 cor:E50,E0 cor:E50,Em 
#>     0.406      0.630      0.933  
#>  
#> 
#>   Censoring ($censInformation): No censoring
#>   Minimization message ($message):  
#>     relative gradient is close to zero, current iterate is probably solution 
#> 
#> ── Fit Data (object is a modified tibble): ──
#> # A tibble: 1,000 × 5
#>   ID      TIME    DV  IPRED      v
#>   <fct>  <dbl> <dbl>  <dbl>  <dbl>
#> 1 1     0.0358     0 -0.434 -0.610
#> 2 1     0.0521     0 -0.434 -0.610
#> 3 1     0.0610     1 -1.04  -0.609
#> # ℹ 997 more rows

# you can also get the nlm output with fit2$nlm

fit2$nlm
#> $minimum
#> [1] 570.169
#> 
#> $estimate
#>         E0         Em        E50 
#> -0.6112569  5.7638022  3.0996128 
#> 
#> $gradient
#> [1]  0.173879997 -0.004503373 -0.027775372
#> 
#> $code
#> [1] 1
#> 
#> $iterations
#> [1] 7
#> 
#> $hessian
#>            E0        Em        E50
#> E0  790.96223  92.76226 -62.135099
#> Em   92.76226  25.93320 -14.082083
#> E50 -62.13510 -14.08208   8.406477
#> 
#> $scaleC
#> [1] 2.0 2.0 0.5
#> 
#> $estimate.scaled
#>        E0        Em       E50 
#> -1.555628  1.631901  3.199226 
#> 
#> $cov.scaled
#>              E0         Em        E50
#> E0  0.003610189 0.01744237 0.05590265
#> Em  0.017442367 0.51095734 0.98485097
#> E50 0.055902646 0.98485097 2.18192116
#> 
#> $r
#>            E0        Em        E50
#> E0  790.96223  92.76226 -62.135099
#> Em   92.76226  25.93320 -14.082083
#> E50 -62.13510 -14.08208   8.406477
#> 

# The nlm control has been modified slightly to include
# extra components and name the parameters
# }
```
