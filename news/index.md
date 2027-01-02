# Changelog

## nlmixr2est (development version)

### Bug fixes

- The analytic covariance of a model with inter-occasion variability and
  censored data treated the censored observations as measured ones. It
  now has the censored terms
  ([\#2701](https://github.com/nlmixr2/nlmixr2est/issues/2701)).

- A residual-error parameter that the predictions, an ODE, `f()`,
  `alag()`, an initial value or the time of a switch (`t >= 5*add.sd`)
  also read (e.g. `cp <- central/v + 0.2*add.sd`, or a bias correction
  `exp(add.sd^2/2)`) had a wrong analytic gradient and analytic
  covariance with `fast = TRUE` / `covType = "analytic"`
  ([\#2699](https://github.com/nlmixr2/nlmixr2est/issues/2699)). It now
  has the derivative of a structural parameter.

- FOCEi family: an estimate that ended at an upper bound below 1, or at
  a lower bound below -1, was reported just outside that bound (by about
  1e-7 for a bound near 1, more for a large negative lower bound). With
  the current lotri such a fit could not be fitted again (“lotri syntax
  errors above”). The estimate now stays inside its bounds.

- `$etaBar`, the eta normality tests and the inter-occasion shrinkage
  counted an occasion that a subject does not have as a deviation of 0.
  Only the occasions present in the data count now; `$iov` itself is
  unchanged
  ([\#2570](https://github.com/nlmixr2/nlmixr2est/issues/2570)).

- The covariance from the exact gradient (`covGrad`, on by default with
  `fast = TRUE`) now serves models with a fixed `omega` and models with
  inter-occasion variability; both used the finite-difference covariance
  before. There the sweep Hessian and the predicted modes are used as
  well, and a residual error parameter below 0.1 is differenced with a
  step relative to itself (a small one had standard errors that were too
  small). A theta that `freezeFlatTheta = TRUE` fixed no longer costs
  the fit its exact covariance (the sweep Hessian reported the thetas
  only).

- A `saem` fit with inter-occasion variability no longer computes the
  `-2LL` while it is built (`logLik = FALSE`, the default): correcting
  the parameter count read `logLik`, which ran the quadrature over every
  per-occasion eta (with 7 occasions 19683 nodes, several minutes). It
  is computed when first asked for, with the same value.

- A [`fix()`](https://rdrr.io/r/utils/fix.html)ed or computed component
  of an additive plus proportional residual error is no longer left out
  of the analytic residual variance: `foce` with `fast = TRUE` used a
  wrong gradient, and `agq` reported wrong standard errors with
  `covMethod = "analytic"`
  ([\#2531](https://github.com/nlmixr2/nlmixr2est/issues/2531)).

- An analytic eta sensitivity that is not a number is no longer read as
  a slope of 0 (default Laplace of a `linCmt()` model returned a wrong
  objective). The subject takes finite differences and the fit says so.

- [`ar()`](https://rdrr.io/r/stats/ar.html) with two or more endpoints:
  `focei`, `foce`, `laplace`, `agq` and `impmap` stopped when one
  endpoint had [`ar()`](https://rdrr.io/r/stats/ar.html) beside another,
  and with [`ar()`](https://rdrr.io/r/stats/ar.html) on two endpoints
  used an eta gradient without the correlation. This needs the matching
  rxode2 repair, which keeps each endpoint’s previous residual; with an
  older rxode2 a model with [`ar()`](https://rdrr.io/r/stats/ar.html)
  and several endpoints now stops and asks for an update (`saem` still
  fits it).

- [`ar()`](https://rdrr.io/r/stats/ar.html) on a transformed endpoint
  (e.g. `lnorm()`): the eta gradient used the untransformed prediction,
  with `laplace` too, and with a random effect on a `linCmt()` dose
  parameter.

- [`ar()`](https://rdrr.io/r/stats/ar.html) with the FOCEi family: the
  eta gradient at an observation after a dose or `evid=2` record used
  the previous record’s prediction instead of the previous
  observation’s, so the individual estimates were off (ODE models too).

- A `linCmt()` parameter that a random effect moves differently from
  record to record, through `t`, `tad()`, `dosenum()`, `tlast()` and the
  like, or through a random effect shared by two parameters that change
  with a covariate, gave wrong individual estimates and a wrong
  objective. Such a model is now solved as ODEs, with a message. One
  rule decides this, and which dose parameters need the ODEs, for every
  estimation method (`"foceif"` as `fast = TRUE`).

- `linCmt()` with a covariate that changes within a subject: a random
  effect on a parameter with that covariate and also on one of two `f()`
  or on an initial amount lost the second part of its sensitivity, and
  beside [`ar()`](https://rdrr.io/r/stats/ar.html), a replace or a
  multiply record its sensitivity was wrong, without a message. The two
  parts are now added, or the model is solved as ODEs, with a message.
  So is a model with steady-state or `evid=2` records, which kept
  `linCmt()` with an approximate gradient. The Newton step of `saem`
  takes the ODE form of a model that changes within a subject.

- `linCmt()` with a covariate that changes within a subject: a typical
  value without a random effect had a wrong gradient in the `nlm` family
  with a proportional error, a covariate exponent
  (`cl <- exp(tcl) * WT^b`), two typical values in one parameter or a
  steady-state, replace or multiply record, and in `impmap`, `imp`,
  `its`, `qrpem`, `emvi` and `fbvi`. The gradient is now exact, or the
  model is solved as ODEs, with a message.

- `linCmt()` with a covariate that changes within a subject and a
  prediction that reads `lag0()` of the concentration gave wrong
  individual estimates and a wrong objective; such a model is now solved
  as ODEs, with a message.

- `npag` and `npb` with a mixture (`mix()`): the residual-error step
  could score one component with the solution of another, which gave
  wrong residual errors and objectives.

- `npag` and `npb`: a residual-error parameter that the model also reads
  outside the error line (`cp <- a * sd1`, or in a dose) was set to the
  spread of the residuals, which ignores that it moves the predictions;
  it is now optimized.

- `impmap`: the gradient of a residual-error parameter that also reaches
  the predictions through a dose modifier or the ODEs missed that part;
  it is now differenced.

- `npag` with a mixture and `gammaOptimize = FALSE`: the likelihood of a
  subject with many observations could underflow to 0 after the mixture
  update.

- `foceiLikLoad(combSens = TRUE)` for a model whose theta sensitivities
  are differenced now loads the separate sensitivity model; its gradient
  calls failed.

- `fo` and `foi` failed on a sensitivity that is not a number; they take
  finite differences as `focei` does.

- `foceiControl(fast = TRUE)`: the gradient of a typical value or
  covariate effect was wrong when `dosenum()`, `tlast()` or a similar
  function stood in the parameter (ODE models too): it was taken as
  constant within a subject.

- FOCEi family with `linCmt()`: a random effect on `rate()` or `dur()`
  had a sensitivity of 0, one on `f()` a wrong one for infusions given
  by their rate, and one on `alag()` none with a steady-state infusion,
  so the individual estimates and the objective were wrong or the fit
  stopped. They now equal those of the same model written as ODEs. This
  needs an rxode2 and rxode2lincmt with the dose sensitivities
  (`linCmtB(which1 = -16)`). With an rxode2lincmt that reports
  `"doseDirs"`, a covariate or an occasion on `alag()`, or an additive
  term in a dose parameter, may differ between the doses. The derivative
  is taken on the row where the dose acts, so such a covariate must not
  change between a lagged dose’s data time and the time it is given.

### `foceiLikLoad()` and fits

- Calling
  [`foceiLikLoad()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikLoad.md)
  or
  [`foceiLikUnload()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikUnload.md)
  while a fit is running (for example from an `outerOpt` function) is an
  error; it crashed R. A fit replaces a system loaded before it, so
  [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)
  after a fit now stops and asks for a reload; it crashed R or evaluated
  the fit’s problem.
- [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)
  also stops and asks for a reload after
  [`rxode2::rxSolveFree()`](https://nlmixr2.github.io/rxode2/reference/rxSolveFree.html)
  (which crashed R) or another
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  took the place of the loaded solve.

### New features

- A `laplace` / `ll()` fit of a `linCmt()` model keeps the
  finite-difference inner Hessian, and says why, where the installed
  second-order sensitivities would be silently wrong; such a fit also
  runs with `fast = FALSE` (the analytic gradient reads the same
  sensitivities): an estimated `alag()`, `rate()` or `dur()` (theta or
  eta); reset, replace, multiply or classic compartment-off records
  (nlmixr2/rxode2#2927 with nlmixr2/rxode2lincmt#58); an infusion with a
  covariate that changes within a subject (nlmixr2/rxode2lincmt#53). A
  conditional Hessian that is asked for (`flaplace`, `fagq`,
  `innerHessian` / `detHessian = "conditional"`) has no
  finite-difference route and stops for these cases.

- `laplace` without `fast` solves the subjects in parallel again when
  the data contain doses and the exact inner Hessian is used (before,
  such fits ran one subject at a time whatever `cores` was). Each thread
  solves the second-order model under its own dose-event sensitivities;
  results are identical for any number of threads. Needs rxode2 with
  `rxode2EventSensThreadShape()`; with an older rxode2 the loop stays
  serial.

- A fit that takes its models from the cache says again why the outer
  Hessian sweep is not used, and records it in `fit$env$declines`.

- Fitting the last fitted model with a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html) or `cauchy()` endpoint again
  reuses the models its tables need instead of building them again.

- A Laplace, [`t()`](https://rdrr.io/r/base/t.html), `cauchy()` or
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) fit with
  `adjointGrad = TRUE` no longer generates its inner models a second
  time at the start of the fit, which also about halves the time of an
  [`nlmixr2ObjGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ObjGrad.md)
  call on such a fit.

- `covMethod = "analytic"` on a Laplace fit (and on a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) endpoint) is declined
  with a message and the finite-difference covariance is used; with
  `fast = TRUE` it reported standard errors about ten times too small.

- Fits now give the doses a model gives itself (`bolus()`, `evid_()`,
  `infuse()`, `reset()`, …); before, they were silently ignored (needs
  the matching rxode2, which gives the dosing lines). A model that adds
  records which are no dose and no reset (`obs()`, `evid_()` with evid 0
  or 2) is refused: there is no data behind them. The records such a
  model gives count, as data records would, wherever a route asks what
  kinds of records there are. A dose that depends on a parameter or
  state is finite-differenced; no second-order or outer model without
  its derivative is used (`fast = TRUE` runs the `fast = FALSE` fit,
  said once).

- A `rate()` or `dur()` that reads a state now runs without the analytic
  outer gradient and second-order models; with `fast = TRUE` and
  `est = "laplace"` the objective and the etas were wrong, without a
  message.

- The inner exact Hessian of a `ll()` or conditional Laplace fit, and
  the full second-order outer grid of a model with modeled `f()`,
  `alag()`, `rate()` or `dur()`, solve each second-order sensitivity
  pair once.

- FOCEi reads each record’s model outputs from rxode2’s store of the
  solve instead of evaluating the model a second time, so a `linCmt()`
  objective evaluation is faster. Results are unchanged. Needs an rxode2
  whose `rxLhsStoreSet()` keeps peer-model rows and transform values.

- `est = "laplace"` (and `ll()` models) with
  `options(nlmixr2est.outerHessianSweep = TRUE)` now get the exact outer
  Hessian (the observed information of the full Laplace objective, omega
  block included) from one seeded reverse sweep over the solves, as
  `est = "focei"` already did: `outerOpt = "trust"` with
  `outerTrustHessian = "analytic"` uses it, and so does the covariance
  step (R and S). A model the sweep does not cover says why at set-up
  and keeps the finite-difference Hessian. The objective and the
  gradient are unchanged. Censored Gaussian observations (M2 / M3 / M4)
  are covered with the forward gradient as well as with
  `adjointGrad = TRUE`, and so are censored observations of transformed
  Gaussian (`lnorm`, `boxCox`, … with a fixed lambda),
  [`t()`](https://rdrr.io/r/base/t.html) and `cauchy()` endpoints
  ([\#1871](https://github.com/nlmixr2/nlmixr2est/issues/1871)). With an
  rxode2 that has `rxTBSd3()`, this Hessian and the exact gradient of
  `ll()` / Laplace fits (`fast = TRUE`) keep their precision for
  `logitNorm()` / `probitNorm()` predictions close to a bound; an older
  rxode2 differences the transform there, with an error that grows as 1
  / distance
  ([\#2337](https://github.com/nlmixr2/nlmixr2est/issues/2337)).

- A speed route that is asked for but declined (`adjointGrad`,
  `covGrad`, the outer and covariance Hessian sweeps,
  `covMethod = "analytic"`, `dropZeroSens`, `etaPolish`) now says why
  once per fit, and the reason is kept in `fit$env$declines`. Before,
  several of these declines were silent.

- The forward outer model of a `fast = TRUE` fit is now written from a
  shared expression graph, which cuts the set-up time of large models
  (warfarin PK/PD Laplace: 181 to 61.5 s). The gradient is unchanged to
  round-off, but a fit can take a slightly different optimizer path.
  `foceiControl(outerShare = FALSE)` restores the previous text. It does
  so for the log-density partials too. It needs an rxode2 with
  `.rxSens(share = )` (nlmixr2/rxode2#2221); a fit using
  `adjointGrad = TRUE` or the outer Hessian sweep, and a `linCmt()`
  model (whose repeated `linCmtB()` calls only the unshared text
  shares), keeps the unshared text.

- `est = "afoceif"` is `est = "focei"` with
  `foceiControl(adjointGrad = TRUE)` forced, as `est = "foceif"` forces
  `fast = TRUE`.

- The mu-referenced FOCE family (`mfocei`, `mfoce`, `ifocei`, …) now has
  an analytic outer Hessian for `outerOpt = "trust"`
  (`outerTrustHessian = "analytic"`/`"hybrid"`) and for `nlminb` with
  `outerTrustHessian = "analytic"`
  ([\#2177](https://github.com/nlmixr2/nlmixr2est/issues/2177)). It
  differentiates the outer gradient through the regression M-step that
  profiles the mu thetas out.

- Extended mu-referencing (already used for a theta whose sensitivities
  are a subject-constant multiple of an eta’s) now also proves the
  multiple when the two derivatives carry the same exponent written as
  different sums, such as a Michaelis-Menten `km` with a covariate
  exponent. Such a theta no longer gets its own sensitivity states.

- A `linCmt()` fit with `fast = TRUE` now warns once per session when
  the installed rxode2lincmt has no `linCmtModelHess()` (older than
  nlmixr2/rxode2lincmt#47) or the installed rxode2 has no
  `.rxLinCmtBd2()`, naming the package to update: the analytic gradient
  is then switched off and each gradient is about 30 times slower.

- A free diagonal omega that ends on its upper search bound
  (`foceiControl(diagOmegaBoundUpper = 5)`, start value x 5) is now
  named in `$runInfo` (“omega at upper bound”), as the lower bound
  already was. Without it, FOCE fits whose objective keeps falling as a
  variance grows stopped there with only the optimizer’s “relative
  convergence” message. `omegaCollapseWarn = NA` disables it. Neither
  bound message is raised for a fit whose outer optimizer ignores
  bounds, nor for an omega well past the bound.

- `est = "agq"` now accepts a
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md)
  and keeps its settings (`nAGQ`, tolerances, `maxOuterIterations`,
  `rxControl`, …) instead of silently replacing the control by the
  defaults of
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md).

- `foceiControl(adjointGrad = TRUE)` reads the dose kinds of an eta in
  `f()`, `alag()`, `rate()` or `dur()` over the records into that
  compartment, so a bolus into one compartment and an infusion into
  another (without steady state) no longer declines to the forward
  gradient
  ([\#1880](https://github.com/nlmixr2/nlmixr2est/issues/1880)).

- The Laplace `adjointGrad = TRUE` gradient covers an eta in a modeled
  `dur()` (without steady-state doses): the contracted second-order
  states get rxode2’s second-order dose jump
  ([\#1844](https://github.com/nlmixr2/nlmixr2est/issues/1844)). With an
  rxode2 whose dose copies carry a stop term quadratic in the dose, an
  eta in a modeled `rate()` is covered the same way
  ([\#2258](https://github.com/nlmixr2/nlmixr2est/issues/2258)).

- `est="saem"` accepts `ini({})` priors
  ([\#1988](https://github.com/nlmixr2/nlmixr2est/issues/1988)). The
  prior is a population likelihood penalty (`-2 log p`), so the
  mu-referenced, non-mu and residual-error M-steps and the objective all
  honor it, giving a MAP estimate. A population likelihood penalty on a
  residual-error parameter now reaches saem’s residual M-step too.
  `saemControl(priorMethod=)` picks the omega convention, as
  `foceiControl(priorMethod=)` does. Priors on omega (`invWishart()`, or
  a normal prior on an omega element) reach the omega M-step, including
  an occasion variance under every `iovMethod`; under `"collapsed"`, a
  prior on a theta split per occasion reads the copies’ shared mean
  ([\#1996](https://github.com/nlmixr2/nlmixr2est/issues/1996)). The
  prior’s curvature is added to saem’s covariance (`"linFim"`, `"fim"`,
  `"sa"`, …), so the standard errors are those of the MAP estimate; a
  sandwich covariance is left as is.

- The analytic outer gradient (`fast = TRUE`) and `adjointGrad = TRUE`
  (FOCEI and FOCE) now cover more than one estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda, and an estimated lambda next to another lambda-transformed
  endpoint; these used to fall back to the forward or finite-difference
  gradient
  ([\#2054](https://github.com/nlmixr2/nlmixr2est/issues/2054)).

- [`priorsFromFit()`](https://nlmixr2.github.io/nlmixr2est/reference/priorsFromFit.md)
  puts a `dnorm(estimate, SE)` prior from an earlier fit on each
  matching theta, residual-error parameter and Omega variance of a
  model, with `inflate=`, `exclude=`, `rse=`, `sd=` and `value=` to
  discount or replace parts of it; the applied priors are listed with
  their source, and `est=` checks them against the estimation method
  before the refit
  ([\#2078](https://github.com/nlmixr2/nlmixr2est/issues/2078)).

- Laplace/AGQ fits that use the exact inner Hessian now warn, once at
  the final estimates, naming the subjects whose `-H_i` is indefinite or
  has `lambda_min / lambda_max < 1e-8`. There the objective is ill-posed
  (-2LL goes to -Inf as `lambda_min -> 0`) and the EBE need not be a
  maximum, so FOCEi or a different parameterization is a better choice.
  Mixture fits name each subject once. Objective and estimates are
  unchanged.

- A single-endpoint `linCmt()` model now warns before estimation when
  observation records carry a CMT that `linCmt()` does not predict (the
  depot of an oral model, or a peripheral compartment); those
  observations are scored against the endpoint, so a CMT mix-up no
  longer fits silently
  ([\#2002](https://github.com/nlmixr2/nlmixr2est/issues/2002)).

- `ll()` / Laplace fits with `fast = TRUE` and censored data (`CENS` /
  `LIMIT`, M2/M3/M4) now get the analytic outer gradient when every
  endpoint is an untransformed Gaussian; they used to fall back to
  `fast = FALSE`
  ([\#1902](https://github.com/nlmixr2/nlmixr2est/issues/1902)).

- The censored `fast = TRUE` gradient also covers
  [`t()`](https://rdrr.io/r/base/t.html) / `cauchy()` endpoints with a
  fixed df and transformed endpoints (`lnorm`, `boxCox`, `yeoJohnson`,
  `logitNorm`, `probitNorm`, …) with a fixed lambda, alone or mixed with
  Gaussian endpoints, and models that mix these with other `ll()`
  endpoints (`pois()`, …), whose censored rows stay uncensored as in the
  objective
  ([\#1911](https://github.com/nlmixr2/nlmixr2est/issues/1911)).

- AGQ fits with a finite `agqLow`/`agqHi` now get the analytic outer
  gradient (`fast = TRUE`): a node whose log-weight is clamped counts as
  a constant. They used to fall back to finite differences
  ([\#1835](https://github.com/nlmixr2/nlmixr2est/issues/1835)).

- Fitting now warns when a `logitNorm()`/`probitNorm()` endpoint (alone
  or with
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md))
  has uncensored observed DV on or outside its bounds, where the
  transform is `NaN`, e.g. `2 DV outside (0, 1) on logit endpoint 'p'`
  ([\#1674](https://github.com/nlmixr2/nlmixr2est/issues/1674)).

- The exact outer Hessian of `outerOpt = "trust"` (main’s and the
  one-sweep one, `options(nlmixr2est.outerHessianSweep = TRUE)`) now
  serves AGQ with a finite `agqLow`/`agqHi`, and with the option the
  covariance takes its R from the sweep too. These fits used to have no
  exact Hessian
  ([\#1835](https://github.com/nlmixr2/nlmixr2est/issues/1835)).

- `options(nlmixr2est.outerHessianSweep = TRUE)` now also serves a fit
  on any error-controlled ODE solver (`dop853`, `lsoda`, `ros4`,
  `cvode`, a composite such as `dop853+ros4`, …), not only `liblsoda`:
  the sweep solves its own model by `liblsoda` at the fit’s tolerances.
  A fixed-step or GPU solver keeps the existing Hessian
  ([\#1824](https://github.com/nlmixr2/nlmixr2est/issues/1824)).

- A `logitNorm()`/`probitNorm()` +
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  endpoint (lambda not fixed at 1) also warns on uncensored DV at or
  below the midpoint of its bounds, where the logit/probit value Box-Cox
  is applied to is not positive
  ([\#2038](https://github.com/nlmixr2/nlmixr2est/issues/2038)).

### Performance

- Laplace fits (`est = "laplace"`, no options) of Gaussian endpoints run
  on FOCEi’s inner problem and take the objective’s Hessian from one
  solve of the second-order model, instead of two solves per eta of the
  log-density model. The objective is the same. This includes `linCmt()`
  models. The log-density form is kept for:

  - a `linCmt()` model with a modeled `f()`,
    [`lag()`](https://rdrr.io/r/stats/lag.html), `rate()`, `dur()` or
    initial amount (`cmt(0)`)
  - a `linCmt()` model with an ODE state beside it
  - a `linCmt()` model with a covariate that changes within a subject
  - models with [`lag()`](https://rdrr.io/r/stats/lag.html) of a
    variable, [`ar()`](https://rdrr.io/r/stats/ar.html), `delay()`,
    `matExp()` or mixtures
  - a fit that sets an option of the finite-difference Hessian
    (`hessianMethod`, `optimHessType`, `hessEtaStepMin`,
    `shi21maxInner`)

- The exact outer Hessian of FOCEi is assembled with less work: each
  second derivative of the determinant matrix is formed once instead of
  up to four times, and its traces need no matrix products. With 7 etas
  this part of a Hessian call takes about a third of the instructions it
  took before.

- The exact outer Hessian from one reverse sweep
  (`options(nlmixr2est.outerHessianSweep = TRUE)`) now also serves
  models whose mu-referenced typical value multiplies the eta
  (`CL <- TVCL * exp(eta.cl)`): the theta-theta term
  `(dc/dtheta) df/deta` of the moving scale is added from the weights of
  the sweep. The Hessian of a one-compartment ODE example takes 255 ms
  instead of 725 ms (about the cost of one gradient) and its trust fit
  3.2 to 1.1 s; models served before give identical results.

- The zero guard of the Laplace, `nlm` and `nls` models
  (`propZero = "focei"`) is now written as a blend that is linear in the
  residual value, `(1 - lt) * v + lt * c`, with two hard switches `lt`
  and `c`. The rule and its values are unchanged; the symbolic
  derivatives no longer nest an
  [`ifelse()`](https://rdrr.io/r/base/ifelse.html), so the Laplace
  set-up of `prop()` models is much shorter (shorter still with
  nlmixr2/rxode2#2667, which treats the switches as constants).

- The eta-mode polish (`etaPolish = "newton"`) solves only the subjects
  that are still polishing in each iteration, instead of the whole
  population. Converged subjects keep their etas, so estimates and
  objective are unchanged; the cost per objective evaluation drops with
  the number of converged subjects.

- `est = "laplace"` / `ll()` with `fast = TRUE` and a floored residual
  model (`prop()`, `add()` + `prop()`) builds its outer and inner
  Hessian models much faster: a derivative of the floored standard
  deviation is now taken piece by piece (`ifelse(c, da, db)`), not
  through symengine’s substituted derivatives, which rxode2 translated
  with a slow R walker (theophylline add + prop set-up 29 to 6 s,
  warfarin PK/PD 157 to 57 s; the same objective and gradient)
  ([\#1906](https://github.com/nlmixr2/nlmixr2est/issues/1906)).

- `foceiControl(fast = TRUE)` with `outerOpt = "trust"`:
  `outerTrustHessian = "auto"` now uses the damped-BFGS update instead
  of the analytic outer Hessian at every iteration (warfarin PK/PD 139
  to 39 s, a 5-state model from more than 30 min to 509 s; the same
  objective). `"analytic"` is unchanged. The new `"hybrid"` reseeds the
  BFGS update from the analytic Hessian on its first curvature call and
  every `outerTrustHybridEvery` (default 5) after. When the BFGS or
  hybrid matrix leaves the Newton decrement at the end of a run in
  doubt, a finite-difference Hessian (for `"hybrid"`, the exact one)
  decides, so a fit is not reported as stopped short of a stationary
  point because of the approximation.

- `foceiControl(muRefExt = TRUE)` now also folds thetas onto an eta’s
  analytic sensitivities in models with inter-occasion variability, when
  the scale is proven free of the occasion etas
  ([\#2149](https://github.com/nlmixr2/nlmixr2est/issues/2149)).

- FOCEi-family set-up is shorter: the model function is evaluated
  without the byte-code compiler’s JIT, the pruned symengine environment
  is derived once per model and shared by every inner, outer, sweep and
  Hessian build, the outer-direction table is memoised per fit, and the
  sweep model and the `adjointGrad` plain models are compiled at `-O1`
  (the inner model keeps the default). The fit and its estimates are
  unchanged.

- The eta-derivative text of the closed-form log-density route
  ([`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`dt()`](https://rdrr.io/r/stats/TDist.html),
  [`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html) in the model) is
  written on one shared expression graph (`rxode2:::.rxSeShare()`), so
  common sub-expressions appear once as temporaries. On the warfarin
  model the inner text shrinks from 46k to 12k characters and the inner
  Hessian text from 59k to 32k. Objective and estimates are unchanged.

- Extended mu-referencing (`fast = TRUE`) now also reuses an eta’s
  sensitivities for a theta whose scale has a divisor such as `1 + b`
  (`cl <- exp(tcl + eta.cl) * (1 + b)`) when the
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) bounds
  of `b` keep the divisor away from zero (for example
  `b <- c(-0.5, 0.2, 2)`). The optimizer never leaves the bounds, so the
  pole is outside the domain. An unbounded `b`, a bound that touches the
  pole or an interval that contains it keep the full build, as before
  ([\#1602](https://github.com/nlmixr2/nlmixr2est/issues/1602)).

- The forward analytic gradient of `ll()` / Laplace fits (`fast = TRUE`)
  of a model with a random effect in an initial value now carries the
  third-order eta block as well, so the derivative of the inner Hessian
  is exact instead of differenced.

- `adjointGrad = TRUE`: a subject that failed rxode2’s reversal check
  and was verified at a tighter tolerance starts the next gradient at
  that tolerance, instead of failing and climbing the ladder again at
  every gradient
  ([\#1830](https://github.com/nlmixr2/nlmixr2est/issues/1830)). The
  outer solve applies it on top of a loosened tolerance it keeps, in
  adjoint solves only. `fit$env$nAdjCheck[["sticky"]]` counts those
  subject solves. When over a quarter of the subject solves of a fit ran
  at a tighter tolerance, where the adjoint route can be slower than the
  forward one, a warning says so in `$runInfo`.

- Laplace fits (`est = "laplace"`, no options) of Gaussian endpoints
  (`add()`, `prop()`, `pow()` and their combinations) run on FOCEi’s
  inner problem and take the objective’s Hessian from one solve of the
  second-order model, instead of two solves per eta of the log-density
  model. The objective is the same. At a zero prediction under
  `prop()`/`pow()` both forms take FOCEi’s zero residual-variance rule,
  and that subject’s Hessian comes from finite differences. Models with
  `linCmt()`, [`lag()`](https://rdrr.io/r/stats/lag.html) of a variable,
  [`ar()`](https://rdrr.io/r/stats/ar.html), `delay()`, `matExp()` or
  mixtures keep the log-density form.

- Fits of `ll()` / generalized endpoints
  ([`dpois()`](https://rdrr.io/r/stats/Poisson.html),
  [`t()`](https://rdrr.io/r/base/t.html), `+ dnorm()`, …) with
  `fast = FALSE` take the exact inner Hessian of the objective from one
  solve of the second-order model, as `fast = TRUE` does, instead of two
  solves per eta. On one thread an objective evaluation is 1.5 to 3
  times as fast, and the finite-difference error is gone from the
  objective. The set-up compiles one more model (2 to 6 seconds in the
  models tried). Where the second-order model is not available (censored
  data, `nAGQ > 1`, mixtures, `tte()`,
  [`lag()`](https://rdrr.io/r/stats/lag.html) of a calculated variable,
  [`ar()`](https://rdrr.io/r/stats/ar.html), `delay()`, `matExp()`) the
  fit says so and keeps the finite differences. So does a fit that sets
  `hessianMethod` to a quasi-Newton update, or `optimHessType`,
  `hessEtaStepMin` or `shi21maxInner` to another value than the default:
  only that route reads them. The reason is kept in
  `fit$env$declines$innerHessian`.

- An `ll()` model that uses a function whose second derivative rxode2
  does not know keeps the finite-difference inner Hessian, with a
  message, with and without `fast`. Before, `fast = TRUE` put a
  difference with a fixed step in the exact Hessian without saying so.
  This covers `f()`, `alag()`, `rate()`, `dur()` and `mtime()`, and the
  default `laplace` route of a Gaussian endpoint, whose objective had
  the same error.

- A subject whose second-order solve fails takes the finite-difference
  inner Hessian for that evaluation only. Before, it kept it for the
  rest of the fit, so the objective depended on the points evaluated
  earlier.

- The exact inner Hessian of an `ll()` endpoint now includes a subject
  likelihood penalty on the etas
  ([`nlmixr2LikPenaltySpec()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltySpec.md)),
  which `fast = TRUE` left out.

- Fewer solves per objective evaluation when the inner optimizer is
  `n1qn1` (the default Laplace route and FOCEi alike). The inner
  optimization starts from the Hessian at the subject’s last mode
  instead of one computed at the starting eta (its solve and
  finite-difference legs). The steps of the covariance start from the
  Hessian at the estimates and end with one Newton step, which takes a
  third off that step’s time without a loss of accuracy; the final
  objective keeps the fresh one. A fit whose observations never read the
  eta = 0 residual variance no longer solves the model at eta = 0.
  `fit$env$nInnerSolves` counts the subject solves by purpose.

- FOCE/FOCEI objective as the Lagrangian at the computed mode
  (`options(nlmixr2est.objLagrangian)`; on by default where a gradient
  without the exact-Hessian eta polish is used,
  i.e. `adjointGrad = TRUE` and `fast = TRUE` with
  `etaPolish = "none"`). A computed inner mode eta\* + delta leaves the
  log-determinant term a first-order error (d pi / d eta) delta, the
  start-dependent objective noise that stopped gradient-only (`nlminb`)
  fits with “false convergence”; subtracting lambda’ S (S the inner
  score, lambda the multiplier the gradient already computes, from the
  last gradient call) makes the error second order, so the inner
  tolerance no longer needs tightening. `FALSE` forces the plain
  objective.

- The forward analytic gradient of `ll()` / Laplace fits (`fast = TRUE`)
  no longer compiles the second- and third-order derivatives of the
  log-density as expanded output lines. The outer model carries the few
  arguments of the log-density (prediction and scale of a Gaussian
  endpoint, the rate of a count family, the subexpressions of a free
  `ll()` expression) with their derivatives and the partials of the
  log-density in them, and one C++ function applies the chain rule.
  Values equal the former ones to round-off; set-up time and the size of
  the outer model’s C file drop. A `linCmt()` carry, or a log-density
  that does not split, keeps the former lines.

- The forward `ll()` / Laplace gradient (`fast = TRUE`) and the inner
  eta Hessian also split a log-density with more than five arguments `u`
  into the C++ chain rule; before, such a model kept the expanded
  second- and third-order lines
  ([\#1905](https://github.com/nlmixr2/nlmixr2est/issues/1905)).

- FOCEi-family fits register the Jacobian band of each model in the
  shared solve pool with
  [`rxode2::rxSetModelBand()`](https://nlmixr2.github.io/rxode2/reference/rxSetModelBand.html),
  so `rxControl(band=)` reaches the pool’s stiff solves during
  estimation, not only
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html).
  The inner model’s eta sensitivities usually make its Jacobian too wide
  for a band; its pred peer takes one. It needs an rxode2 whose band
  detection reads `~` assignments; with an older one no band is
  registered.

- The nlm-family, `saem`, `vae`/`advi`/nonparametric and post-fit table
  solve pools register their models’ Jacobian bands the same way, so a
  banded `saem` or nlm-family fit of a large, narrow ODE system needs
  fewer `d/dt()` calls.

- The `linCmt()` eta/direction carry (time-varying covariates) sets the
  kernel’s direction stride to the number of directions, rounded up to a
  power of two, instead of the default 16, which zeroed several thousand
  doubles per record for the two or three directions a model usually
  has. With an rxode2lincmt that sets the stride, the carry also takes
  more than 16 directions (up to its `.linCmtEtaDirMax()`); an older one
  keeps stride 16 and the 16 cap.

- The analytic outer gradient of an `ll()` / Laplace fit
  (`foceiControl(fast = TRUE)`, `est = "laplace"`, or `"focei"` with an
  `ll()` endpoint) no longer re-runs the whole inner problem at a theta
  the objective has just been evaluated at. It reuses that evaluation,
  as the FOCEi gradient already did, and still re-evaluates at any other
  theta. A gradient call on theophylline with two etas drops from about
  70 ms to 11 ms; the fit’s `nGradObjReused` counts the reuses. The
  gradient is taken at the objective’s own etas rather than at etas
  re-converged from them, so a fit differs from before at the inner
  solver’s tolerance. Quadrature (`nAGQ > 1`) is unchanged.

### Bug fixes

- The records that the VAE and VI data preparation,
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html),
  [`predict()`](https://rdrr.io/r/stats/predict.html) and the adjoint
  checks count as observations or doses, in data not yet through
  `etTrans()`, come from rxode2’s new `etTransEvid()` instead of a copy
  of its rules, so a `NaN` `DV` or `AMT` is read as the solve reads it.
  rxode2 5.1.8, which has no such function, keeps its reading.

- `est = "vae"` no longer returns estimates far from the truth when a
  structural parameter without a random effect is correlated with one
  that has it, like Km with Vmax
  ([\#2651](https://github.com/nlmixr2/nlmixr2est/issues/2651)). The
  regression of such a parameter used the encoder’s approximate etas,
  whose error moved it a little at every iteration, with
  `nonMuTheta = "regress"` and, more slowly, `"grad"`. It now uses the
  conditional modes of the etas. The residual error, which was too high
  in these fits, and the reported etas and objective use them too. Fits
  without such a parameter or a regressed covariate coefficient, and
  fits with `mStepObjective = "elbo"`, are unchanged.

- [`logLik()`](https://rdrr.io/r/stats/logLik.html), AIC and BIC now
  count the mu-referenced parameters for the methods that estimate them
  by regression, like `mfocei` and `ifocei`. They were left out of the
  degrees of freedom, so AIC and BIC were too low and adding a
  mu-referenced covariate had no penalty
  ([\#2656](https://github.com/nlmixr2/nlmixr2est/issues/2656)).

- `fit$fitMergeLeft` now keeps the columns of the fit when the original
  data have a column of the same name (like a `v` that the model also
  calculates), as documented. It kept those of the original data, like
  `fit$dataMergeLeft`. In `fit$fitMergeLeft` and `fit$fitMergeFull`, a
  dosing record keeps its time, dose and other record columns, which
  were `NA` in `fit$fitMergeFull`
  ([\#2652](https://github.com/nlmixr2/nlmixr2est/issues/2652)).

- `fit$dataMergeRight`, `fit$dataMergeInner`, `fit$fitMergeRight` and
  `fit$fitMergeInner` now keep the order of the records. Their row
  numbers were sorted as text, so record 10 came before record 2
  ([\#2652](https://github.com/nlmixr2/nlmixr2est/issues/2652)).

- In `fit$fitMergeLeft` and `fit$fitMergeFull`, a dose compartment given
  as a number becomes the compartment name that the fit uses, and with
  `addDosing = TRUE` the values that the fit does not have (like the
  `DV` of a dose) come from the original data. Text columns, including
  `DVID` and clock times, are returned as in the data. In all the
  merges, a subject that is not in the fit keeps its `ID`, which was
  `NA` ([\#2652](https://github.com/nlmixr2/nlmixr2est/issues/2652)).

- [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  of a fit with no covariance matrix no longer says it uses the fit’s
  `thetaMat`. It warns that the thetas are fixed across studies
  (`nStud > 1`).

- `rxSolve(fit, nStud = , sigma = NA)` with `nStud` above 1 put the
  model’s residual error back, so `sim` did not equal `ipredSim`
  ([\#2583](https://github.com/nlmixr2/nlmixr2est/issues/2583)).

- rxode2 after 5.1.8 is required: its `etTrans()` accepts its own output
  (`mtime()` records, and censored data without a `DV` column), so the
  work-arounds that changed the data first are gone.

- Translated data is translated again only for a different model. `saem`
  did so when it set up its kernel and for every prediction after the
  fit, `nlme` at every objective evaluation, and several methods to look
  for time-varying covariates.

- [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md),
  the VPC, `npde` and
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) no longer
  stop with a syntax error for a model with an
  [`ar()`](https://rdrr.io/r/stats/ar.html) residual error. The
  simulations need an rxode2 with nlmixr2/rxode2#3087 fixed; with an
  older one
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  says so, because the residual variability after a dose would be too
  large ([\#2615](https://github.com/nlmixr2/nlmixr2est/issues/2615)).
  With a `LIMIT` in the data the residual is truncated there, given the
  previous residual.

- [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md),
  and so the VPC and `npde`, now respects the `LIMIT` of censored data
  (M4 and M2): the residual error of an endpoint is drawn from the
  normal distribution truncated at the bound. Before, `CENS = 1` with
  `LIMIT = 0` still simulated concentrations below 0. Simulations of
  data without `LIMIT` (M3) are unchanged
  ([\#2613](https://github.com/nlmixr2/nlmixr2est/issues/2613)).

- A censored observation (`CENS = 1` or `-1`) of an `lnorm()`,
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  logit or probit endpoint no longer adds the log-Jacobian of the DV
  transformation to the FOCEi-family, importance sampling and
  nonparametric objectives: it contributes a probability, which is the
  same on both scales. With a fixed transformation only the objective,
  AIC and BIC change; an estimated `lambda` was biased, so such fits
  should be repeated
  ([\#2577](https://github.com/nlmixr2/nlmixr2est/issues/2577)).

- The objective, AIC and BIC of an `est = "saem"` fit with censored data
  scored a censored observation as one measured at the limit and ignored
  `LIMIT`, for every residual error model. They now use the censored
  likelihood (M2, M3 and M4), as FOCEi does. The estimates are unchanged
  ([\#2577](https://github.com/nlmixr2/nlmixr2est/issues/2577)).

- `adjointGrad = TRUE`: the eta tangents of a state whose `x(0)` is an
  expression are set again at a steady-state dose, as the state is. With
  `ssReset = FALSE` they kept the value of the preceding doses, and the
  gradient could be wrong without a message.

- `nlm`, `nlminb`, `bobyqa`, `optim`, `trust` and the other likelihood
  optimizers of that family left the log-Jacobian of the DV
  transformation out of the likelihood for `lnorm()`,
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  `logitNorm()` and `probitNorm()`
  ([\#2576](https://github.com/nlmixr2/nlmixr2est/issues/2576)). The
  objective, AIC and BIC could not be compared with `add()` or `prop()`
  fits, and an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  `lambda` was wrong. Both now match the likelihood of the observed
  data.

- `est = "nls"` had the same problem with a transformed DV
  ([\#2576](https://github.com/nlmixr2/nlmixr2est/issues/2576)). It now
  minimizes residuals divided by the geometric mean of the
  transformation’s derivative, so the objective is that of the observed
  data and an estimated `lambda` is the maximum-likelihood one. The
  residuals in `fit$nls` are on this scale; the reported residual SD is
  not.

- R no longer crashes (segfault) when a fit uses a compiled model kept
  in the session whose library was unloaded, e.g. the same `fast = TRUE`
  fit again after
  [`rxode2::rxClean()`](https://nlmixr2.github.io/rxode2/reference/rxClean.html):
  every model is loaded before the C++ set-up binds it.

- `fast = TRUE` with a dot in a state name (`d/dt(cen.tral)`): the
  analytic outer gradient and `covMethod = "analytic"` are used, as with
  an underscore. The fit fell back to a derivative-free outer search and
  to `covMethod = "r,s"`.

- A state, variable or covariate called `e`, `E`, `I`, `Catalan`,
  `GoldenRatio` or `EulerGamma` (names rxode2 writes otherwise for
  symengine) now gets the same gradient, Hessian and covariance as any
  other name. The derivative by such a name was taken as zero: a Laplace
  `fast = TRUE` fit and an `adjointGrad` fit were wrong or declined, and
  `covMethod = "analytic"` could report other standard errors.

- With an indefinite full information matrix (an omega on its bound),
  the standard errors of the thetas with `covMethod = "analytic"` are
  those of `covMethod = "r"`, the inverse of the theta-only Hessian, not
  a block of the indefinite matrix’s inverse.

- `covMethod = "analytic"`, and the analytic solves made one subject at
  a time, now use the fit’s solve settings
  (`rxControl(covsInterpolation =, maxsteps =, addlKeepsCov =)` and the
  others), except the integrator (`method =`) and the sensitivity
  tolerances. With linear covariates the standard error of a covariate
  slope could be twice too large, without a message
  ([\#2690](https://github.com/nlmixr2/nlmixr2est/issues/2690)).

- `setCov(fit, "analytic")` reads the settings of a fit with a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed parameter: a Laplace, FO
  or `detHessian = "conditional"` fit got the FOCEi covariance without a
  message, and `addProp` and `nAGQ` were ignored.

- An [`ar()`](https://rdrr.io/r/stats/ar.html) residual error in a model
  with a dot in a state name stopped with
  `SymEngine exception: Parse error`.

- `covMethod = "s"`: a subject whose step failed gave a score from
  values of another point; it now takes the pooled gradient and does not
  count.

- `covMethod = "s"`: a subject that adds only to the random-effect
  parameters no longer counts for the thetas, and with a prior (or a
  penalty) on a theta as many subjects as parameters are enough, since
  the scores then do not sum to zero.

- A lagged calculated variable in a model with a variable called `tad`
  or `podo` stopped with `SymEngine exception: Parse error`.

- A model whose `alag()` reads a state gave a silently wrong `focei`
  fit: the eta on the lag stayed 0 and the gradient of the lag parameter
  was 0. With the matching rxode2 every eta is now finite-differenced
  for such a model, with a message, `fast = TRUE` and
  `adjointGrad = TRUE` run the fit of `fast = FALSE`, and a conditional
  inner or determinant Hessian request is taken back to `"focei"`. With
  an older rxode2 the fit is as before and warns that this derivative is
  not available. `nlm`-family fits finite-difference every theta with
  either.

- `foceiControl(eventSens = "fd")`: a replace, multiply or
  compartment-off record now resets the inner model’s sensitivities
  (needs the matching rxode2).

- A finite-difference step of an eta that moves a dose past another
  record (`foceiControl(eventSens = "fd")` with an eta in `alag()`, and
  an `alag()` that reads a state) left the solved states in the step’s
  record order, so the objective could be silently wrong (also in FOCE,
  `npag`, `npb` and `vae`). The record order is now restored with the
  states (needs the matching rxode2; with an older one nothing changes).

- `foceiControl(adjointGrad = TRUE)`: fixes a wrong outer gradient with
  the same eta in `f()` and `dur()` of a modeled-duration infusion, and
  with a `RATE` or `DUR` column beside a classic `EVID` (rxode2 does not
  read those).

- `foceiControl(adjointGrad = TRUE)`: an eta in a dose modifier is
  served by the adjoint only for combinations of `f()`, `alag()`,
  `rate()` and `dur()` in one compartment that are checked against the
  forward gradient; the others (some gave a wrong gradient, e.g. a
  number as `f()` beside an eta in `alag()`) take the forward gradient,
  as do a reset (`EVID` 3 or 4) with infusions and such an eta in `f()`
  / `alag()`, and `rate()` with `dur()` on one compartment with
  modeled-duration doses.

- `linCmt()` models: the rules that choose between `linCmt()` and the
  ODE form read a classic `EVID` for a compartment above 99, a classic
  constant infusion with `SS = 3`, and data with `MDV` but no `EVID` as
  rxode2 does.

- `adjointGrad = TRUE` counts a steady-state constant infusion at a
  modeled rate (`AMT = 0`, `RATE = -1`, `SS = 1` or `3`) as a dose, and
  not as a fixed-rate one.

- `adjointGrad = TRUE`, the sweep Hessian and the Laplace adjoint read
  classic `EVID` flags 11, 12 and 13 (`SS = 3`) as the steady-state
  doses they are. Before, an eta in `alag()` of a lagged `SS = 3`
  infusion written that way gave a silently wrong adjoint gradient. The
  adjoint also counts an `SS = 3` constant infusion (`AMT = 0`) as a
  dose.

- `linCmt()` fits with a lagged dose and a covariate that changes at
  that dose’s record had approximate etas and objective (for example
  417.27 where the ODE model gives 417.37), without a message. The
  FOCEi, importance sampling and nlm record walks left out the hidden
  record rxode2 puts at the dose’s own time, where the covariate
  changes. [`lag()`](https://rdrr.io/r/stats/lag.html) of a calculated
  variable missed it too. A lagged `ss = 2` dose is exact now too.

- `est = "laplace"` stops, as `est = "focei"` does, when no subject’s
  likelihood has an eta derivative. A `linCmt()` model with an eta in
  `f()` and an `ss = 2` dose returned an objective without meaning (for
  example 1140.74 where the ODE model gives 581.87), without a message.
  Such a model is now solved as ODEs; where it cannot be (data that
  number the compartments), both say that `linCmt()` has no sensitivity
  to `f()` for such a dose and name the ODE form.

- `linCmt()` models with a time-varying covariate and `evid = 2`
  records: the sensitivity carry is off for them, and the FOCEi family
  now differences those etas, so the objective is the ODE model’s (it
  was only approximate). A refit with the control of such a fit
  differences them too.

- `linCmt()` models with a time-varying covariate and steady-state doses
  (`fast = TRUE`):

  - Records coded with classic event ids (for example `EVID = 110`) had
    a silently wrong outer gradient, and in some data a wrong objective
    or “Could not fit data” (for example an IV model with `EVID = 111`,
    a steady state that starts from the current amounts). Both now
    match.
  - Records coded with an `SS` column switched the sensitivity carry
    off, so the objective was only approximate. It now equals the ODE
    model’s (for example 77.65 is corrected to 76.80), so such fits give
    different results than before.
  - This needs an rxode2lincmt with nlmixr2/rxode2lincmt#107, and for
    `ss = 2` an rxode2 with nlmixr2/rxode2#2923. With an older one the
    carry is off for such data, classic event ids included: the FOCEi
    family differences those etas instead, without an analytic gradient,
    and says that its objective is approximate.
  - The nlm family and `nls` had the same wrong gradient after a
    steady-state dose. It is now exact; with an older rxode2lincmt or
    rxode2 they use finite differences there and say so. An rxode2
    without nlmixr2/rxode2#2923 crashed R there, also with constant
    covariates; their models now have no carry states with it.
  - With `evid = 2` records and constant covariates the etas keep their
    analytic derivatives (`est = "flaplace"` stopped).
  - A `linCmt()` model without etas with an `ss = 2` dose stopped with
    “cannot identify parameters for sensitivity analysis”.
  - `est = "laplace"` with `fast = TRUE` stopped, or returned a wrong
    objective, when rxode2 reached the steady state by iteration: the
    second-order carry reads nothing there, and the eta Hessian is now
    differenced for those subjects.
  - `est = "nlm"` and the other methods of its family crashed R with
    `linCmt()`, a covariate and a steady-state dose. The repair is in
    nlmixr2/rxode2#2923.
  - The check of rxode2 for an `ss = 2` dose no longer moves the random
    number streams.

- `est = "saem"` took the first output of its model for the prediction.
  In a model that reads [`lag()`](https://rdrr.io/r/stats/lag.html),
  `lag0()` or [`diff()`](https://rdrr.io/r/base/diff.html) of a
  calculated variable that output is the calculated variable, so the
  estimates were wrong without a message. The prediction is now found by
  name, and such a variable is also evaluated at the dose and `EVID = 2`
  records, as
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  does. A `tte()` endpoint with a covariate on the hazard had the same
  fault. Fits of other models are unchanged.

- `est = "nlme"` now defines such a variable in its model instead of
  stopping with “required for solving”.

- `covsInterpolation = "linear"` no longer stops a model without etas
  (`nlm` and its family, or `focei`) with “cannot identify parameters
  for sensitivity analysis”.

- `nlm` and the other optimizers of that family gave a wrong gradient
  for a `linCmt()` model with several endpoints and a covariate on a
  parameter that changes over time: the one `linCmt()` call, written
  once per endpoint, was taken for several, so the sensitivity was not
  carried from record to record.

- With several endpoints, `est = "nlminb"` could return the initial
  estimates: its objective, which comes from the prediction model, was 0
  because that model read the endpoint (`CMT`) column in the numbering
  of the sensitivity model. The gradient of a finite-differenced `f()`,
  `alag()`, `rate()` or `dur()` parameter (`eventSens = "fd"`) was 0 for
  the same reason.

- A bounded optimizer step with exactly one parameter searched its whole
  range without looking at the start, and could end far away at a worse
  value. `est = "vae"` with one theta without an eta and the default
  `nonMuTheta = "regress"` could give a wrong estimate of that theta.
  The search now also starts from the current value and keeps the lowest
  of the current value, the local search and the whole-range search. In
  `vae` the whole-range search runs in the first regression step and
  every tenth one, and always when the current value is infeasible.
  `saem`’s coordinate search (`nonMuThetaOpt = "optimize"`) uses the
  same search.

- `nlm`, `nlminb`, `bobyqa`, `nls` and the other optimizers of that
  family, and `nlme`, dropped the records with a missing `DV` (or
  `EVID = 2`) together with their covariates. The estimates were wrong,
  without a message, for ODE and `linCmt()` models with a covariate that
  changes at such a record, whatever `covsInterpolation` was. They now
  read the covariates FOCEi and
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  read.

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) of a model
  with `mtime()` no longer stops with “‘amt’ value NA for dose event”.

- A fit of a model with `splitBolus()` now solves a steady-state dose
  into every target. The estimation models did not declare the split, so
  the steady-state record of one target wiped the other (predictions of
  0 where
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  gives 190), and doses pushed by `evid_()` were not split. It needs an
  rxode2 that does not split a translated table with many doses at one
  time a second time.

- The warning that a mixed `linCmt()` + ODE model is solved as ODEs no
  longer says this is slower: in timed FOCEi and Laplace fits the ODE
  form was the faster one. Estimates and objective are unchanged.

- `est = "vae"`, `"emvi"` and `"fbvi"` fits of an ODE model with an eta
  in `f()`, `alag()`, `rate()` or `dur()` used an eta gradient without
  the part that comes from the doses, so the fit did not converge to the
  right estimates. The inner model’s event sensitivities are now
  installed for these solves, as in focei.

- `est = "laplace"` with `fast = TRUE`, and other fits whose inner
  search is `n1qn1` with an exact or finite-difference eta Hessian:
  where that Hessian is not positive definite at the start of a
  subject’s search, the starting matrix now keeps the size of the
  curvature. It had eigenvalues near 0, so the first step was very long
  and a subject could end at a wrong eta. An oral and IV model with an
  eta on `alag(central)` had an objective of 5508 instead of -88 at the
  same parameters. Such a Hessian is also no longer kept to start the
  searches of the finite-difference gradient and covariance.

- With `foceiControl(maxInnerIterations = 0)` the etas are held at the
  ones given, and every analytic outer gradient (and
  [`nlmixr2ObjGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ObjGrad.md))
  is now the derivative of the objective at those etas. Before, it added
  `d eta-hat / d theta` as if they were the conditional modes and could
  be far off, for the omega entries too.

- A covariance computed after the fit
  ([`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  the recompute of a mu-referenced fit) and an objective added later
  ([`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md))
  took the final omega estimates as the scale of an `invWishart()` prior
  instead of the values in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html), giving
  wrong standard errors and objectives.

- Refits made inside the package now find a `backTransform()` function
  defined where the fit was called: the covariance recomputed after a
  fit (the mu-referenced FOCEi families, `nlme`, `imp`, `npag`), `nlme`
  with `tableControl(cwres = TRUE)` and the second fit of
  `agqRefine = TRUE`. The parameter table silently showed
  [`exp()`](https://rdrr.io/r/base/Log.html) values instead.

- [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and other later steps back-transform with the functions of the
  environment their own fit was called in, not of the latest
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  call. The objective of an `imp` or `impmap` fit keeps the fit’s
  `priorMethod`, and
  [`nlmixr2CreateOutputFromUi()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2CreateOutputFromUi.md)
  no longer reads the omega of an earlier fit.

- The published FOCEi objective of `est = "imp"`, `"impmap"`, `"qrpem"`
  and `"its"` fits, and `setOfv(fit, "imp")`, are evaluated with the
  fit’s own
  [`rxControl()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html),
  `addProp` and `propZero`. They used the defaults, so a fit with
  `rxControl(covsInterpolation = "nocb")` reported the objective of a
  `locf` solve. Estimates are unchanged.

- The bounds of a `mix()` proportion (`p1 <- c(0, 0.5, 1)`) were applied
  to `mlogit(p1)`, which held `p1` inside \[0.5, 0.731\] without saying
  so; the fit ended “Boundary issue” with no covariance. With two
  components the bounds are now on the probability. `saem` no longer
  errors on a bounded proportion. `saem`, `imp`, `impmap`, `its`,
  `qrpem`, `npag`, `npb` and `vae` set the proportion themselves, and
  unbounded optimizers (`outerOpt = "newuoa"`) use no bounds: both now
  warn that narrower bounds are not used. When the estimate ends outside
  bounds that were not used, the fit shows the bounds \[0, 1\] instead.
  With more than two components the warning comes once, and only where
  something is estimated.

- `est = "saem"` took the first output of its model for the prediction.
  In a model that reads [`lag()`](https://rdrr.io/r/stats/lag.html),
  `lag0()` or [`diff()`](https://rdrr.io/r/base/diff.html) of a
  calculated variable that output is the calculated variable, so the
  estimates were wrong without a message. The prediction is now found by
  name, and such a variable is also evaluated at the dose and `EVID = 2`
  records, as
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  does. A `tte()` endpoint with a covariate on the hazard had the same
  fault. Fits of other models are unchanged.

- `est = "nlme"` now defines such a variable in its model instead of
  stopping with “required for solving”.

- A `fast = TRUE` fit gave a wrong gradient or outer Hessian when an
  observation lay next to the stop of an infusion that moves with an eta
  (`f()`, `rate()`, `dur()`, `alag()`): the derivatives were differenced
  across the stop, where the second-order sensitivities jump. This
  concerned the gradient of `ll()` models without a third-order block
  (observation within about 0.01 % of the stop), and the gradient of
  `detHessian = "conditional"`, the exact outer Hessian and the analytic
  covariance (within about 0.1 %, also when it solves subject by
  subject). Each observation now uses its own side of the stop. The
  covariance from differences of the exact gradient (`covGrad`) takes
  each subject’s side of the stop. Where an observation lies between two
  stops too close for either side, the analytic covariance differences
  across them, subject by subject, and says so.

- A gradient optimizer added with
  [`foceiOuterOptRegister()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiOuterOptRegister.md)
  could not use `control$hessian`: the fit built the minimal
  second-order model and the call failed with status -4. Register it
  with the new argument `hessian = TRUE` to get the exact outer Hessian;
  without it the error now says so.

- `est = "laplace"` with a `linCmt()` model and `fast = TRUE` gave a
  wrong exact outer gradient, so the fit ended on the derivative-free
  fallback. The `linCmt()` outer model no longer carries a third-order
  block (its derivative was silently 0); its dH/dX is differenced
  through the second-order model. The matching wrong objective is fixed
  in rxode2 (nlmixr2/rxode2#2637). When the first analytic outer
  gradient declines, the message now names the site and the reason.

- `est = "saem"` with default settings did not estimate a parameter
  without an eta that enters only `alag()`, `f()`, `rate()` or `dur()`
  of a `linCmt()` model: it stayed at its initial value and the other
  estimates were wrong. Fits of such models should be repeated. The
  Newton step now solves such a model as ODEs; the fit keeps `linCmt()`.
  The same held for `est = "impmap"`, `"imp"`, `"its"`, `"qrpem"`,
  `"npag"`, `"npb"`, `"emvi"`, `"fbvi"` and the gradient-based `nlm`
  family ([\#1334](https://github.com/nlmixr2/nlmixr2est/issues/1334)),
  and in the FOCEi family an eta on `rate()` or `dur()`, on `f()` with
  infusions, or on an `alag()` that changes between doses gave wrong
  etas, objectives and estimates. These models are now solved as ODEs
  ([`rxode2::linToOde()`](https://nlmixr2.github.io/rxode2/reference/linToOde.html)),
  with a warning that gives the reason.

- [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  of a `saem` fit gave wrong `CPRED` and `CWRES` for a `linCmt()` model
  with an eta on `rate()` or `dur()`, or on `f()` with infusions.

- A parameter that enters only `f()`, `alag()`, `rate()` or `dur()` of a
  `linCmt()` compartment is no longer reported as “does not affect the
  objective function”.

- `est = "bfgs"`, `"cg"`, `"lbfgsb"`, `"neldermead"`, `"sann"` and
  `"brent"` translate a combined `linCmt()`/ODE model as `est = "optim"`
  does.

- `est = "saem"` with the default `nonMuTheta = "regress"` estimated a
  covariate effect on a theta without an eta as 0: in
  `f <- exp(tf + f.cov * COV)` with no eta on `tf`, `f.cov` went to
  about `1e-15` once the non-mu theta refinement started and stayed
  there, and `tf` absorbed the average effect. Such a covariate now
  stays in the model, where the refinement estimates its coefficient as
  a theta of its own (as it already did for general-likelihood fits).
  `nonMuTheta = "eta"` and mixture fits are unchanged.

- `est = "saem"` with `phi1Hessian = TRUE` and a general likelihood
  (`ll()`) crashed R while computing the Gaussian-quadrature objective
  after the fit: the post-fit prediction did not load the pooled
  `innerHess2` and `predNoLhs` models, whose compiled entry points were
  stale by then. It now loads them first.

- `getSplitMuModel` no longer reuses a split model cached for a
  different `muRefCov` setting, so refitting one model with a changed
  control gets the matching covariate split
  ([\#2148](https://github.com/nlmixr2/nlmixr2est/issues/2148)).

- `est = "saem"` now defines a
  [`lag()`](https://rdrr.io/r/stats/lag.html)/`lag0()`/[`diff()`](https://rdrr.io/r/base/diff.html)ged
  calculated variable in its model even without a `tte()` endpoint,
  instead of failing with “required for solving”
  ([\#2296](https://github.com/nlmixr2/nlmixr2est/issues/2296)).

- A FOCEi/Laplace model whose lagged variable is reassigned through its
  own [`diff()`](https://rdrr.io/r/base/diff.html) (`v <- v + diff(v)`)
  now builds a solvable inner model: rxode2’s `rx_diffv<i>_` snapshot is
  defined, and its sensitivity carries the
  [`diff()`](https://rdrr.io/r/base/diff.html) term. The nlm-family
  prediction model and saem’s `tte()` fit and table models now define it
  before an ODE that reads it
  ([\#2284](https://github.com/nlmixr2/nlmixr2est/issues/2284)).

- `est = "laplace"` and `ll()` fits now look for a second inner (eta)
  mode of a subject whose inner Hessian is nearly flat in some
  direction, and use the lower one. Such a subject’s log-determinant
  depended on where the inner search started, so the reported objective
  could differ from a fresh evaluation at the final estimates.
  `fit$env$nEtaRidge` counts these searches (`flat`) and the modes they
  moved (`moved`)
  ([\#1811](https://github.com/nlmixr2/nlmixr2est/issues/1811)).

- The inner-mode Newton polish of an `ll()`/Laplace subject with a
  nearly singular eta Hessian used the score of the Hessian’s last
  finite-difference probe instead of the score at the eta, so it could
  step away from the mode
  ([\#1811](https://github.com/nlmixr2/nlmixr2est/issues/1811)).

- The inner-mode Newton polish of an `ll()`/Laplace subject is skipped
  when its eta Hessian is singular to its own finite-difference noise
  (`lambda_min <= 1e-6 lambda_max`), instead of running for every
  subject ([\#2235](https://github.com/nlmixr2/nlmixr2est/issues/2235)).

- The outer Hessian sweep’s message for an extended mu-referenced scale
  it cannot carry now names that reason instead of blaming dosing
  modifiers or unclosed tangent states
  ([\#2237](https://github.com/nlmixr2/nlmixr2est/issues/2237)).

- `options(nlmixr2est.outerHessianSweep = TRUE)` works again: the
  sweep’s model build called a removed internal function, so every fit
  that asked for the sweep lost its exact outer Hessian
  ([\#1824](https://github.com/nlmixr2/nlmixr2est/issues/1824)).

- `foceiControl(adjointGrad = TRUE)` no longer serves a wrong gradient
  for an eta in `rate()` or `dur()` that the doses do not use: a fixed
  rate or duration in the data, or `RATE = -1` with the eta in `dur()`
  (`RATE = -2` with it in `rate()`); such a fit runs on the forward
  gradient
  ([\#1880](https://github.com/nlmixr2/nlmixr2est/issues/1880)).

- The observation count the VAE/VI data preps and
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) take from
  data not yet through `etTrans()` again matches it for an `EVID` 0
  record with a `NaN` `DV` and a dose amount (a dose) or a missing `DV`
  and a `NaN` amount (an observation)
  ([\#2102](https://github.com/nlmixr2/nlmixr2est/issues/2102)).

- `fast = TRUE` FOCE (`interaction = FALSE`, `foce = "nonmem"`) with a
  variance that does not depend on the prediction (e.g. additive error
  on a fixed
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  scale) now applies the objective-Lagrangian mode correction (forward
  and `adjointGrad = TRUE` routes), so its objective matches its
  analytic gradient
  ([\#2060](https://github.com/nlmixr2/nlmixr2est/issues/2060)).

- `saemControl(phi1Hessian = TRUE)` now uses the analytic eta-Hessian
  model in a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html)/[`dt()`](https://rdrr.io/r/stats/TDist.html)/[`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html)
  fit and with a bounded theta (such as a residual `add.sd`), where it
  fell back to a finite-difference Hessian. It is built from the same
  log-density as the phi1 step’s other models
  ([\#2034](https://github.com/nlmixr2/nlmixr2est/issues/2034)).

- The finite-difference covariance (`covMethod = "r,s"`, `"r"`, `"s"`)
  now searches each parameter’s step down from 1.6% of its value, and
  stops once objective noise starts to dominate, instead of searching up
  from 0.05%. Searching up, it could stop at a step too small for the
  ETAs to respond, which overstated the R matrix: on a theo FOCE fit the
  `"r"` standard error of `om.eta.cl` was 14% below `"analytic"`; it is
  now within 1%
  ([\#1687](https://github.com/nlmixr2/nlmixr2est/issues/1687)).

- A likelihood penalty or prior on a theta the mu rewrite moves to the
  log scale (`v <- tv * exp(eta.v)`) is now evaluated on the natural
  scale; before, saem sent `tv` to about 4e8
  ([\#2004](https://github.com/nlmixr2/nlmixr2est/issues/2004)).

- `setOfv(fit, "fo")` and `setOfv(fit, "foce")` no longer replace a
  fit’s own `phiC`/`phiH` (`fit$etaC`, `fit$etaH`) with those of the
  objective pass (for `"fo"`, evaluated at eta = 0).

- An `mtime()` declared after the line that reads its variable
  (`t >= t1` above `mtime(t1) <- exp(tf)`) is now moved above that line
  before the model is differentiated. The switch was a second switch at
  a fixed time, so the `foceiControl(fast = TRUE)` gradient was wrong
  for every parameter
  ([\#2290](https://github.com/nlmixr2/nlmixr2est/issues/2290)).

- The `fast = TRUE` gradient of an `ll()` / Laplace fit whose `linCmt()`
  reads a time-varying covariate was wrong (1 to 25%): the third-order
  block dropped the concentration’s chain terms. dH/dX is now
  differenced there, which matches central differences
  ([\#1903](https://github.com/nlmixr2/nlmixr2est/issues/1903)).

- An M4 observation (`CENS` with a finite `LIMIT`) whose two bounds are
  far from the prediction now has its exact log-likelihood, gradient and
  Hessian. With both cdfs near 1 (a prediction more than about 8 SD past
  the `LIMIT`) the log-likelihood was a floor of about -700 instead of a
  value near 0; with both near 0 the derivatives were 0, so the row did
  not move the etas or the parameters. The same applies to
  [`t()`](https://rdrr.io/r/base/t.html) and `cauchy()` endpoints
  ([\#2338](https://github.com/nlmixr2/nlmixr2est/issues/2338)).

- An M2 or M3 observation (`CENS` / `LIMIT`) whose prediction lies far
  on the unlikely side of the limit now has its exact derivatives. More
  than about 8 SD away the score of the inner problem was infinite (M3)
  or 0 (M2), and from about 20 SD the second and third derivatives were
  wrong by orders of magnitude, without a message: the etas could stay
  at 0 and the `fast = TRUE` gradient was wrong.

- An error refusing a model’s priors named the internal variable
  `'.ui'`; it now names the model passed to
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md),
  e.g. `'withPrior'`
  ([\#1995](https://github.com/nlmixr2/nlmixr2est/issues/1995)).

- A general-likelihood `est = "saem"` fit with an exact phi1 Hessian
  peer (`saemControl(phi1Hessian = TRUE)`) no longer segfaults when its
  objective is computed after another fit unloaded the phi1 models; the
  SAEM solve now loads and locks them
  ([\#1938](https://github.com/nlmixr2/nlmixr2est/issues/1938)).

- A fit that is retried after an rxode2 cache reset or after “maximal
  number of DLLs reached” now starts the retry from the saved copy of
  its environment. The retry bookkeeping was copied into the fit
  instead, so the retry stopped with “need ‘ui’ object”.

- nlmixr2est compiles again against an rxode2 without the peer-solve API
  (such as rxode2 5.1.8): clearing an ODE pool slot no longer refers to
  `splitBolus` outside its `#ifdef`.

- `est = "saem"` gave wrong estimates for a model that mixes `linCmt()`
  with ODE states (residual error parameters were inflated, e.g. a
  proportional error of 1.0 instead of 0.1): the exact-Newton model of
  `nonMuThetaOpt = "newton"` put its sensitivity states ahead of the
  `linCmt()` compartments, so the dose went to a sensitivity state. That
  model now solves the linear part as ODEs, numbered as in the saem
  model.

- A fast (`fast = TRUE`) gradient-only `outerOpt = "nlminb"` fit that
  stops on relative convergence is re-entered at a 1000 times tighter
  `rel.tol`; when that lowers the objective by more than `rel.tol`, the
  fit keeps the lower result and `$runInfo` says so. It used to stop 6.7
  OFV short of the minimum without a warning on the
  [\#1114](https://github.com/nlmixr2/nlmixr2est/issues/1114) model
  ([\#2099](https://github.com/nlmixr2/nlmixr2est/issues/2099)).

- FOCEI/FOCE with a log-scale DV transform (`lnorm()`,
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)):
  an observation whose prediction is 0 (e.g. a sample at the dose time)
  gave a 0/0 eta sensitivity, which left every eta at 0. The floored
  prediction is now constant in eta, so the inner problem finds the same
  etas as without that row
  ([\#2055](https://github.com/nlmixr2/nlmixr2est/issues/2055)).

- The analytic outer gradient and the analytic covariance step take
  Omega^-1 and its derivatives from one closed-form map
  (`src/omegaMap.cpp`) and no longer from rxode2’s
  `rxSymInvCholCreate()` handle. A zero inside an Omega block and an IOV
  block (`BLOCK SAME`) now get the analytic gradient instead of finite
  differences or the handle; the gradients are identical to the previous
  ones.

- `est = "nlm"` (and `est = "nls"`): a point where the ODE solve fails
  scored 0, which beats every real objective value, so the optimizer
  could accept it. A two-endpoint PK/PD model stopped with “the ODE
  solve failed for every subject at the initial estimates” for that
  reason. Such a point now scores a large value.

- `fast = TRUE` with an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda and M2/M4 data (a finite `LIMIT`) gave a wrong lambda gradient:
  the transformed `LIMIT` was taken to move with lambda as the
  transformed `DV` does. FOCEI and FOCE now carry the limit’s own move;
  AGQ keeps the finite-difference gradient for such data, and
  `covMethod = "analytic"` the finite-difference covariance
  ([\#2043](https://github.com/nlmixr2/nlmixr2est/issues/2043)).

- `est = "saem"` with a finite bound on a mu-referenced typical value
  (such as `tcl`) at the default `boundedTransform = TRUE` gave wrong
  estimates from the first iteration: the transform hid the theta from
  the mu-referenced regression. The closed-form M-step now holds the
  typical value inside its bounds, as it does for a covariate
  coefficient
  ([\#1797](https://github.com/nlmixr2/nlmixr2est/issues/1797)).

- `est = "nlme"` keeps a fixed residual parameter fixed: `add(add.sd)`,
  `prop()`, `pow()` and combined errors with
  [`fix()`](https://rdrr.io/r/utils/fix.html) pass it to nlme
  (`nlmeControl(sigma=)`, `fixed=` of the variance function) instead of
  estimating it. With `addProp = "combined1"`, fixing `add.sd` alone
  cannot be expressed in nlme and stops with an error
  ([\#1579](https://github.com/nlmixr2/nlmixr2est/issues/1579)).

- `est = "laplace"` and `est = "agq"`: a subject whose log-likelihood is
  below about -745 no longer counts as a failed solve. The likelihood of
  such a subject underflowed to 0, so the objective contained a fixed
  penalty for it without a message, or the fit stopped with “the ODE
  solve failed for every subject” when all subjects were like this.

- `est = "laplace"` with `propZero = "legacy"` fits a `prop()` or
  `pow()` model with a nonzero observation at a zero prediction again:
  the row takes FOCEi’s zero-variance rule, as in 7.2.1. Its variance
  was left at almost 0, which gave an objective of about 1e31 and a fit
  that did not move
  ([\#2589](https://github.com/nlmixr2/nlmixr2est/issues/2589)).

- `est = "saem"` on a model that combines a 2-compartment `linCmt()`
  with ODEs (or a `tte()` endpoint) now runs: the event data are
  translated against the model with every `linCmt()` compartment when
  rxode2 numbers the endpoints after them (needs the matching rxode2
  change).

- The analytic covariance (`covMethod = "analytic"`) of an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda next to another endpoint with a fixed lambda transform charged
  that endpoint’s DV move to the estimated lambda, so its standard
  errors were wrong. Each lambda now takes only its own endpoint’s rows,
  and more than one estimated lambda no longer falls back to the
  finite-difference covariance
  ([\#2054](https://github.com/nlmixr2/nlmixr2est/issues/2054)).

- The analytic outer gradient (`fast = TRUE`) put the transform Jacobian
  of an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda on the wrong parameter when the structural thetas and the
  sensitivity directions did not pair up one to one (a random effect
  with no mu-referenced theta, or a covariate coefficient that shares
  its random effect’s direction); it now goes on the lambda
  ([\#1667](https://github.com/nlmixr2/nlmixr2est/issues/1667)).

- The analytic outer gradient (`fast = TRUE`) of an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda next to another endpoint with a (fixed) lambda transform
  charged that endpoint’s DV move and transform Jacobian to the
  estimated lambda
  ([\#1667](https://github.com/nlmixr2/nlmixr2est/issues/1667)). Each
  lambda now takes only its own endpoint’s rows
  ([\#2054](https://github.com/nlmixr2/nlmixr2est/issues/2054)).

- The AGQ analytic outer gradient (`fast = TRUE`, `nAGQ > 1`) of an
  estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda left out that the lambda also moves the transformed DV, so the
  lambda gradient was wrong; for uncensored and M3 data it now matches
  the finite difference
  ([\#1667](https://github.com/nlmixr2/nlmixr2est/issues/1667)).

- With `censOption = "laplace"`, the FOCEi, FOCE and AGQ analytic outer
  gradient (`fast = TRUE`) of an estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda missed the lambda’s move of the DV in the censored rows’
  determinant terms; it now matches the finite difference
  ([\#1667](https://github.com/nlmixr2/nlmixr2est/issues/1667)).

- FOCEi now includes the gradient of an eta inside a `linCmt()` initial
  amount (`central(0) <- c0 * v`), which was missing, so such fits match
  the equivalent ODE model. `fast = TRUE` falls back to the
  finite-difference outer gradient for these models
  (nlmixr2/rxode2#1843).

- An `lnorm()` or
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  endpoint with a [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`dt()`](https://rdrr.io/r/stats/TDist.html) or
  [`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html) likelihood now
  stops before fitting when it has uncensored observations with
  `DV <= 0`,
  e.g. `9 DV <= 0 on lnorm endpoint 'cp' with a t likelihood; drop or censor them`.
  The clamped `log(DV)` lowered the objective, and FOCEi’s `fast = TRUE`
  and `fast = FALSE` routes clamped it differently; a normal likelihood
  keeps the [\#1510](https://github.com/nlmixr2/nlmixr2est/issues/1510)
  warning ([\#1636](https://github.com/nlmixr2/nlmixr2est/issues/1636)).

- SAEM no longer MCMC-samples the non-mu-referenced thetas once the
  `nonMuTheta = "regress"` refinement owns them (from the first
  iteration by default). The sampled thetas absorbed part of the
  residual error, so a fit like `linCmt() ~ add(add.sd)` with a
  theta-only `ka` ended with `add.sd` about 13% below FOCEi’s. Default
  SAEM fits with non-mu thetas change
  ([\#2039](https://github.com/nlmixr2/nlmixr2est/issues/2039)).

- `saemControl(autoStop = TRUE)` no longer waits for half of
  `nBurn + nEm` before it can stop a fit whose non-mu thetas are refined
  from the first iteration (`nonMuThetaStart = "all"`, the default); the
  window now opens after the burn-in
  ([\#2039](https://github.com/nlmixr2/nlmixr2est/issues/2039)).

- The analytic outer gradient (`fast = TRUE`) now also skips a subject
  whose solve failed, in the Gaussian and the `ll()` core, instead of
  declining to a finite-difference gradient. `fit$env$nPenalSubjGrad`
  counts the subject gradients dropped because the objective used the
  `badSolveObjfAdj` constant, and the fit warns once.

- SAEM fits of a general-likelihood `mix()` model no longer pull a
  shared-eta component’s theta toward the other components
  ([\#1925](https://github.com/nlmixr2/nlmixr2est/issues/1925)). The
  likelihood non-mu theta step no longer re-optimizes these thetas,
  which follow their eta’s recentering. The mixture E-step now also
  scores the general-likelihood observations, which it had left at zero.

- `saemControl(mixSampleMethod = "msaem")` no longer merges shared-eta
  `mix()` components (e.g. `tcl1`/`tcl2` ended at 0.90/1.24 instead of
  0.24/1.78): the component thetas now follow the eta’s
  membership-weighted recentering, as they already did under
  `"parallel"`
  ([\#1977](https://github.com/nlmixr2/nlmixr2est/issues/1977)).

- On overlapping components, `mixSampleMethod = "msaem"` no longer
  overstates the separation of shared-eta component thetas (by ~0.2 on
  the log scale on the test data). After burn-in, each chain’s eta is
  recentered by its own membership posterior instead of the subject’s
  pooled one
  ([\#2289](https://github.com/nlmixr2/nlmixr2est/issues/2289)).

- The default `est = "saem"` linearized-FIM covariance
  (`covMethod = "linFim"`) of a `mix()` model now linearizes each
  subject under each component, weighted by its membership, at that
  component’s own posterior under the parallel sampler. It had
  linearized every subject with no component selected, so component
  thetas (e.g. shared-eta `tcl1`/`tcl2`) had no SE
  ([\#2280](https://github.com/nlmixr2/nlmixr2est/issues/2280)).

- The `est = "saem"` Fisher information (`covMethod = "fim"`) of a
  `mix()` model now includes the variance of each subject’s component
  label, in both the structural and additive residual scores. The score
  had used the membership weights in place of the labels, so softly
  classified subjects overstated the information and gave SEs that were
  too small
  ([\#2280](https://github.com/nlmixr2/nlmixr2est/issues/2280)).

- The `est = "saem"` linearized FIM (`covMethod = "linFim"`) of a
  `mix()` model now also takes out the variance of each subject’s
  component label, so softly classified subjects no longer give
  too-small structural-theta SEs
  ([\#2280](https://github.com/nlmixr2/nlmixr2est/issues/2280)).

- A `npag`/`npb` residual-error candidate whose ODE solves fail no
  longer loosens the solve tolerances for the rest of the fit; its
  retries loosen only the subject’s tolerance, which is put back
  afterwards
  ([\#1940](https://github.com/nlmixr2/nlmixr2est/issues/1940)).

- A `npag`/`npb` Newton step-halving trial on the regressor thetas whose
  ODE solves fail no longer loosens the solve tolerances for the rest of
  the fit either
  ([\#2114](https://github.com/nlmixr2/nlmixr2est/issues/2114)).

- SAEM fits of a general-likelihood `mix()` model (e.g. `+ dt()`) now
  sample during burn-in. The mixture chains scored the current state as
  a zero loss, so every proposal was rejected and the omegas and mixture
  probabilities did not move until the numerical refinement began
  ([\#1924](https://github.com/nlmixr2/nlmixr2est/issues/1924)).

- A residual-error theta of a general-likelihood `mix()` SAEM fit (e.g.
  `add.sd` with `+ dt()`) is now estimated instead of staying at its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) value.
  The mixture probe for uninformative etas scored the mean prediction
  rather than the log-likelihood, so it never sampled that theta’s
  temporary eta
  ([\#1924](https://github.com/nlmixr2/nlmixr2est/issues/1924)).

- With an rxode2 that has `rxPeerSolvable()` (rxode2#2300), the shared
  solve pool asks it whether each peer model can be solved with the
  installed model’s `linCmt()` layout. A peer it refuses is declined,
  and the analytic gradient and post-fit tables take their unpooled
  route, instead of being solved wrong without an error
  ([\#1936](https://github.com/nlmixr2/nlmixr2est/issues/1936)). At fit
  setup a refused `pred` model turns off the FOCEi finite-difference
  fallback (an eta that needs finite differences then stops the fit), a
  refused `hess2` or theta-sensitivity model leaves their
  finite-difference routes, and nlm or SAEM stop when the `pred` model
  they solve is refused.

- With `outerOpt = "trust"`, an error raised by the objective, the
  gradient or the Hessian no longer ends the fit silently at its current
  point (possibly the starting values) with an “iteration limit reached”
  message.
  [`RcppTrust::trust()`](https://nlmixr2.github.io/RcppTrust/reference/trust.html)
  caught the error; it is now kept and raised when trust returns, as
  `nlminb`, `bobyqa` and `lbfgsb3c` do.

- With `fast = TRUE`, the gradient of a Laplace fit with `ll()`
  endpoints no longer adds the terms of a subject the objective
  penalizes (inner Hessian not positive definite); that subject is a
  constant of the objective, so the gradient now matches the objective’s
  finite difference.

- `est = "vae"` with `nonMuTheta = "grad"` and `ll()` endpoints now
  leaves out of its analytic gradient a subject whose inner Hessian is
  not positive definite at the M-step’s point, as the Laplace gradient
  does, instead of declining the gradient and falling back to bobyqa
  ([\#1926](https://github.com/nlmixr2/nlmixr2est/issues/1926)). A
  subject with an `ll()` record of likelihood 0 at that point (a
  log-density of `-Inf` whose derivatives are finite, e.g. a zero from
  the data) is left out the same way
  ([\#2257](https://github.com/nlmixr2/nlmixr2est/issues/2257)).

- The objective at one parameter vector no longer changes with the calls
  made before it when `rxControl(maxsteps=)` is so low that solves fail
  and are retried at a looser tolerance (it went from 506.75 to 631
  after a few gradient calls). The outer (gradient) solves now keep
  their own tolerance factor instead of leaving theirs on the subject
  for the next objective, and the per-subject finite difference of the
  gradient no longer resets the factor of a subject whose inner retry
  budget is used up.

- With `foceiControl(fast = TRUE)`, a subject whose sensitivity solve
  runs out of steps (`rxControl(maxsteps=)`) and is retried at a looser
  tolerance no longer gives a wrong gradient from the second gradient
  call on. The retries of all calls were added up in one counter, so the
  subject ran out of retries part-way up the tolerance ladder, and a
  subject that had used up its budget lost its loosened tolerance at the
  start of every gradient call; it then fell to a finite difference that
  was 60 to 170 percent off without a message (the objective was right).
  Each call now counts its own retries, the loosened tolerance is kept,
  and a per-subject finite difference with a leg that did not solve is
  repeated at the fit’s tolerance, or the gradient is declined, instead
  of using a one-sided difference.

- `est = "saem"` with M4 censoring (`CENS` plus a finite `LIMIT`) fitted
  every censored row with `LIMIT = 0`, whatever the data said, and
  stopped with “‘limit’ cannot equal ‘dv’” when `LIMIT` was 0. The SAEM
  kernel now keeps the data’s DV when it translates the data again.

- The table columns of a fit with a bounded-transformed theta (a bounded
  theta under `saem`, or a mu5 `(1 + clSex*SEX)` effect) are computed
  from the model as written; they solved the transformed model with the
  reported values, e.g. `expit(fr)` for `fr` and `exp(clSex)` for
  `1 + clSex`, or failed when the model read a covariate that only the
  mu-referenced model’s data had replaced.

- A bounded theta in a model with an `if`/`else` block of more than one
  statement no longer fails to parse when the bounded transform rewrites
  the model.

- A `linCmt()` model with occasion variability (IOV) and a covariate
  outside [`exp()`](https://rdrr.io/r/base/Log.html)
  (e.g. `v <- tv * exp(eta.v + iov.v) * (WT / 70)^b`) no longer fails to
  solve: the sensitivity carry read the covariate as 0 at each subject’s
  first record. The same model under the mu7 rewrite now has its tables.

- `saemControl(iovMethod = "twoLevel")` is kept for a parameter that the
  mu5/mu6/mu7 rewrites mu-reference
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724)); it fell
  back to `iovMethod = "theta"` because the IOV step read the model
  before the rewrite.

- `saemControl(iovMethod = "collapsed")` with only one observed occasion
  level now fits with `iovMethod = "twoLevel"` and a warning; it failed
  with “lotri syntax errors”
  ([\#2005](https://github.com/nlmixr2/nlmixr2est/issues/2005)).

- `saemControl(iovMethod = "collapsed")` now keeps a bounded theta of an
  occasion parameter inside its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) bounds.
  The per-occasion copies were unbounded, so the estimate could leave
  the declared range
  ([\#2006](https://github.com/nlmixr2/nlmixr2est/issues/2006)).

- `est = "saem"` general-likelihood `mix()` fits now refine their non-mu
  thetas from each mixture component’s current chain state, weighted by
  the subject’s membership. The refinement had solved the initial chain
  state under whichever component each subject was last solved with
  ([\#1861](https://github.com/nlmixr2/nlmixr2est/issues/1861)).

- A `linCmt()` parameter with an eta and a covariate that is constant
  within every subject (e.g. `cl <- exp(tcl + eta.cl) * (WT / 70)^wt`)
  no longer builds the sensitivity carry for that covariate. The
  unneeded carry columns made the inner model larger than the outer one,
  the pooled outer solve was denied and the fit silently used a
  finite-difference gradient: such fits are now 15 to 80 times faster
  per gradient.

- A FOCEi-family `linCmt()` fit with theta-method IOV and a covariate
  power on a volume (e.g. `v <- exp(tv + eta.v + iov.v) * (WT / 70)^b`)
  no longer fails with “the ODE solve failed for every subject”, and no
  longer gives an NA table IPRED. The sensitivity carry read the
  covariate as 0 at each subject’s first record
  ([\#1819](https://github.com/nlmixr2/nlmixr2est/issues/1819)).

- The censored values a table imputes
  (`tableControl(censMethod = "tnorm")`, the default) were drawn with
  standard deviation `sqrt(sd)` instead of `sd`: too wide when the
  residual sd is below 1, too narrow above it
  ([\#1937](https://github.com/nlmixr2/nlmixr2est/issues/1937)). They
  are now drawn with the residual sd, from `tableControl(seed=)`’s
  threefry seeds, so a censored table no longer depends on R’s random
  number state.

- A pooled table
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)) now
  leaves rxode2’s and R’s random number state where the
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  route does, however many seeds one solve takes, so later draws do not
  depend on which route made the table.

- `est = "emvi"` and `est = "fbvi"` now move a non-mu theta that enters
  dose handling (`alag`, `F`, `rate`, `dur`). Its theta-sensitivity
  solve ran under the inner model’s event jump sensitivities, so its
  gradient was exactly zero and the theta stayed at its initial
  estimate.

- `est = "npag"` and `est = "npb"` fits of a `mix()` model now refine a
  lone residual scale against the mixture likelihood, re-deriving the
  posterior etas at each candidate. Its residual moment had evaluated
  every subject as the first component, which inflated the residual SD
  and the objective.

- `est = "imp"`, `"impmap"`, `"qrpem"` and `"its"` now update a
  mu-referenced covariate coefficient (e.g. `wtcl` in
  `cl <- exp(tcl + wtcl * WT + eta.cl)`) once per iteration, through the
  mu regression, as NONMEM’s EM methods do. It also took the structural
  theta Newton step, so it moved twice per M-step.

- A fit whose theta-sensitivity columns do not line up with the thetas
  they score now stops with an error; a missing column used to shift
  every later theta’s score onto its neighbour’s column.

- npag and npb (and the imp covariance) no longer reuse a cached subject
  likelihood after a theta changes: `likInner0()` answered an unchanged
  eta from the previous thetas.

- SAEM on a hand-written `ll()` likelihood no longer drives a residual
  sd negative (`add.sd = -25.5` on theophylline,
  [\#1812](https://github.com/nlmixr2/nlmixr2est/issues/1812)). rxode2’s
  default safe [`log()`](https://rdrr.io/r/base/Log.html) scored a
  negative sd as about +36 per observation; SAEM now solves general
  likelihoods with `safeLog = 2`, as npag/npb do, so it scores `NaN`.

- SAEM gives a temporary eta only to `ll()` thetas that reach the
  likelihood outside the structural model (a residual sd, say). Eta-less
  structural thetas such as `tka` and `tv` behind `linCmt()` stay on the
  non-mu theta refinement; their temporary etas had absorbed residual
  variability, so the fit matches FOCEi again
  ([\#1812](https://github.com/nlmixr2/nlmixr2est/issues/1812)).

- `foceiControl(adjointGrad = TRUE)` with an eta in a bioavailability
  and a constant lag (or a constant modeled duration of an infusion)
  gave a silently wrong gradient: the eta tangent’s dose copy ran
  without that lag or duration. The copy now carries it; a lagged
  fixed-rate infusion keeps the forward gradient
  ([\#1829](https://github.com/nlmixr2/nlmixr2est/issues/1829)).

- `foceiControl(adjointGrad = TRUE)` now serves a bioavailability of
  bolus doses that reads time or a time-varying covariate (with or
  without an eta, `ADDL` and `SS = 1` too) instead of falling back to
  the forward gradient. A lag, rate or duration reading them, or such a
  bioavailability with a lag or infusion, stays on the forward gradient
  with its own message
  ([\#1829](https://github.com/nlmixr2/nlmixr2est/issues/1829)).

- A SAEM `mix()` fit with `mixProbMethod = "regress"` (the default)
  whose classification leaves a component empty now warns that it used
  soft EM instead, rather than falling back silently
  ([\#1923](https://github.com/nlmixr2/nlmixr2est/issues/1923)).

- A SAEM `mix()` fit with a general-likelihood endpoint
  (e.g. [`dt()`](https://rdrr.io/r/stats/TDist.html) or `ll()`) now
  classifies subjects for `mixProbMethod = "regress"` by that endpoint’s
  log-likelihood. Those endpoints added nothing to the classification,
  so every subject went to one component and the fit fell back to soft
  EM ([\#1923](https://github.com/nlmixr2/nlmixr2est/issues/1923)).

### Changed defaults

- A FOCEi-family fit of a model with `ini({})` priors now reports the
  `covMethod = "r"` covariance (R^-1, which includes the prior) by
  default, with a message, instead of the `"r,s"` sandwich, whose S has
  no prior term and so understated the standard errors of prior-informed
  parameters. An explicit `covMethod = "r,s"` or `"s"` is kept and adds
  a note to `$runInfo`; `covMethod = "analytic"` now falls back to `"r"`
  ([\#1989](https://github.com/nlmixr2/nlmixr2est/issues/1989)).

- Fast FOCE and FOCE+ (`est = "focef"`, `foceControl(fast = TRUE)`) now
  default to `outerOpt = "trust"`, as fast FOCEi already did.
  Gradient-only `nlminb` stopped on relative convergence well short of
  the minimum on ill-conditioned fits (6.7 OFV above it on the
  [\#1114](https://github.com/nlmixr2/nlmixr2est/issues/1114) model).
  AGQ and `adjointGrad` fits keep `nlminb`
  ([\#2099](https://github.com/nlmixr2/nlmixr2est/issues/2099)).

- `foceiControl(etaPolish =)` (also
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  and
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md))
  now defaults to `getOption("nlmixr2est.etaPolish", "newton")`, so a
  FOCEi, FOCE, AGQ or Laplace fit that uses the analytic outer gradient
  (`fast = TRUE`) takes the objective and the gradient at the eta mode
  (to `foceEbeTol` or the ODE noise floor) rather than where the inner
  optimizer stopped; a subject the polish cannot converge falls back to
  finite differences as before (FOCE+ refines its own mode and is
  unchanged). On the forward-sensitivity route this costs about 10-25%
  more fit time for FOCEi and up to twice as much for AGQ;
  `etaPolish = "none"` restores the previous behavior
  ([\#1695](https://github.com/nlmixr2/nlmixr2est/issues/1695)).

- `est = "saem"` now solves the burn-in (`nBurn`) iterations at a
  relative ODE tolerance of `1e-4` (`saemControl(burnRtol = 1e-4)`,
  absolute tolerance loosened by the same factor) and returns to the
  [`rxControl()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  tolerance for the EM phase, the covariance and everything after. This
  cut the burn-in time of a 120-subject ODE model by about a third. The
  burn-in tolerance follows `saemControl(sigdig=)` as `10^(-sigdig - 1)`
  when `sigdig` is set, and is always at least 10 times the main `rtol`,
  so the burn-in solves looser than the EM phase; `burnRtol = NULL`
  restores the previous behavior
  ([\#1608](https://github.com/nlmixr2/nlmixr2est/issues/1608)).

- Every tolerance derived from `sigdig` (ODE `rtol`/`atol`, optimizer
  convergence tolerances) now floors `sigdig` at 2, so a smaller
  `sigdig` is solved and optimized as `sigdig = 2` instead of failing
  rxode2’s own `sigdig >= 2` check. time of a 120-subject ODE model by
  about a third; `burnRtol = NULL` restores the previous behavior
  ([\#1608](https://github.com/nlmixr2/nlmixr2est/issues/1608)).

- `est = "saem"` now refines its non-mu-referenced thetas
  (`nonMuTheta = "regress"`) from the first iteration, in every phase
  (`saemControl(nonMuThetaStart = "all")`), with the exact-sensitivity
  Newton step described under New features (`nonMuThetaOpt = "newton"`).
  Previously the refinement started at half of `nBurn + nEm`, so
  extending either phase moved its start, and used a 25-evaluation
  newuoa search. `nonMuThetaOpt = "nelderMead"` is a derivative-free
  alternative with Monolix’s settings (at most 20 evaluations per non-mu
  theta, stopped at an absolute objective change of `1e-4`).
  `nonMuThetaMaxEval` is now a per-parameter budget, and also caps the
  general-likelihood bobyqa refinement, which previously ran up to 10000
  evaluations. The newuoa and bobyqa searches (non-mu and
  general-likelihood phi1) get at least 20 evaluations per free theta,
  not just the `2n+3` that builds their first quadratic model. Fits with
  a non-mu theta change; `nonMuThetaStart = "half"`,
  `nonMuThetaOpt = "newuoa"` and
  `nonMuThetaTol = .Machine$double.eps^0.25` (with `nonMuThetaMaxEval`
  near 25 divided by the number of free non-mu thetas) approximate the
  previous fits.

- `impmapControl(combSens=)` (and so
  [`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md))
  now defaults to `NULL`: a model whose endpoints are all untransformed
  Gaussians uses the separate theta-sensitivity model, which the E-step
  solves once per sample without the eta sensitivities
  ([\#1704](https://github.com/nlmixr2/nlmixr2est/issues/1704)); other
  models keep the combined build (`combSens = TRUE`, the previous
  default).

- `est = "laplace"` (and `"mlaplace"`, `"ilaplace"`) is now the Laplace
  approximation NONMEM uses for `METHOD=COND LAPLACE INTERACTION` (Wang
  2007, J Pharmacokinet Pharmacodyn 34:575, Eq. 15): the inner Hessian
  and the objective’s log-determinant use the exact second derivative of
  the conditional -2 log-likelihood in the ETAs. Previously a Gaussian
  endpoint used the Gauss-Newton FOCEi curvature, so the objective was
  identical to `est = "focei"`. Each Gaussian endpoint is now evaluated
  through its log-density, as `+ dnorm()` in the model does, which needs
  only first-order sensitivities and so works on every model
  (`linCmt()`, [`lag()`](https://rdrr.io/r/stats/lag.html), M2/M3/M4
  censoring, …). The analytic `fast` outer gradient does not apply, so
  the outer gradient is a finite difference. All Gaussian `laplace`
  objectives and estimates change; the previous results stay available
  as `est = "focei"`. `est = "flaplace"` computes the same objective
  from the analytic conditional Hessian
  ([\#1301](https://github.com/nlmixr2/nlmixr2est/issues/1301)). With
  M2/M3/M4 censoring the reported objective of the two routes still
  differs by a constant `2 * ncens * log(2 * pi)` (the estimates agree);
  NONMEM’s lies midway.

- FOCEi-family fits now scale a linear `theta` by its `|init|`
  (`foceiControl(scaleLinear = "abs")`, as NONMEM does) instead of
  `1/|init|` inside `scaleCband`. When a model has such a `theta`, the
  `"bobyqa"` outer search also restarts up to 3 times on a
  curvature-adapted scale (`scaleAdapt = NULL`); models whose thetas are
  all [`exp()`](https://rdrr.io/r/base/Log.html)-scaled are unchanged.
  On a 36-case simulated PK corpus with linear thetas this ended more
  than 0.1 below the old default on 87 of 180 fits, more than 0.1 above
  it on 1 (by 0.15), and never above the generating values’ objective
  (the old default did on 2). A mixture proportion, estimated as a
  log-odds, is scaled by 1 and does not count as linear.
  `scaleLinear = "inverse"` and `scaleAdapt = 0` restore the old
  behavior
  ([\#1320](https://github.com/nlmixr2/nlmixr2est/issues/1320)).

- `sigdig` now sets the ODE tolerances to `rtol = 10^(-2*sigdig)` and
  `atol = rtol/100` (floored at `rtol = 1e-12`) instead of
  `rtol = 10^-sigdig`, `atol = 10^(-sigdig-3)`. At the default
  `sigdig = 3` every `sigdig`-scaled method (FOCEi and its family, the
  nlm family, vae, emvi, nlme, …) now solves at rxode2’s own
  `rtol = 1e-6`, `atol = 1e-8` rather than `1e-3`/`1e-6`, which biased
  the FOCEi objective of an ODE model by up to several units against its
  `linCmt()` twin
  ([\#1131](https://github.com/nlmixr2/nlmixr2est/issues/1131)).
  `est = "nls"` no longer adds three orders on top (`1e-8` at its
  `sigdig = 4`). Fits of ODE models are slower and their objectives
  change.

- Fast FOCEi (`est = "foceif"` or `foceiControl(fast = TRUE)`) now
  defaults to `outerOpt = "trust"`, which uses the analytical outer
  Hessian. A fit that falls back to `fast = FALSE` (e.g. `linCmt()`)
  still uses `bobyqa`.

- The inner problem keeps its subject-level values (needs an rxode2 that
  stamps the blocks with the model that filled them): the inner
  objective evaluation is 14 to 28 % faster for models with such lines,
  with bit-identical results
  ([\#1808](https://github.com/nlmixr2/nlmixr2est/issues/1808)).

- FOCE `"nonmem"` with `fast = TRUE` and `etaPolish = "none"`: the eta
  Newton stops at the solve’s noise floor instead of backtracking on
  solves that can no longer reduce the score, as the default
  `etaPolish = "newton"` already did, which removes most of its
  population solves
  ([\#1804](https://github.com/nlmixr2/nlmixr2est/issues/1804)).

- FOCE gradient with `fast = TRUE`: the sensitivity model is no longer
  solved twice at the same etas when the eta Newton step leaves them
  unchanged; a gradient call is about 2x faster, with a bit-identical
  gradient
  ([\#1800](https://github.com/nlmixr2/nlmixr2est/issues/1800)).

- The FOCE and `ll()` Laplace analytic outer gradient reuses the
  objective point’s converged inner problem, as FOCEi does, instead of
  solving the inner problem a second time at every gradient call; a FOCE
  gradient call is up to 2x faster
  ([\#1725](https://github.com/nlmixr2/nlmixr2est/issues/1725)).

### New features

- `foceiControl(adjointGrad = TRUE)` forms the analytic gradient of
  FOCEi and FOCE with rxode2’s discrete adjoint instead of forward
  sensitivities in the structural parameters (it implies `fast = TRUE`,
  `etaPolish = "none"` and the `"nlminb"` outer optimizer unless given).
  liblsoda solves the states and their random-effect sensitivities once
  with its steps recorded, and one backward sweep over exactly those
  steps gives the exact inner Hessian, the log-determinant derivative
  and the gradient of the structural parameters that have no random
  effect; mu-referenced parameters and covariate coefficients follow
  from the adjoint vector alone. The gradient equals the forward one up
  to the solver tolerance; it pays off from about five states with
  several non-mu-referenced parameters, and is not faster on small
  models. Modeled bioavailability, lag, rate and duration (an eta in a
  bioavailability or lag for bolus and data-duration infusion records
  without steady state; no eta in the rate or duration of an infusion),
  steady-state doses (`SS = 1`), several endpoints, an eta in an initial
  condition, a fixed `mtime()` (constants or subject-constant
  covariates), FOCE+ and a transformed DV (`lnorm()`, or
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  with a fixed or an estimated lambda,
  [\#1667](https://github.com/nlmixr2/nlmixr2est/issues/1667)) are
  covered. A fit the route does not cover (another solver, `SS = 2`, a
  lag time with steady-state or additional (`ADDL`) doses, a modeled
  rate or duration with steady-state doses, replace/multiply records,
  `linCmt()`, `delay()`, an `mtime()` or time switch that moves with a
  parameter
  ([\#1877](https://github.com/nlmixr2/nlmixr2est/issues/1877)), AGQ,
  `ll()` endpoints, an estimated lambda with `LIMIT` (M2/M4) data, …)
  says why once and runs on the forward gradient; an rxode2 that reports
  the dose cases fixed (`rxode2:::.rxAdjointDoseFixes()`) covers
  `SS = 2`, a lag time with steady-state or `ADDL` doses and a modeled
  rate or duration with steady-state doses (without an eta) too. A
  subject rxode2 declines at run time is said once and takes the
  per-subject finite difference of a failed subject (as on the forward
  route) while the other subjects keep the adjoint gradient; when more
  than a quarter of the subjects are declined the fit starts again on
  the forward gradient. Nothing changes for a fit that does not set the
  option. The warm start of the inner optimizer gets the true
  `d eta-hat / d theta` of the adjoint route. Needs an rxode2 with the
  discrete adjoint (rxode2
  [\#2172](https://github.com/nlmixr2/nlmixr2est/issues/2172),
  [\#2174](https://github.com/nlmixr2/nlmixr2est/issues/2174),
  [\#2176](https://github.com/nlmixr2/nlmixr2est/issues/2176),
  [\#2177](https://github.com/nlmixr2/nlmixr2est/issues/2177)). A
  subject whose reversal passes through liblsoda steps past the
  stability limit of their formula (very fast absorption, a very stiff
  effect compartment, loose tolerances) is verified by rxode2’s
  per-subject check, which compares the reversed `d x / d eta` with the
  forward tangents the same solve carries (needs rxode2’s check slots;
  `options(nlmixr2est.adjointCheck = FALSE)` switches it off). A subject
  that fails the check is solved again with the same solver at 10, 100,
  … up to 100000 times tighter tolerance; only one that still fails
  takes the per-subject finite difference. The counts are said once per
  fit (`fit$env$nAdjCheck`). Without the check slots such a subject is
  declined as before.

- `foceiControl(adjointGrad = TRUE)` also forms the exact Laplace
  gradient of `est = "laplace"` fits and of explicit `ll()` endpoints
  from the discrete adjoint. The log-density is the model output; the
  adjoint model is the FOCEi one plus one contracted second-order state
  per state (`sum W d2x/deta2`, with `W = -H^-1/2` from the inner
  Hessian the objective evaluation at the same parameters computed), and
  one solve and one backward sweep give the log-determinant derivative
  and the gradient of every structural parameter (residual and
  distribution parameters included). The eta predictor of the warm start
  is the true `d eta-hat / d theta`. The per-subject reversal check, its
  tolerance ladder and the per-subject finite difference of a subject
  that still fails are those of the FOCEI route (one implementation). An
  observation at a zero prediction under a proportional error is a
  constant of the objective and is left out of the gradient. Censored
  observations (CENS / LIMIT) of a Gaussian endpoint are covered (the
  censored normal density is seeded with its partials up to the third
  order), on the transformed scale for `lnorm()`,
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  and the other transforms
  ([\#1875](https://github.com/nlmixr2/nlmixr2est/issues/1875));
  censored `t` / `cauchy` observations with a constant `nu` are seeded
  with the censored t density’s partials, and censored rows of other
  `ll()` endpoints keep their own density, as in the objective. An eta
  in a modeled bioavailability, lag, rate or duration, steady-state
  doses the engine does not cross, censored `t` endpoints with an
  estimated `nu`, `linCmt()`, `delay()`, AGQ and another solver keep the
  forward gradient and say why once. Nothing changes for a fit that does
  not set the option: `adjointGrad = TRUE` never changes the objective.

- With `options(nlmixr2est.outerHessianSweep = TRUE)` (off by default),
  `outerOpt = "trust"` (or a custom `outerOpt` function that reads
  `control$hessian`) forms its exact outer Hessian of a FOCEI fit, or of
  a FOCE fit with the variance frozen at eta = 0 (`foce = "nonmem"`; a
  second seeded sweep over the solve at eta = 0), or of a
  `foce = "foce+"` fit, or of an AGQ fit (`nAGQ > 1` with interaction:
  one seeded sweep per quadrature node and one at the mode) or a fit
  with `innerHessian = "conditional"` from one seeded reverse sweep over
  the recorded steps of one solve of the minimal second-order model,
  with rxode2’s pair quadratures, instead of finite differences of the
  third-order sensitivities over extra solves of the full second-order
  model. Such a fit keeps the minimal grid of the fast gradient and so
  gets both speed-ups. The decision is made once when the model is built
  and is part of the model cache key. A fit that asks for the sweep and
  is not covered (the conditional determinant
  `detHessian = "conditional"`, AGQ without interaction or with a
  clamped grid, a fixed-step or GPU solver, a `linCmt()` model (by
  design: the sweep needs an ODE solve, and solving the model as ODEs
  instead was no faster for one- and two-compartment models),
  compartment-off or EVID 7 records, a dosing modifier thatw reads an
  eta or a structural theta together with steady-state doses, multiply
  records or equations that read time, an rxode2 without the pair
  quadratures) says why once and keeps the full grid and the existing
  Hessian. With an rxode2 whose pair rows cross event records
  (nlmixr2/rxode2#2180) the sweep also serves data with steady-state
  doses (`ss = 1` and `ss = 2`, boluses and infusions, any number per
  subject), replace and multiply records, EVID 2, missing-DV and MDV = 1
  records, and models whose bioavailability, lag time, rate or duration
  reads an eta (boluses and infusions; such a model keeps the full
  second-order grid and the sweep runs on it). If the engine refuses a
  subject at run time, the Hessian call fails with the reason and
  `trust` continues with its BFGS update for the rest of the fit (a
  warning names the reason). The Hessian call does not re-evaluate the
  objective when it is asked at the theta of the last objective
  evaluation: the EBEs of that evaluation are reused (the removed inner
  solves are about half the time of a call on a 5-state, 4-eta model).
  Only the sweep route does this; without the option the Hessian is
  formed as before. The covariance step takes its R matrix from the same
  sweep, for FOCEI, both FOCE variants and AGQ: one forward-minimal
  solve and one backward sweep at the final estimates, with the Omega
  elements on the natural scale, in place of the `2 * npar + 1` exact
  gradients of `covGrad = TRUE`, the `npar^2` objective stencil of the
  default, or the `1 + 2q` augmented solves of `covMethod = "analytic"`;
  S comes from the exact per-subject scores. A fit the sweep does not
  cover, or a run-time refusal, keeps the covariance it had and says so
  once; `fit$env$covRSweep` is `TRUE` and `fit$env$covRSource` is
  `"sweep"` when it served.

- The fast FOCEI/FOCE gradient (`foceiControl(fast = TRUE)`) now
  integrates only the second-order sensitivity rows it reads (eta x
  direction, each pair once) instead of the full ordered grid, which
  cuts the states of its augmented model by about half (warf3: 219
  to 90) and the gradient time by 1.5 to 3 times, with the same gradient
  to solver tolerance. It needs rxode2 with `.rxSens(symmetric = TRUE)`
  over a `vars2` subset (nlmixr2/rxode2#2167) and otherwise keeps the
  full grid. Models with a modeled `f()`/`alag()`/`rate()`/`dur()` use
  it too (needs nlmixr2/rxode2#2168); a layout rxode2 refuses keeps the
  full grid. The analytic outer Hessian of `outerOpt = "trust"`
  (`outerTrustHessian = "auto"`/`"analytic"`, the default for fast
  FOCEI) or `"nlminb"` (`outerTrustHessian = "analytic"` only; its
  default curvature is BFGS) reads the theta-theta rows, so a fit that
  uses it keeps the full grid (for FOCEI/FOCE and AGQ); the smaller grid
  serves the gradient-only optimizers (e.g. `outerOpt = "lbfgsb3c"`,
  `"nlminb"` with its default curvature, or
  `outerTrustHessian = "bfgs"`/`"fd"`; a custom `outerOpt` function
  always keeps the full grid) and `ll()`, which has no analytic outer
  Hessian.

- `saemControl(nmcCov = )` runs the `covMethod = "sa"` covariance phase
  with more Markov chains than the `nmc` estimation chains; the extra
  chains start from the estimation chains and the estimate is unchanged.

- The same smaller sensitivity grid now serves the fast `ll()` gradient
  (second order, and the third-order eta x eta x direction block stored
  once per unordered triple: warf3 ll() 516 to 240 states, about 2.5
  times faster gradient) and the fast adaptive Gaussian quadrature
  gradient (`nAGQ > 1`), with the same gradient to solver tolerance. The
  `ll()` case needs the rxode2 change in nlmixr2/rxode2 that stores
  third-order triples once; without it that model keeps the full grid.

- The analytic covariance (`covMethod = "analytic"`),
  conditional-Hessian and AGQ Hessian sensitivity models, and the
  full-grid outer model of the analytic outer Hessian (the default
  `outerOpt = "trust"` fit), now store each second-order pair once,
  which is the half the reader mirrors anyway (warf3: 219 to 135 states,
  theo: 26 to 20). Covariances and objectives are unchanged; a model
  with a modeled `f()`, `alag()`, `rate()`, `dur()` or an `mtime()`
  keeps the full grid. Needs a rxode2 with `.rxSens(symmetric = TRUE)`;
  older rxode2 builds the full grid as before.

- [`foceiOuterOptRegister()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiOuterOptRegister.md)
  registers an outer optimizer for the FOCEi family by name, saying
  whether it uses the gradient, so `foceiControl(outerOpt = "<name>")`
  can use it. The built-in optimizers are registered the same way; the
  extending vignette shows how.

- `foceiControl(etaPriorWeight=)` weights the random-effect prior of the
  individual objective for `est = "posthoc"`: a scalar, or one value per
  eta, giving the prior `eta' W Omega^-1 W eta` with
  `W = diag(sqrt(w))`. Weights below 1 loosen the prior and above 1
  tighten it; the default `1` is unchanged. A fit with outer iterations
  refuses weights other than 1
  ([\#1736](https://github.com/nlmixr2/nlmixr2est/issues/1736)).

- `est = "saem"` now refines its non-mu-referenced thetas by default
  with one step-halved Newton step per iteration from exact
  sensitivities of the saem model
  (`saemControl(nonMuThetaOpt = "newton")`; Gauss-Newton information for
  Gaussian endpoints, BHHH for general likelihoods, rxode2’s event jump
  sensitivities for `alag`/`F`/`rate`/`dur` thetas) instead of a
  Nelder-Mead search. A step usually costs one extra solve plus one
  objective evaluation rather than up to 20 evaluations per non-mu
  theta, though every solve of the fit carries the extra sensitivity
  states. On seven benchmark models it was faster than Nelder-Mead on
  six, matched its objective, and avoided the Nelder-Mead failures seen
  on a lag/bioavailability model. `matExp()` models keep the
  matrix-exponential solve, with the state sensitivities as extra
  compartments, censored (M2/M3/M4) general likelihoods score each
  censored row exactly, and general-likelihood `mix()` models weight
  each component’s score by the subject’s membership
  ([\#1861](https://github.com/nlmixr2/nlmixr2est/issues/1861)). Models
  it cannot differentiate (delay/lag(), a censored
  [`t()`](https://rdrr.io/r/base/t.html) whose degrees of freedom is a
  non-mu theta) use `"nelderMead"` (bobyqa for general likelihoods), as
  the M-step note reports. Normal-model `mix()` fits keep the stochastic
  update of their non-mu thetas.

- `est = "npag"` and `est = "npb"` now fit their structural “regressor”
  thetas (non-mu, no eta) with one step-halved Newton step per cycle on
  the marginal likelihood from exact theta sensitivities, including the
  event jump sensitivities of `alag`/`F`/`rate`/`dur` thetas, instead of
  moving them inside the residual bobyqa
  (`npagControl(nonMuThetaOpt = "newton")`; `"bobyqa"` keeps the
  previous search). Residual thetas with sensitivities take the same
  step, on the marginal likelihood rather than the
  extended-least-squares plug-in. A `mix()` model’s component thetas
  take the step with each subject’s posterior split over support points
  and components; the proportions keep their own update. On four
  simulated lag-time datasets the fits were about 3 times faster and
  reached a lower objective on all four (by 50 to 62), with the residual
  SD closer to the simulated value. Without the Newton step their Psi
  builds no longer solve theta-sensitivity states nobody reads.

- The FOCEI-family analytic outer gradient (forward, discrete and
  adjoint routes) no longer builds the second derivatives of the inverse
  Omega, which it discarded: they cost O(no^2 neta^3) per gradient call
  (185 of 341 M instructions at 16 etas). The covariance step still
  computes them. Results are unchanged.

- `saemControl(nmc = "auto")` is the new default and picks the number of
  chains from the data: 3 for 25 subjects or fewer, sparse sampling
  ([`rxode2::rxSparseRich()`](https://nlmixr2.github.io/rxode2/reference/rxSparseRich.html),
  sparsest endpoint), `mix()` models or residual parameters sampled
  through temporary etas, 1 for 50 or more richly sampled subjects, and
  2 otherwise. Large richly sampled fits run about 3 times faster.
  `nmc = 3` restores the old behavior and `nmc = "monolix"` uses
  Monolix’s rule, `ceiling(50 / N)` chains. `fit$saemNmc` reports the
  number of chains the fit ran
  ([\#1607](https://github.com/nlmixr2/nlmixr2est/issues/1607)).

- The analytic outer gradient and `covMethod = "analytic"` covariance
  now handle a structural parameter that is the mu-reference of more
  than one random effect (one typical value entering two parameters,
  each with its own eta), which previously fell back to finite
  differences. The parameter takes its own sensitivity direction instead
  of reusing one eta’s.

- The analytic outer gradient (`fast = TRUE`, also the adjoint route)
  takes a mu-referenced covariate coefficient on an eta with a
  subject-constant covariate
  (`cl <- exp(tcl + wtcl * log(WT / 70) + eta.cl)`) in closed form: its
  row is the eta’s times the subject’s value of the covariate term
  (`log(WT / 70)`), so it no longer needs a sensitivity direction
  (adjoint: no sweep). Time-varying covariates keep their direction. The
  analytic outer Hessian is not offered for such a fit.

- `covMethod = "analytic"` is faster: every FOCEI/FOCE fit without IOV
  or AGQ assembles the observed information in the C++ (f, R) kernel
  instead of the per-subject R code, and the third-order eta terms take
  one central difference at the covariance solve tolerance instead of a
  Richardson pair at `1e-12` (`1 + 2 neta` augmented solves instead of
  `1 + 4 neta`). Standard errors move by less than `1e-7` relative; the
  step takes 4 to 9 times less time on models with several etas.

- With an rxode2 that provides subject-level values (rxode2
  [\#1726](https://github.com/nlmixr2/nlmixr2est/issues/1726)), pooled
  ODE solves used them: a pool model given a block got its own, so no
  model read a block laid out for another. A peer was refused one while
  the solved model kept such values. With an older rxode2 every model
  computed these lines on each call, as before. Fits were unchanged
  either way (`options(rxode2.subjConst = FALSE)` gives identical
  results).

- `foceiControl(covGrad = )` now follows `fast`: `TRUE` for
  `fast = TRUE`, `FALSE` otherwise (`TRUE` or `FALSE` given explicitly
  is kept; `fast = FALSE` is unchanged). On a `fast = TRUE` fit, the
  full covariance takes `S` from the exact per-subject scores of the
  analytic gradient and `R` from central differences of the exact
  gradient (`2 * npar + 1` gradients instead of the objective’s `npar^2`
  stencil). The gradient at each perturbed point is taken at the modes
  predicted to first order for FOCEI and FOCE, so no inner problem is
  re-solved there (`fit$env$covRGrad` marks it). The covariance step of
  a FOCEI fit is one to two orders of magnitude faster; a Laplace fit
  gains about a factor of two, since its theta-only stage still uses the
  stencil. The estimates and objective are the same. A fit it does not
  cover (a mixture, a prior, a penalty, a subject on the
  finite-difference gradient, `covFull = FALSE`) takes the
  finite-difference covariance as before, silently; an explicit
  `covGrad = TRUE` says so in one message. **Disadvantage:** for
  singular or non-identifiable models the installed covariance method or
  the standard errors can differ from before (`"r,s"` can fall back to
  `"r"`), and a model with collinear parameters can get no standard
  errors, with a message that names the parameters. Known cases: a
  Poisson Laplace fit (standard errors of 0.18 / 0.23 / 0.04 before, 5.3
  / 5.3 / 1.05 now: the old route was the better one there), a model
  whose `f(depot)` is confounded with other parameters, and one with
  `tcl1` and `tcl2` as two clearances. `covGrad = FALSE` gives the
  previous covariance.

- [`nlmixr2ModelAverage()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverage.md)
  averages the individual predictions of several candidate models (fits
  or
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  tables) with per-model or per-subject weights, or with weights
  computed from the fits (`"aic"`, `"bic"`, or the per-subject objective
  contributions with `"obji"`); non-numeric columns that differ between
  models are dropped with a message instead of erroring
  ([\#1735](https://github.com/nlmixr2/nlmixr2est/issues/1735)).

- [`nlmixr2ModelAverageModel()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverageModel.md)
  combines candidate fits into one rxode2 simulation model that switches
  between them with the `nlmixr2Model` parameter
  ([\#1735](https://github.com/nlmixr2/nlmixr2est/issues/1735)).

- [`nlmixr2ModelAverageSim()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2ModelAverageSim.md)
  simulates a new scenario from a model average: each subject’s model is
  drawn with its weight and returned in the `model` column, with that
  model’s `pred`, `ipred` and `sim`
  ([\#1735](https://github.com/nlmixr2/nlmixr2est/issues/1735)).

- A power-law covariate written outside
  [`exp()`](https://rdrr.io/r/base/Log.html), as in
  `exp(tcl + eta.cl) * (WT/70)^clWt`,
  `exp(tcl) * exp(eta.cl) / (WT/70)^clWt` or with the base computed in
  the model, is now fit by every mu-referenced method (except with
  `fast = TRUE`) as the equivalent
  `exp(tcl + eta.cl + clWt*log(WT/70))`, so `clWt` is mu-referenced
  (“mu6”, noted with the fitted term in the fit, as in
  `mu6 item: clWt * log(WT/70)`). The fit reports the model as written
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724),
  [\#2611](https://github.com/nlmixr2/nlmixr2est/issues/2611)).

- A natural-scale typical value, as in `v <- tv * exp(eta.v)`, is now
  fit by every mu-referenced method (except with `fast = TRUE`) as the
  equivalent `exp(log(tv) + eta.v)`, or `-exp(log(-tv) + eta.v)` for a
  negative one, with `tv` and its standard error back-transformed for
  the report (“mu7”, noted as `mu7 item:`; it combines with mu5/mu6
  factors on the same line). The bounds pick the sign; with an open
  bound the start does, and a note says the other sign is excluded.
  Finite bounds on both sides of 0, or a start of 0, keep the model as
  written. The bounds stay in force as `log(bounds)` (or `log(-bounds)`)
  on the log-scale theta wherever the method enforces bounds (`saem` and
  the focei family); otherwise a note says they are not
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724)).

- The mu6 and mu7 forms are also found when the parameter is built over
  several lines, as in `tvv <- tv * (WT/70)^b` then
  `v <- tvv * exp(eta.v)`: the parameter is read as symengine loads the
  model, and the intermediates it no longer needs are left out of the
  fit. Every rewrite is checked to give the model’s own values, and the
  tables report the intermediates as written
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724)).

- The mu5 form `(1 + theta*SEX)`
  ([\#1315](https://github.com/nlmixr2/nlmixr2est/issues/1315)) is now
  part of the same rewrite engine, so it combines with mu6 and mu7 on
  one line and is read through intermediates too; it is noted as
  `mu5 item:`
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724)).

- A parameter assigned through an `if`/`else` (including `else if`, an
  `if` with no `else`, and the parameter line itself in an `if`) is read
  as symengine loads it, with the factors every branch shares taken out,
  so the typical value is mu-referenced instead of left as written
  ([\#1724](https://github.com/nlmixr2/nlmixr2est/issues/1724)).

- The FOCEi and nlm-family fit setups compile their prediction, inner
  and sensitivity models in the background and join them before the fit;
  the fit is unchanged. This is on by default with an rxode2 whose
  background compiles default on (nlmixr2/rxode2#2089);
  `options(rxode2.compile.async = FALSE)` compiles as before. As many
  build at once as rxode2 allows for the fit’s
  `rxControl(compileCores=)` (by default its `cores`) or
  `options(rxode2.compile.jobs=)`; a failed build errors as a
  synchronous one does
  ([\#1618](https://github.com/nlmixr2/nlmixr2est/issues/1618)). The
  add-error-scale check
  ([\#1383](https://github.com/nlmixr2/nlmixr2est/issues/1383)) parses
  the simulation model instead of compiling it.

- `fit$etaBar` tests whether each ETA’s mean is zero (`eta`, `mean`,
  `se`, `statistic`, `p.value`, `n`, read from `$shrink`), leaving out
  fixed, zero-variance and uninformative ETAs; `fit$etaBarSignificant`
  is `TRUE` when any p-value is below 0.05, and the fit notes those ETAs
  in `$runInfo`
  ([\#1733](https://github.com/nlmixr2/nlmixr2est/issues/1733)).

- `fit$shrink` has a new `sd shrinkage (uncentered, %)` row, the
  root-mean-square form `(1 - sqrt(mean(eta^2)/omega)) * 100` that some
  other tools report; the existing centred rows are unchanged
  ([\#1728](https://github.com/nlmixr2/nlmixr2est/issues/1728)).

- `fit$shrink` has two new rows, `ebv var shrinkage (%)` and
  `ebv sd shrinkage (%)`: eta shrinkage from each subject’s conditional
  variance (`fit$phiC`, the inverse inner Hessian at the EBE),
  `100 * mean(phiC[j, j]) / omega[j, j]`, which does not depend on the
  spread of the EBEs. A SAEM fit takes each subject’s conditional
  variance from its own MCMC chains over the last half of the `nEm`
  iterations (the draws
  [`addCondDist()`](https://nlmixr2.github.io/nlmixr2est/reference/addCondDist.md)
  reuses; not IOV fits). The rows are `NA` for fits with neither,
  mixture models and occasion (IOV) etas; the existing rows are
  unchanged
  ([\#1734](https://github.com/nlmixr2/nlmixr2est/issues/1734)). After
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  or `setOfv(fit, "focei")`, a SAEM fit also has
  `ebv focei var/sd shrinkage (%)` rows (`foce` for
  `setOfv(fit, "foce")`) from that pass’s `phiC`.

- `agqControl(agqCheck = TRUE)` re-evaluates an `est = "agq"` objective
  at the final estimates with `nAGQ` and `nAGQ + 2` nodes, without
  re-optimizing, and notes in `$runInfo` a change above `agqCheckTol`.
  The comparison is kept as `fit$agqCheck` and the per-subject
  contributions as `fit$agqCheckInd`
  ([\#1745](https://github.com/nlmixr2/nlmixr2est/issues/1745)). With
  `agqRefine = TRUE`, a single-eta fit is re-fit from its estimates with
  `nAGQ + 2` until the check passes or `nAGQ` would exceed
  `agqRefineMax`.

- `saemControl(nmcEm =)` sets how many of the `nmc` MCMC chains the EM
  phase keeps: the burn-in runs all `nmc` chains, then SAEM continues
  with the first `nmcEm` and solves only those. The default (`NULL`)
  keeps `nmc`; with `nmc = "auto"` or `"monolix"` it is capped at the
  chosen count
  ([\#1762](https://github.com/nlmixr2/nlmixr2est/issues/1762)).

- `saemControl(nuFirst = 20)` sets the multiplier of the MCMC kernel
  steps in SAEM’s first iteration, previously hard-coded at 20
  ([\#1609](https://github.com/nlmixr2/nlmixr2est/issues/1609)).

- `saemControl(emStepExp=)` sets the step-size exponent of the SAEM EM
  phase: the k-th EM iteration takes the step `1/(k + 1)^emStepExp`
  (`1/k^emStepExp` with `nBurn = 0`). The default 1 keeps the previous
  schedule; Monolix uses 0.7.

- The imp covariance (`covMethod = "imp"`, the `imp`/`impmap` default)
  no longer solves the model at the finite-difference points that move a
  theta and an Omega parameter: Omega enters only the eta prior, so each
  such point reuses its theta’s diagonal leg. The standard errors are
  unchanged; on a 7-parameter `imp` fit the whole fit took 42 s instead
  of 79 s ([\#1696](https://github.com/nlmixr2/nlmixr2est/issues/1696)).

- The imp covariance’s finite-difference Hessian now takes each
  theta-theta cross term from two new points (the (+,+) and (-,-)
  corners and the diagonal legs) instead of four. At the stencil’s step
  this is as accurate as the four-point form; standard errors move by
  less than 1%. `impmapControl(covCrossLegs = 4)` (or
  `impCovControl(covCrossLegs = 4)` for `setCov(fit, "imp")`) restores
  the four-point form
  ([\#1696](https://github.com/nlmixr2/nlmixr2est/issues/1696)).

- `foceiControl(dropZeroSens = TRUE)` (default
  `getOption("nlmixr2est.dropZeroSens", TRUE)`; the old name
  `sensPrune=` and option `nlmixr2est.sensPrune` still work, with a
  one-time message for the argument; giving both with different values
  is an error) leaves structurally zero sensitivity states, such as the
  depot’s sensitivity to clearance, out of the inner and outer
  sensitivity models of a FOCEi-family fit. The objective and gradients
  are unchanged to solver tolerance. It needs an rxode2 whose
  `.rxSens()` has `prune=` and has no effect otherwise;
  `matExp()`/`indLin()`, `linCmt()` and lag-variable models, data with
  replace/multiply events or a compartment turned off, and fits with an
  estimation interceptor stay unpruned. The third-order states of the
  Laplace `ll()` outer model are pruned too (warfarin PK/PD: 180 to 78
  states).

- New
  `foceiControl(etaPolish = getOption("nlmixr2est.etaPolish", "none"))`
  for `fast = TRUE` fits. The analytic outer gradient is exact only at
  the eta mode, but the inner optimizer stops at its own tolerance, so
  the reported objective and the gradient carried an error of about that
  tolerance (FOCE `"nonmem"` up to 1e-4 relative). `"newton1"` takes one
  exact-Hessian Newton step per subject after the inner optimizer (FOCEI
  and AGQ: kept only if the subject’s objective does not rise);
  `"newton"` iterates to round-off. Objective and gradient are then
  evaluated at the same eta.

- With the eta polish (`etaPolish != "none"`, the default is `"newton"`)
  and `nAGQ > 1`, the quadrature nodes are evaluated once, at the
  polished eta, and the polish stops without a confirming solve once its
  step is at round-off. Fits with `etaPolish = "none"` are unchanged.

- The analytic FOCEi outer gradient and covariance (`fast = TRUE`) now
  reuse the eta sensitivities for structural thetas that act only
  through a parameter carrying an eta, whatever the covariate model
  (maturation, Emax, natural-scale shifts and typical values, power
  exponents outside [`exp()`](https://rdrr.io/r/base/Log.html)), so
  these no longer integrate their own sensitivity equations (“extended
  mu-referencing”; `foceiControl(muRefExt = FALSE)` disables it).

- `foceiControl(sigmaSkip = FALSE)` replaced the `FOCEI_NO_SIGMA_SKIP`
  environment variable for building the residual-error parameters’ zero
  prediction sensitivities in the analytic gradient and covariance.

- `linCmt()` models get the exact inner Hessian and the analytic `fast`
  outer gradient when the installed rxode2 and rxode2lincmt
  differentiate `linCmt()` twice (nlmixr2/rxode2lincmt#17): an `ll()` +
  `linCmt()` FOCEi fit no longer uses the Shi21 finite-difference inner
  Hessian, and `innerHessian = "conditional"` (`est = "flaplace"`) works
  for `linCmt()`. Both match the same model written as ODEs. With an
  older rxode2 / rxode2lincmt the previous behavior (finite differences,
  `fast = FALSE`) is kept, and so is a `linCmt()` model with a modeled
  bioavailability (`f()`), whose second derivatives the reads do not
  cover. Models with the `linCmt()` sensitivity carry (time-varying
  covariates) get the exact `ll()` inner Hessian through rxode2lincmt’s
  eta-space carry, under `locf` and `nocb`, except with a modeled
  bioavailability or lag on the doses (the finite difference stays). A
  subject whose exact inner Hessian is not finite (the second-order
  `linCmt()` reads do not yet follow a modeled lag, rate or duration, or
  a replace/multiply record) uses the finite difference instead, with a
  `$runInfo` note; the full conditional Hessian, which has no such
  fallback, refuses `linCmt()` with a modeled lag, rate or duration.
  With an rxode2lincmt that can switch its second-order steps per
  thread, only the models that read them (the exact inner Hessian and
  the outer gradient models) take them
  ([\#1498](https://github.com/nlmixr2/nlmixr2est/issues/1498)).

- `est = "its"`
  ([`itsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/itsControl.md))
  adds the iterative two-stage method: each iteration takes every
  subject’s MAP etas and conditional covariance from the FOCEi inner
  problem, then updates the mu-referenced thetas and Omega in closed
  form (with the conditional-covariance correction) and the remaining
  thetas and residual error on the conditional likelihood. The reported
  objective is FOCE(i) at the final estimates, and an ITS fit makes a
  quick warm start, e.g. `nlmixr2(fitIts, est = "focei")`
  ([\#1460](https://github.com/nlmixr2/nlmixr2est/issues/1460)).

- `saemControl(autoStop = TRUE)` stops the SAEM EM phase once every
  parameter’s half-window drift is within `stopRtol`/`stopAtol` or twice
  its Monte-Carlo error for `stopConsecutive` windows of `stopWindow`
  iterations; `nEm` becomes a maximum and the stop is recorded in
  `fit$saemAutoStop`
  ([\#1411](https://github.com/nlmixr2/nlmixr2est/issues/1411)).

- The `covMethod = "sa"` covariance phase applies the same window to the
  diagonal of its running Fisher information and stops once it is
  stationary (`saemControl(saCovAutoStop = TRUE)`, the default), so
  `nSaCov` becomes a maximum; the stop is recorded in
  `fit$saemSaCovStop`. `setCov(fit, "sa")` stops the same way
  (`saControl(saCovAutoStop = TRUE)`)
  ([\#1411](https://github.com/nlmixr2/nlmixr2est/issues/1411)).

- `saemControl(muNonCentered = TRUE, omegaNonCentered = TRUE)`
  interweave non-centered updates of the mu-referenced random effects
  into SAEM (Yu and Meng 2011): after the M-step each free
  intercept-only mean is shifted, and each estimated variance rescaled,
  with every subject’s (standardized) deviation held fixed, scored on
  the data likelihood by one BHHH step with NONMEM’s step-halving rule.
  The ordinary update barely moves the mean or variance of a random
  effect the individual data say little about; on Bauer’s
  gamma-distributed CL/V1 benchmark the steps took the
  intercompartmental clearance from 0.85-0.88 to 0.74 (truth 0.74) and
  its variance to within 10% of the truth. Off by default: on
  well-informed models they change nothing and cost model solves.
  `nonCenteredPhase = "burnin"` restricts them to burn-in.

- `saemControl(etaMat=)` starts every SAEM MCMC chain at given etas: a
  prior fit’s EBEs (`saemControl(etaMat = fit)`), a data frame with an
  `ID` column or a subject-by-eta matrix. The default (`NULL`) keeps the
  random start
  ([\#1482](https://github.com/nlmixr2/nlmixr2est/issues/1482)).

- `foceiControl(fast = TRUE)` now uses the analytic outer gradient for
  models with inter-occasion variability, under both
  `iovMethod = "theta"` and `"omega"`, instead of falling back to finite
  differences
  ([\#1377](https://github.com/nlmixr2/nlmixr2est/issues/1377)).

- When a fit’s tables step fails and the fit is returned without its
  tables,
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  now raises a [`warning()`](https://rdrr.io/r/base/warning.html) and
  sets `fit$tablesDropped` to `TRUE` so a script can test for it; adding
  the tables later with
  [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md)
  clears it
  ([\#1354](https://github.com/nlmixr2/nlmixr2est/issues/1354)).

- `agqControl(agqRule=)` selects the quadrature rule of the agq family:
  `"hermite"` (default, unchanged), `"legendre"` (Gauss-Legendre over
  `agqNsd` conditional SDs) or `"stieltjes"` (radial shells set by
  `agqGrid = c(nr, ns, r0, r1)`, NONMEM’s `GRID=`). Every rule is
  centred on the EBE, so all are exact for a model linear in the etas
  ([\#1139](https://github.com/nlmixr2/nlmixr2est/issues/1139)).

- `agqControl(agqCenter=)` places the quadrature grid: `"mode"`
  (default, re-centred on each EBE), `"start"` (placed on the EBEs and
  eta Hessians of the first evaluation, then fixed, as NONMEM’s
  `STIELTJES` integrating stage) or `"prior"` (one grid on
  `N(0, Omega)`)
  ([\#1139](https://github.com/nlmixr2/nlmixr2est/issues/1139)).

- `est = "stieltjes"` is a two-stage method after NONMEM’s
  `$ESTIMATION STIELTJES`: a conditional first stage
  (`stieltjesControl(stage1 = "focei")`, `"foce"` or `"laplace"`)
  supplies starting estimates, then the integrated likelihood is
  minimized on a Stieltjes grid placed at each subject’s EBE and eta
  Hessian at those estimates and held fixed. The first stage’s objective
  and estimates are kept in `fit$stieltjesStage1`
  ([\#1139](https://github.com/nlmixr2/nlmixr2est/issues/1139)).

- [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  and `tableControl(npde = TRUE)` now also return `EWRES`, the Monte
  Carlo weighted residual from `EPRED` (as NONMEM’s `EWRES`; Monolix
  calls it `PWRES`): `Sigma^(-1/2) (y - EPRED)` from the same
  simulations’ mean and covariance, with no extra simulation. Unlike
  NPDE it keeps the residual’s magnitude; it uses only the first two
  moments, so a skewed marginal can show bias even under the true model.
  Subjects with a censored observation or no more simulations than
  observations get `NA`. `tableControl(ewresMethod = "cholesky")`
  decorrelates it by the Cholesky factor instead of the default
  symmetric inverse square root, and `fit$PWRES` is an alias for the
  column ([\#1390](https://github.com/nlmixr2/nlmixr2est/issues/1390)).

- SAEM no longer evaluates the model on dose records when it reads its
  predictions after each solve; estimates are unchanged
  ([\#1350](https://github.com/nlmixr2/nlmixr2est/issues/1350)).

- `addCondDist(fit)` samples each subject’s conditional distribution of
  the etas at the final estimates of a fit from any estimation method
  and stores its mean and SD as `fit$condDist` (`keepSamples = TRUE`
  keeps the draws). By default it importance-samples around each
  subject’s mode with the population parameters held
  ([\#1378](https://github.com/nlmixr2/nlmixr2est/issues/1378)).
  `method = "saem"` uses the SAEM MCMC instead: a SAEM fit’s own last
  iterations when they are enough, otherwise the kernels held at the
  fit’s estimates; it is the default for SAEM fits.
  `fit$condDistShrinkage` is the eta shrinkage from the conditional
  variances, `100 * mean(SD^2) / omega`. The new vignette “Individual
  random effects and their conditional distribution” describes the mode,
  SAEM’s mean and the conditional distribution of any fit.

- `etaSamples(fit, n)` draws each subject’s etas from their conditional
  distribution at a fit’s estimates, as a long data frame (`ID`, `draw`,
  one column per eta) that `rxSolve(fit, params = , nStud = n)` takes to
  simulate each subject with its own uncertainty. `method = "laplace"`
  draws from the normal at each subject’s mode with the inverse inner
  Hessian; `method = "mcmc"` runs a Metropolis-Hastings chain per
  subject on the exact joint density, with that normal as its proposal;
  `method = "imp"` resamples
  [`addCondDist()`](https://nlmixr2.github.io/nlmixr2est/reference/addCondDist.md)’s
  importance samples; `method = "fit"` reuses a SAEM fit’s chains or an
  emvi fit’s variational posterior. The default `method = "auto"` reuses
  the fit’s own draws when it holds enough, and otherwise runs `"mcmc"`
  ([\#1410](https://github.com/nlmixr2/nlmixr2est/issues/1410)).

- A `saem` fit with a theta that is not updated in closed form now notes
  which thetas the M-step updates in closed form, numerically
  (`nonMuTheta = "regress"`) or stochastically (`nonMuTheta = "eta"`);
  the note is kept in `fit$runInfo`, and `fit$saemMstep` lists the
  update of every theta
  ([\#1480](https://github.com/nlmixr2/nlmixr2est/issues/1480)).

- Estimation now warns before fitting when an `lnorm()` or
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  endpoint has uncensored observations with `DV <= 0`, which these
  transforms silently clamp, e.g. `2 DV <= 0 on lnorm endpoint 'cp'`
  ([\#1510](https://github.com/nlmixr2/nlmixr2est/issues/1510)).

- A combined (`add() + prop()` or `add() + pow()`) error model whose
  additive SD starts below 1% of that endpoint’s own median `|DV|` now
  warns before estimation and suggests a start of about 10% of it; the
  initial estimate is not changed
  ([\#1383](https://github.com/nlmixr2/nlmixr2est/issues/1383)).

- `stopFile = "stop"` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  and the nlm-family controls
  ([`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md),
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md),
  [`bobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/bobyqaControl.md),
  [`uobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/uobyqaControl.md),
  [`newuoaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/newuoaControl.md),
  [`lbfgsb3cControl()`](https://nlmixr2.github.io/nlmixr2est/reference/lbfgsb3cControl.md),
  [`n1qn1Control()`](https://nlmixr2.github.io/nlmixr2est/reference/n1qn1Control.md),
  [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md),
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md))
  ends a running fit gracefully once that file is created: FOCEi and the
  nlm family continue from the lowest objective evaluated so far and
  SAEM ends at the current iteration; the file is removed and “stopped
  early by user request” is noted in `$runInfo`
  ([\#1507](https://github.com/nlmixr2/nlmixr2est/issues/1507)).

- `maxTime = 600` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  and the nlm-family controls sets a wall-clock limit in seconds: once
  it is reached the optimization or the SAEM iterations end as for
  `stopFile`, the fit is finalized from its current state and “stopped
  at the time limit” is noted in `$runInfo`
  ([\#1514](https://github.com/nlmixr2/nlmixr2est/issues/1514)).

- `foceiControl(trustPolish = TRUE)` (and `steihaugPolish`) now polishes
  each converged trust ETA solve by re-entering it at the squared
  `trustFterm`/`trustMterm` instead of taking Newton steps. The
  objective at fixed parameters then varies by about 2e-5 across
  warm-start ETAs (0.0054 before on `pheno_sd`); the default is
  unchanged
  ([\#1152](https://github.com/nlmixr2/nlmixr2est/issues/1152)).

- `saemControl(nu1B=)` adds NONMEM’s proposal kernel mode 1B
  (`ISAMPLE_M1B`) to SAEM’s E-step: independence proposals from each
  subject’s running conditional mean and covariance of its random
  effects, which mixes much faster when the posterior is narrow or
  correlated relative to `omega`. Off by default; `nb1B` (start
  iteration, default 10) and `kappa1B` (NONMEM’s `IKAPPA`) tune it, and
  `$saem$accept1B` reports its acceptance rate.

- `foceiControl(ebeCheck = TRUE)` probes each subject’s final EBE at
  `+/- ebeCheckStep` Omega SDs along every eta and notes in `$runInfo`
  the subjects where the individual objective drops by more than
  `ebeCheckTol`, as when the inner search stops at a kink of a clipped
  prediction. The per-subject results are in `fit$ebeStationarity`
  ([\#1499](https://github.com/nlmixr2/nlmixr2est/issues/1499)).

- `foceiControl(ebeRestart = TRUE)` (implies `ebeCheck`) moves each
  flagged subject’s EBE to a compass-search minimum of its individual
  objective, started from its best probe, and reports the objective at
  the moved EBEs; the thetas are not re-estimated
  ([\#1499](https://github.com/nlmixr2/nlmixr2est/issues/1499)).

- `$shrink` gains `Shapiro-Wilk W` and `Shapiro-Wilk p-value` rows for
  each ETA (computed on access, so older saved fits have them too), and
  `fit$etaNormality` lists each ETA’s mean, SD, zero-mean t-test p-value
  and Shapiro-Wilk test from `$shrink`; fixed or zero-variance ETAs give
  `NA` ([\#1448](https://github.com/nlmixr2/nlmixr2est/issues/1448)).

- `BIC(fit, type=)` gives BIC variants that charge random-effect
  parameters `log(number of subjects)` instead of
  `log(number of observations)` (Delattre et al. 2014): `"iiv"`
  (omega/kappa elements), `"mixed"` (also the thetas of eta-bearing
  parameters) and `"random"` (also residual-error thetas when an eta
  sits on the residual error); `"fixed"` equals `fit$BIC`
  ([\#1384](https://github.com/nlmixr2/nlmixr2est/issues/1384)).

- `saemControl(plateauStop = TRUE)` ends SAEM’s EM phase early once
  every estimated theta, omega and residual parameter has changed by
  less than `plateauTol` (relative) over the last `plateauWindow`
  iterations, never before `plateauMinFrac` of `nEm` has run. The
  stopped fit is the fit a smaller `nEm` would give, and `$runInfo`
  notes the stop iteration. Off by default
  ([\#1395](https://github.com/nlmixr2/nlmixr2est/issues/1395)).

- A C interface for likelihood penalties
  (`inst/include/nlmixr2estLikPenalty.h`) lets compiled code, such as an
  `rxode2` model extension, add per-subject and population terms to the
  objective of every estimation method (FOCEi family, imp, saem, vae,
  the nlm family and its external drivers; npag/npb take the subject
  term).
  [`nlmixr2LikPenaltySpec()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltySpec.md)/[`nlmixr2LikPenaltyAdd()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltyAdd.md)
  attach a penalty to a model or pass it to
  `nlmixr2(..., likPenalty =)`; `inObjf=` sets whether it is counted in
  the reported objective, and `fit$likPenalty` reports its value. See
  [`vignette("likelihood-penalties")`](https://nlmixr2.github.io/nlmixr2est/articles/likelihood-penalties.md).
  A population term that depends on omega (the built-in `"omegaL2"`)
  reaches the FOCEi analytic outer gradient through a finite-difference
  omega gradient, and moves the omega M-steps of SAEM, imp/impmap/qrpem,
  emvi/fbvi and vae and SAEM’s reported objective, which used to see no
  omega ([\#1481](https://github.com/nlmixr2/nlmixr2est/issues/1481)).

- [`nlmixr2LikPenaltyUdf()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2LikPenaltyUdf.md)
  lets an rxode2 model function (an `rxUdfUi` method) register a
  likelihood penalty while it expands against the data, so a model term
  like `nlmixr2spline::spline()` brings its own penalty.

- Time-to-event endpoints written with rxode2’s `ev ~ tte(hazard)` can
  be estimated by the likelihood methods (`focei`, `laplace`, `agq`,
  `saem`, the `nlm` family, …). The endpoint data are checked first
  (`DV` must be 0 or 1, and an event on a subject’s first record is
  warned about since it is the start of observation). This needs an
  rxode2 with `tte()` support and is inactive otherwise.

- FOCEi fits now carry `fit$mcetaInfo`, the `mceta` multistart’s counts
  per outer evaluation and in total: inner solves started at eta=0 or at
  an Omega draw, which start won, how often the marginal objective
  re-ranked the candidates, and the inner-solve time spent in the
  search; the totals also count the covariance step
  ([\#1456](https://github.com/nlmixr2/nlmixr2est/issues/1456)).

- `foceiControl(mcetaTrace = TRUE)` prints those multistart counts after
  each printed outer iteration when `mceta >= 1`
  ([\#1456](https://github.com/nlmixr2/nlmixr2est/issues/1456)).

- `foceiControl(odeSettleCheck = TRUE)` re-solves an ODE model’s ETAs
  and objective at the final estimates with every ODE tolerance 10x
  tighter and notes in `$runInfo` an objective that moves by more than
  `odeSettleTol` (default 0.1) or is not finite,
  e.g. `OFV moves 0.28 at 10x tighter ODE tolerance`; the tighter
  objective is kept as `fit$odeSettleObjf`
  ([\#1393](https://github.com/nlmixr2/nlmixr2est/issues/1393)).

- `saemControl(nBurn = "auto")` ends SAEM’s burn-in once no theta, log
  omega variance, omega correlation or log residual scale still trends
  (a slope t-test on 5 batch means of the last 100 iterations), between
  `nBurnMin`

  150. and `nBurnMax` (500). `$runInfo` notes the burn-in length used
       and, at `nBurnMax`, the parameters still trending. An integer
       `nBurn` is unchanged
       ([\#1401](https://github.com/nlmixr2/nlmixr2est/issues/1401)).

- Estimation of an ODE model now warns (in `$runInfo`) when an
  uncensored observation is within `1e3 * atol` of zero, where the ODE
  integration error can be comparable to the data. Disable with
  `foceiControl(atolCheck = FALSE)`, `saemControl(atolCheck = FALSE)` or
  `options(nlmixr2est.atolCheck = FALSE)`
  ([\#1392](https://github.com/nlmixr2/nlmixr2est/issues/1392)).

- FOCEi model builds no longer optimize the `innerOeta` model, which
  only `nlmixr2extra::linearize()` reads; `ui$foceiInnerOeta` optimizes
  it on first use, caches it and adds the inner model’s
  `param()`/`cmt()`/`mtime()` prologue so it can be solved directly
  ([\#1321](https://github.com/nlmixr2/nlmixr2est/issues/1321)).

- `outerOpt="trust"` evaluates the outer gradient and Hessian only at
  trial points the trust region could accept, so a trial that is no
  improvement gets its value alone (1.1x-2.6x faster with the analytical
  Hessian).

- `nlmixr2ObjGrad(fit, theta=, omega=, scale=)` returns a FOCEi-family
  fit’s objective and its analytic gradient at user-supplied thetas and
  omega without refitting, for custom optimizers and profiling. The
  omega gradient is either with respect to the variances/covariances or
  the Cholesky estimation-scale parameters. `individual = TRUE` adds
  each subject’s objective and gradient contribution
  ([\#1413](https://github.com/nlmixr2/nlmixr2est/issues/1413)).

- `saemControl(rmcmc=)` sets the random-walk proposal scale of the SAEM
  MCMC kernels, previously fixed at 0.5; lower it when `$mcmcAccept` is
  low ([\#1385](https://github.com/nlmixr2/nlmixr2est/issues/1385)).

- `saemControl(rwProposal = "omega")` makes SAEM’s joint random-walk
  kernel propose from `rmcmc^2` times the full omega block, so
  correlated random effects move together; the default `"diag"` keeps
  the per-coordinate walk
  ([\#1491](https://github.com/nlmixr2/nlmixr2est/issues/1491)).

- A `saem` fit now notes in `$runInfo` when its random-walk MCMC
  acceptance over the last 100 post-burn-in iterations is outside 5-80%
  (e.g. `MCMC acceptance low (rw 0%); try a smaller rmcmc`).
  `saemControl(mcmcAcceptWarn=)` sets the range; `NA` turns the note off
  ([\#1385](https://github.com/nlmixr2/nlmixr2est/issues/1385)).

- The note that a FOCEi-family fit ended with an objective above the one
  at its initial estimates is now one `$runInfo` line,
  `final objective (...) is above the initial estimates' (...)`, and
  `foceiControl(aboveStartTol=)` sets its relative band (default
  `0.01`); `NA` or `Inf` turns it off
  ([\#1399](https://github.com/nlmixr2/nlmixr2est/issues/1399)).

- The nlm-family methods (`nlm`, `nlminb`, `bobyqa`, `n1qn1`, `newuoa`,
  `optim`, `trust`, `uobyqa`, `lbfgsb3c`) now add the same note to
  `$runInfo` when their final objective is above the one at the initial
  estimates; each control takes `aboveStartTol=`
  ([\#1399](https://github.com/nlmixr2/nlmixr2est/issues/1399)).

- A covariance that is rejected as not positive definite now says which
  parameters make it so: those with no information (a zero diagonal), or
  the ones the near-singular direction loads on
  (e.g. `"r,s" is not PD: tva, tvb collinear; none installed`). A failed
  FOCEi covariance step does the same for its R or S matrix
  (`covariance step failed: tva, tvb collinear`), or says when there are
  fewer subjects than parameters for S
  ([\#1398](https://github.com/nlmixr2/nlmixr2est/issues/1398)).

- A fit now notes in `$runInfo` when the condition number of its
  covariance’s correlation matrix exceeds 1000
  (e.g. `covariance condition number is large (1397.7 > 1000)`), since
  its standard errors are then unreliable. `condWarn=` in every method’s
  control (e.g. `foceiControl(condWarn=)`, `saemControl(condWarn=)`)
  sets the threshold; `NA` or `Inf` turns the note off
  ([\#1400](https://github.com/nlmixr2/nlmixr2est/issues/1400)).

- A fit now notes in `$runInfo` the etas whose SD shrinkage is 30% or
  more (e.g. `high eta shrinkage (>=30%): eta.cl, eta.v`), since their
  EBE diagnostics are unreliable. `shrinkEtaWarn=` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md),
  [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md),
  [`vaeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeControl.md)
  and
  [`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  sets the threshold; `NA` or `Inf` turns the note off
  ([\#1379](https://github.com/nlmixr2/nlmixr2est/issues/1379)).

- A fit now notes in `$runInfo` a free diagonal omega that ended below
  1/1000 of its initial estimate
  (`omega collapsed (<0.001 x initial): eta.sl`) or, for the FOCEi
  family, at its `diagOmegaBoundLower` bound
  (`omega at lower bound (initial/100): eta.sl`). The outer optimizer
  can stall where the objective is flat in a vanishing variance while a
  larger omega fits better. `foceiControl(omegaCollapseWarn=)` sets the
  fraction; `NA` turns it off
  ([\#1394](https://github.com/nlmixr2/nlmixr2est/issues/1394)).

- `foceiControl(collapseProbe=TRUE)` re-fits a FOCEi-family model from a
  collapsed omega raised back to its initial estimate, keeping whichever
  fit has the lower objective and noting the change in `$runInfo`
  ([\#1394](https://github.com/nlmixr2/nlmixr2est/issues/1394)).

- A fit of any method now notes in `$runInfo` an estimated theta that
  ended at a finite `lower`/`upper` bound
  (`estimate at its bound: "tka"`), with or without a covariance step.
  `thetaBoundWarn=` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md),
  [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md),
  [`vaeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeControl.md),
  [`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  and the nlm-family controls
  ([`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md),
  [`lbfgsb3cControl()`](https://nlmixr2.github.io/nlmixr2est/reference/lbfgsb3cControl.md),
  …) sets the relative tolerance (default `1e-4`); `NA` turns it off
  ([\#1505](https://github.com/nlmixr2/nlmixr2est/issues/1505)).

- A fit whose outer optimizer records a gradient (the nlm family,
  FOCEi’s analytic gradient) now notes in `$runInfo` an estimated theta
  whose last gradient is exactly zero (`zero final gradient: "twt"`), as
  when the data never reach it. `zeroGradWarn = FALSE` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  or a gradient-based nlm-family control turns it off
  ([\#1505](https://github.com/nlmixr2/nlmixr2est/issues/1505)).

- `$parHistData` of a fit with bounded-transformed thetas no longer
  back-transforms its gradient rows, and its `Back-Transformed` rows now
  hold the natural-scale value for every bound type (two-sided bounds
  were back-transformed twice, one-sided ones not at all), followed by
  the theta’s own
  [`exp()`](https://rdrr.io/r/base/Log.html)/[`expit()`](https://nlmixr2.github.io/rxode2/reference/logit.html)
  back-transform as in `$parFixed`
  ([\#1505](https://github.com/nlmixr2/nlmixr2est/issues/1505)).

- After the covariance step, a fit warns (in `$runInfo`) about pairs of
  estimates correlated at `|r| >= 0.95`,
  e.g. `highly correlated estimates: tcl/tv (0.98)`. `corWarn=` in every
  method’s control (e.g. `foceiControl(corWarn=)`,
  `saemControl(corWarn=)`) sets the threshold; `NA` turns it off
  ([\#1380](https://github.com/nlmixr2/nlmixr2est/issues/1380)).

- A mixture fit now notes in `$runInfo` a class no subject belongs to
  (`mixture class 2 has no subjects (max posterior < 0.01); try new starts`)
  and, for the FOCEi family, two classes no subject can tell apart
  (`mixture classes 1 and 2 are indistinguishable at the estimates`)
  ([\#1391](https://github.com/nlmixr2/nlmixr2est/issues/1391)).

- `foceiControl(scaleLinear = )` chooses between `|init|` (`"abs"`) and
  the banded `1/|init|` (`"inverse"`) scale for linear thetas
  ([\#1320](https://github.com/nlmixr2/nlmixr2est/issues/1320)).

- `foceiControl(scaleAdapt = n)` restarts the `"bobyqa"` outer search up
  to `n` times on a scale adapted to the curvature where it stopped, one
  unit per marginal standard error. It recovers fits whose starting
  scale left bobyqa stopping short of the minimum
  ([\#1320](https://github.com/nlmixr2/nlmixr2est/issues/1320)).

- A fit whose IWRES sd shrinkage is below -5% now notes it in `$runInfo`
  (“IWRES shrinkage is strongly negative; check the residual model”);
  the raw value in `$shrink` is unchanged
  ([\#1376](https://github.com/nlmixr2/nlmixr2est/issues/1376)).

- `fit$iwresAutocor` reports the pooled within-subject lag-1 correlation
  and Durbin-Watson statistic of IWRES, a check for structural
  misspecification (successive residuals of a subject that move
  together). A fit whose Durbin-Watson statistic is below 1.5 or above
  2.5 says so in `$runInfo`; `tableControl(iwresAutocor = FALSE)` turns
  the note off
  ([\#1373](https://github.com/nlmixr2/nlmixr2est/issues/1373)).

- A SAEM, nlme, imp-family, vae or emvi fit now notes in `$runInfo` when
  its covariance was computed at an estimate that is not stationary for
  the FOCEi objective: the Newton decrement `0.5 * g' H^-1 g` (OFV
  units) of that objective at the estimate exceeds the control’s
  `covNewtonWarn` (default `1`). The value is kept as
  `fit$covNewtonDecrement`; `NA` or `Inf` skips the check; models
  outside the analytic gradient’s scope (e.g. `linCmt()`) use central
  differences
  ([\#1389](https://github.com/nlmixr2/nlmixr2est/issues/1389)).

- Estimation now warns by name about an estimated theta or eta that
  cannot change the objective function, for example one used only
  through an intermediate that nothing else reads
  ([\#1382](https://github.com/nlmixr2/nlmixr2est/issues/1382)).

- `foceiControl(freezeFlatTheta = TRUE)` evaluates the outer gradient
  once before optimizing and fixes, with a warning, any theta whose
  gradient is flat at its initial value, so the other parameters
  optimize normally
  ([\#1382](https://github.com/nlmixr2/nlmixr2est/issues/1382)).

- `saem` now reports each subject’s conditional mode as `fit$eta` (the
  Monolix “EBEs” task), found per subject with NEWUOA after the last
  SAEM iteration, in parallel over subjects. The tables and shrinkage
  use the mode. SAEM’s approximate conditional mean is kept as
  `fit$etaSaem`; `saemControl(ebe = "saem")` restores the old behavior,
  and `ebeMaxEval`/`ebeTol` control the search (`ebeTol` defaults to
  `sqrt(rtol)` of the SAEM ODE solve). Uninformative etas stay at zero
  and the temporary etas of eta-less likelihood thetas keep their SAEM
  values.

- `minqa` is now only suggested. BOBYQA and NEWUOA (the
  `bobyqa`/`newuoa` estimation methods, the FOCEi outer optimizers and
  every internal call) use the thread-safe ports in `RcppTrust` (\>=
  0.2.0), called directly from C++ without a round-trip through R.
  `est = "uobyqa"` and `foceiControl(outerOpt = "uobyqa")` still need
  `minqa` installed.

- `foceiControl(innerOpt = "steihaug")` (RcppTrust’s truncated-CG trust
  region on the same exact gradient and Hessian as `"trust"`) and
  `innerOpt = "newuoa"` (derivative-free, `rhoend` from `newuoaRhoend`,
  default `sqrt(rtol)`) are new inner (eta) optimizers. `steihaugPolish`
  and `newuoaPolish` add the opt-in Newton polish that `trustPolish`
  gives trust.

- `$parFixed` and `$parFixedDf` now end with one row per estimated
  between-subject covariance, named `bsvcorr(A,B)`, holding the
  correlation in the BSV column. `A` and `B` are the thetas the etas are
  mu-referenced to, or the eta names when a theta is mu-referenced by
  more than one eta. In a model with labels the `Parameter` column
  describes the row (“BSV correlation between A and B”). `fix(...)`
  marks a fixed covariance; its correlation still moves with estimated
  variances. Occasion-level correlations are not listed, and
  `tidy()`/[`confint()`](https://rdrr.io/r/stats/confint.html) leave the
  rows out.

- `est = "nlme"` now fits an `add()`, `prop()` or `pow()` residual SD
  that is an estimated parameter times a function of time and
  covariates, such as `add(add.sd * exp(-time / 8))` or
  `add(add.sd * WT / 70)`, through
  [`nlme::varFixed()`](https://rdrr.io/pkg/nlme/man/varFixed.html). An
  estimated exponent, such as `add(add.sd * exp(k * time))` or
  `prop(prop.sd * (WT / 70)^k)`, is fit with
  [`nlme::varExp()`](https://rdrr.io/pkg/nlme/man/varExp.html). Residual
  errors nlme cannot fit (an eta, a model-calculated variable, a
  combined error) are refused with a message saying what is unsupported,
  instead of the old misleading one
  ([\#1464](https://github.com/nlmixr2/nlmixr2est/issues/1464)).

- `est = "imp"`/`"impmap"` (and `qrpem`) now solve an importance weight
  whose solve nothing else reads – the proposal center, a sample when
  the M-step does not harvest from it, and the covariance step’s
  reweighting – with the pred-only model instead of the inner model with
  its eta sensitivities (ODE models only; `linCmt()` models keep the
  inner model). With `combSens = FALSE`, the E-step now solves each
  sample once with the separate theta-sensitivity model, whose solve
  gives both the weight and the M-step’s theta sensitivities, instead of
  solving the inner model for the weight and the theta-sensitivity model
  again in the M-step
  ([\#1704](https://github.com/nlmixr2/nlmixr2est/issues/1704)).

### Bug fixes

- A `fast = TRUE` fit with a gradient-based outer optimizer (`trust`,
  `nlminb`, `lbfgsb3c`, `L-BFGS-B`, …) whose first outer gradient is not
  analytic now restarts with
  `foceiControl(outerOptFallback = "bobyqa")`. The finite-difference
  gradient of the noisy objective stopped the optimizer early at a point
  that was not stationary, with `convergence = 0`. A refusal that
  belongs to the starting values (for example a subject whose finite
  difference is not finite there) is finite-differenced once, as before;
  the optimizer is switched only when the next gradient is refused as
  well or the refusal is a property of the model.

- Closed-form
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html)/[`dt()`](https://rdrr.io/r/stats/TDist.html)/[`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html)
  endpoints keep the grouping of a compound argument, so
  `ar() + dnorm()` no longer runs to `ar1.cor = 1`
  ([\#1716](https://github.com/nlmixr2/nlmixr2est/issues/1716)).

- A failed ODE solve at an n1qn1 line-search trial point in the inner
  eta optimisation is a barrier, not the end of the subject’s
  optimisation, so the empirical Bayes estimate no longer stops short of
  the mode on stiff trial etas
  ([\#1715](https://github.com/nlmixr2/nlmixr2est/issues/1715)).

- The `|r|` covariance repair uses the eigendecomposition of R instead
  of `sqrtm(R %*% R)`, which squared its condition number and failed on
  flat directions, and an analytic-covariance request whose R is not
  usable is named in the message
  ([\#1702](https://github.com/nlmixr2/nlmixr2est/issues/1702)).

- `covFull = TRUE` repairs an indefinite full R the way the native theta
  step does, so the reported covariance no longer depends on the sign of
  a noise-level eigenvalue
  ([\#1698](https://github.com/nlmixr2/nlmixr2est/issues/1698)).

- The persisted FOCEi model cache (`rxCreateCache()`) is now also keyed
  on the analytic outer gradient’s sensitivity direction map, so a model
  compiled for another map (after a change in which thetas reuse an
  eta’s direction) is rebuilt instead of serving wrong gradient columns.

- The analytic outer gradient (`fast = TRUE`, also the adjoint route)
  and the analytic covariance were wrong for a mu-referenced theta that
  also enters the residual variance directly
  (e.g. `sdr <- add.sd + 0.3*exp(tcl)` with `cl <- exp(tcl + eta.cl)`)
  under FOCEi and FOCE: the theta reused its eta’s sensitivity direction
  and lost the `dR/dtheta` term. The gradient now adds that explicit
  variance term to the theta’s closed-form row (no extra sensitivity
  direction); the analytic covariance, and a theta that also moves the
  prediction or the ODEs outside its mu-reference, give the theta its
  own direction.

- focei’s finite-difference sensitivities, used for a parameter in a
  dosing expression with `foceiControl(eventSens = "fd")` and for a
  `delay()` duration in every mode, now stay aligned with the
  observations when the data hold records that are neither doses nor
  observations: `evid = 2` rows, `mtime()` records, or the hidden stop
  rxode2 adds at a lagged dose’s record time (`alag()` with NONMEM-style
  `EVID = 1`). Each such record took an observation’s place, so every
  later observation used the sensitivity of the record before it, and
  the objective at the same parameters changed with these records (by
  6.3 for `theo_sd` with an `alag()` eta, by 29 for a `delay()` model
  with two `evid = 2` rows per subject).

- A switch at a modeled time that moves with an estimated parameter
  (`mtime(tsw) <- exp(ltsw + eta.sw)` with `t >= tsw`) has an exact
  gradient: with an rxode2 that loads `mtime()` itself, the generated
  models keep the comparison at the modeled time and rxode2’s event
  sensitivities add the jump there, instead of a smoothed derivative of
  the step (1-2% off with a theta, far off with an eta in the modeled
  time). A comparison of time with an expression of the modeled time
  (`t >= tsw + 1`) is a switch of its own with the same exact jump,
  rather than being refused.

- The same holds for a switch written without `mtime()`
  (`t >= exp(ltsw)`, `if (t > tlag2)` with `tlag2` depending on a theta
  or eta): with an rxode2 whose `rxS()` takes `timeSwitch`, the
  sensitivity models declare the switch time `mtime()`, and a switch
  rxode2 has no exact jump for (`t - tb >= 0`, `tad() >= tlag`,
  `sin(time - tsw) > 0`, a state-dependent time) keeps the smoothed
  derivative of the step, with one warning naming it. It used to get
  that smoothed derivative silently. Models built without sensitivities
  (saem, nlme) keep the comparison as written.

- `saem` fits a model with `mtime()` again: rxode2’s event translation
  accepts the modeled-time records (EVID 10-99) it added itself, which
  it refused with “‘amt’ value NA for dose event”.

- `focei` and related methods stop with an error when the ODE solve
  fails for every subject at the initial estimates (for example a
  fixed-step explicit method on a stiff model). The fit returned the
  failed-solve penalty as its objective (`badSolveObjfAdj` per subject)
  and stopped with no warning. The check also covers mixture models, and
  a fit with `maxInnerIterations = 0` now gives a subject whose solve
  failed the penalty instead of an objective of 0.

- A fit with an adjoint solving method (`rxControl(method = "dop853s")`,
  `"rk4s"`, `"ros43s"`, `"radauiia5s"`, …) solves with the forward
  method of the same scheme (`"dop853"`, `"rk4"`, `"ros43"`, …) and says
  so; rxode2 refuses the adjoint methods on the inner model (forward
  sensitivities without the adjoint expansion), so these fits failed.

- A FOCEi-family fit of a `delay()` model with an explicit forward
  method other than the default (`rxControl(method = "dop853")`,
  `"ros43"`, …) now solves with dense `dop853` like the default; it
  solved without the dense delay history and returned a wrong objective.

- `foceiControl(fast=TRUE)` / `laplaceControl(fast=TRUE)` with a
  `+ dt()` or `+ dcauchy()` endpoint reported a wrong objective: the
  analytic-gradient outer model and `innerHess2` were built from the
  prediction instead of the log-density. They now use the closed-form
  log-density, so the objective equals a `fast=FALSE` fit run with tight
  inner tolerances; an estimated `boxCox`/`yeoJohnson` lambda or `t` df
  uses the finite-difference path.

- `fast=FALSE` FOCEi/FOCE/Laplace fits with a `+ dt()`, `+ dcauchy()` or
  `+ dnorm()` endpoint now evaluate the same closed-form log-density
  instead of the `llik*()` C calls. The fits run several times faster,
  and a [`dcauchy()`](https://rdrr.io/r/stats/Cauchy.html) fit could
  reach a lower objective.

- FOCEi/FOCE/Laplace fits (`fast=TRUE` or `FALSE`) with a
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html),
  [`dbinom()`](https://rdrr.io/r/stats/Binomial.html),
  [`dnbinom()`](https://rdrr.io/r/stats/NegBinomial.html),
  `dnbinomMu()`, [`dgeom()`](https://rdrr.io/r/stats/Geometric.html),
  [`dbeta()`](https://rdrr.io/r/stats/Beta.html),
  [`dchisq()`](https://rdrr.io/r/stats/Chisquare.html),
  [`dexp()`](https://rdrr.io/r/stats/Exponential.html),
  [`df()`](https://rdrr.io/r/stats/Fdist.html),
  [`dgamma()`](https://rdrr.io/r/stats/GammaDist.html) or
  [`dweibull()`](https://rdrr.io/r/stats/Weibull.html) endpoint now use
  a closed-form log-density too, running 1.1-2x faster with the same
  objective. [`dunif()`](https://rdrr.io/r/stats/Uniform.html) keeps its
  C call.

- The analytic FOCE (`interaction = FALSE`, `foce = "nonmem"`) gradient
  finds each subject’s frozen-variance mode in a flat, non-convex eta
  valley. Its Newton judged steps by the score norm only, so a step that
  lowered the objective but first raised the score was halved away, and
  on an indefinite Hessian the step headed for a saddle; the subject
  then fell back to the per-subject finite difference, which is slow
  (minutes per gradient on an 8-subject warfarin model) and inaccurate
  there. Steps are now also accepted on an Armijo decrease of the
  frozen-variance objective, an indefinite Hessian takes an
  exact-Hessian trust-region step (along negative curvature to the
  region boundary), and a converged step no longer re-solves at the ODE
  noise floor.

- The forward-sensitivity `fast = TRUE` gradient of `ll()` endpoints now
  includes the eta-stationarity term `2 s' dEta/dX` for the theta and
  omega rows. The inner `n1qn1` solve stops at `epsilon` (1e-3), so `s`
  is not exactly zero and the gradient used to carry that tolerance
  (about 2e-3 on mu-referenced thetas). The term is left out for the
  `est = "vae"` gradient, whose encoder etas are not inner modes.

- A posthoc (`maxOuterIterations = 0`) `foceiControl(fast = TRUE)` fit
  no longer spends the per-subject eta nudge in its diagnostic gradient
  pass, so its objective and etas match `fast = FALSE` when a subject’s
  first inner solve stops in a spurious basin. It also no longer leaves
  that pass’s eta reset statistics behind with more than one thread,
  which moved a multi-subject fit’s etas.

- The analytic `fast` outer gradient of a `linCmt()` model with a
  time-varying covariate on a `linCmt()` parameter without an eta now
  comes from rxode2lincmt’s direction carry (`linCmtB()` `which1 = -30`
  to `-34`, driven over the outer directions). Before, the
  parameter-space second-order reads were `NA` there and every subject
  fell back to the per-subject finite difference. It matches the model
  written as ODEs. A parameter with an eta still uses the finite
  difference
  ([\#1583](https://github.com/nlmixr2/nlmixr2est/issues/1583)).

- A `linCmt()` parameter with both an eta and a time-varying covariate
  now takes the analytic `fast` outer gradient as well. The inner model
  keeps that eta’s sensitivity carry as its last states, so the
  augmented outer models declare the same carry states and every model
  of the shared solve has one state layout; before, the outer model was
  declined and the gradient was a finite difference. It matches the
  model written as ODEs
  ([\#1583](https://github.com/nlmixr2/nlmixr2est/issues/1583)). With
  `linCmtSensCarry = "none"` it keeps the finite difference.

- The shared solve of a FOCEi-family fit is now sized by the inner model
  when it has as many states as the augmented outer model (before: by
  the model with the most lhs). rxode2 runs the sizing model’s
  `calc_lhs()` on every record of every solve, so each inner solve ran
  the outer model too; a `linCmt()` fit with a time-varying covariate
  evaluates its objective about 3 times faster.

- [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  of a
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  writes `rmcmc`, `nu`, `trace`, `nBurn`, `nEm` and `nmc` with enough
  digits to read back the same value (a non-terminating `rmcmc` such as
  `1/3` was cut at 15 digits), and with `nBurn = "auto"` keeps an
  integer or named `nEm`.

- A fit with `rxControl(method = "indLin")` on an ordinary ODE model now
  stops with an error at the start. The estimation routines solve
  through `rxSolve_()`, which does not convert an ODE model to
  `matExp()` form, so every solve failed and the fit returned the
  failed-solve penalty as its objective (2400 for the theophylline
  data).

- The forward-sensitivity `fast = TRUE` gradient of `ll()` endpoints now
  includes the eta-stationarity term `2 s' dEta/dX` for the theta and
  omega rows. The inner `n1qn1` solve stops at `epsilon` (1e-3), so `s`
  is not exactly zero and the gradient used to carry that tolerance
  (about 2e-3 on mu-referenced thetas).

- The forward-sensitivity `fast = TRUE` gradient of `ll()` endpoints
  takes `dH/dX`, the derivative of the inner Hessian, exactly from
  third-order eta sensitivities of the outer model instead of a central
  difference of the second-order block. The difference was visible on
  covariate coefficients (about 1% on a test model). A model with an eta
  in a dosing modifier (`f()`, `alag()`, `rate()`, `dur()`), an `alag()`
  that depends on a theta, or an initial condition that depends on a
  parameter keeps the central difference.

- `est = "laplace"` with `fast = TRUE` and Gaussian endpoints now takes
  the exact analytic gradient (the ll() route, built from the
  closed-form log-density) instead of falling back to finite
  differences; the gradient equals the same model written with an
  explicit `ll()` endpoint.

- A FOCEi outer optimizer, or an
  [`nlmixr2GradFun()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2GradFun.md)
  gradient, that asks for the gradient before the objective no longer
  stops R: the gradient’s history row read the last objective iteration,
  which did not exist yet. FOCEi now evaluates the objective first, so
  that gradient gets the initial step search.

- An `ll()` fit no longer installs `model$inner`’s event-sensitivity
  shape for an inner model that solves `innerLlik`, and the fit re-binds
  the inner shape on the library it loaded. Either mismatch let a
  compacted inner solve run another model’s right-hand side and overflow
  the heap (“free(): invalid next size”).

- A multi-threaded fit after a `fast = TRUE` `ll()` fit in the same R
  session no longer stops R on Windows. Two per-thread buffers were
  `thread_local` `std::vector`s; with the MinGW-w64 toolchain their
  destructors run at thread exit after the emulated thread-local storage
  they live in is released, so freeing them corrupted the heap when an
  OpenMP worker exited at the next fit. The threads now hold plain
  pointers to vectors that are freed when the package is unloaded
  ([\#1502](https://github.com/nlmixr2/nlmixr2est/issues/1502)).

#### Covariance

- `est = "saem"` with `covMethod = "sa"` no longer gives standard errors
  that are too small with few chains. The covariance phase took Louis’
  `E[S]E[S]'` term from each iteration’s chain-mean score, which carries
  an extra `Var(S)/nmc`, so with one chain the missing information
  cancelled out. It now uses the score averaged over the phase’s
  iterations (Kuhn & Lavielle 2005). On `theo_sd` with `nmc = 1` the SEs
  went from 0.88-0.95 to 1.00-1.09 times the `covMethod = "linFim"` SEs.
  A nearly unidentified parameter can now give an indefinite information
  matrix, and the fit falls back to `linFim` as for any other failed
  `sa` covariance.

- `covMethod = "analytic"` no longer corrupts the heap (“free(): invalid
  next size”, a crash) when the analytic information is declined and the
  finite-difference covariance takes over on a model with a dosed ODE.
  The augmented solves left their event-sensitivity shape installed; it
  is now put back afterwards.

- `est = "imp"`, `"impmap"` and `"qrpem"` with `covMethod = "imp"` now
  report the covariance’s time under `fit$time$covariance`; it was
  counted as `optimize` time, leaving `covariance` at 0 s
  ([\#1697](https://github.com/nlmixr2/nlmixr2est/issues/1697)).

- The `"sa"` and `"imp"` covariances computed after a fit
  (`covMethod = "sa"` or `"imp"`, or listed in `covFallback`) can now be
  tuned in the estimation control: `covSaNBurn`, `covSaNEm`,
  `covSaNCov`, `covSaSeed`, `covSaWarmStart` and `covSaAutoStop` set the
  [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md)
  options, and `covImpNIter`, `covImpIsample`, `covImpSeed` and
  `covImpCrossLegs` the
  [`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md)
  ones. They always used the defaults. The
  `isample`/`impSeed`/`covCrossLegs` errors of `est = "npag"`/`"npb"`
  now name the matching `covImp*` option
  ([\#1708](https://github.com/nlmixr2/nlmixr2est/issues/1708)).

- A fit with a deferred `"sa"`/`"imp"` covariance (`est = "nlme"` or
  `"vae"` with `covMethod = "sa"`, say) no longer computes it again, and
  discards it, in the nested passes of the post-fit Newton-decrement
  check and of the FO objective
  ([\#1708](https://github.com/nlmixr2/nlmixr2est/issues/1708)).

- `est = "saem"` with `covMethod = "sa"` now reports its covariance
  phase under `fit$time$covariance`; it was counted as `saem` time,
  leaving `covariance` near 0 s
  ([\#1606](https://github.com/nlmixr2/nlmixr2est/issues/1606)).

- `fit$time` no longer subtracts a stage nested two or more deep from
  every enclosing stage; only its direct parent excludes it, so outer
  stages are not under-counted and `other` is not inflated.

- `covType = "analytic"` now declines to the finite-difference
  covariance when a likelihood penalty is active, so the covariance
  includes the penalty’s curvature instead of describing the unpenalised
  likelihood
  ([\#1479](https://github.com/nlmixr2/nlmixr2est/issues/1479)).

- [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  re-fits (`"sa"`, `"imp"` and the full-model FOCEi recompute) now run
  under the penalties given as `nlmixr2(..., likPenalty=)`, which the
  fit keeps; before, only penalties attached to the model reached them
  ([\#1479](https://github.com/nlmixr2/nlmixr2est/issues/1479)).

- The FOCEi full finite-difference covariance (`covFull = TRUE`) now
  moves a `same()` block’s copies with the block they repeat, so a
  correlated IOV block contributes one shared occasion Omega
  (`om.iov.cl`, `cov.iov.v.iov.cl`) rather than one free copy per
  occasion. The occasion SEs were about the square root of the number of
  occasions too large, and
  `tidy()`/[`confint()`](https://rdrr.io/r/stats/confint.html) now take
  them from `$cov`
  ([\#1316](https://github.com/nlmixr2/nlmixr2est/issues/1316)).

- SAEM’s `iovMethod = "twoLevel"` `$cov` now has one `om.<iov>` row per
  occasion parameter, tying the per-occasion copies through their
  information (`J' I J`); under the default `sa`/analytic covariance it
  used to carry one untied `om.rx.<iov>.<k>` row per occasion
  ([\#1317](https://github.com/nlmixr2/nlmixr2est/issues/1317)).

- SAEM’s `iovMethod = "twoLevel"` `$parFixedDf` now has an `iov.<x>` row
  per occasion parameter, with the SE of the occasion SD and its CV (an
  SD when the parameter is not
  [`exp()`](https://rdrr.io/r/base/Log.html)-transformed), the way
  `iovMethod = "theta"` reports it; it used to have no IOV rows
  ([\#1317](https://github.com/nlmixr2/nlmixr2est/issues/1317)).

- A FOCEi covariance that a vae or vi fit could not compute or install
  is now recorded in `fit$env$covTried`, under the method tried and with
  the condition message unclipped on one line (the refit’s own error
  included), also when `.covInstall()` rejected the matrix; the warning
  clips the message to 74 columns. An installed one keeps the refit’s
  `covTried` rows.

- `covMethod = "analytic"` now keeps the analytic covariance when a
  record that is not an observation (an EVID 2 record, or an EVID 0
  record with a missing DV or `MDV = 1`) shares the time of one of a
  subject’s observations; it used to fall back to the finite-difference
  covariance.

- A declined `covMethod = "analytic"` now says why. `fit$env$covTried`
  and the message give the reason in full, the line printed for the
  covariance step and the `$runInfo` warning give the step that failed
  on one line, and `setCov(fit, "analytic")` stops with the same reason.
  An observed information that would not invert, a failed sensitivity
  solve and several other failures used to print only “not available for
  this model”.

- `covMethod = "analytic"` no longer gives a wrong covariance when the
  per-subject third-order differencing (the fallback when the batched
  solve fails) cannot solve on one or both sides of its step. Since
  7.0.2 it used a zero difference (every solve failing, or the plus side
  only) or a forward difference (the minus side only) without saying so;
  the subject now declines and the covariance falls back with the
  solve’s reason.

- The covariance warnings (one not installed, one installed instead of
  the one requested, an sqrtm repair, a covariance conditional on the
  ETAs) now name their method without the word “covariance”
  (`"r,s" is not positive definite; kept "nlme"`), so the same failure
  reads the same whatever the labels, and they stay under 75 characters.

- `covMethod = "analytic"` with a residual variance the general (f,R)
  assembly handles (for example `combined1`) now keeps the analytic
  covariance when its batched augmented solve fails: the per-subject
  solve it falls back to rebuilds the residual-error slots as the
  batched one does. Since 7.0.2 that solve failed (“number of items to
  replace is not a multiple of replacement length”) and the fit fell
  back to the finite-difference covariance. A general (f,R) model with
  no estimated sigma (`combined1` with both sigmas fixed, or
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  with its additive sigma fixed) now gets the analytic covariance too;
  `setCov(fit, "analytic")` used to stop on it.

- The other covariance warnings now stay under 75 characters too: the
  SAEM `"linFim"` and `"Ha"` fallbacks (`"linFim" failed; trying "Ha"`
  for `linearized FIM failed; using the SAEM information matrix`), the
  sqrtm repair, the nls, nlm-family, sandwich and full-sandwich ones,
  the warning for thetas at a boundary (one line naming them, where it
  was three lines and the whole list; `$covMethod` still lists them
  all), and
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md)’s
  switch to `covMethod = "r"`. The thetas that have no standard error
  are listed up to the line, then `+k more`, and are the `NA` rows of
  the parameter table. A test fails for any R warning about a covariance
  method that does not go through the one clip, and for any C++
  covariance warning wider than one line.

- A failed covariance step of an nlm-family fit (nls, nlminb, uobyqa, …)
  no longer gives
  `covariance not in proper form, can access value in $covDebug` as the
  first `$runInfo` line; `$cov` had partially matched
  `covMethod = "failed"`.

#### Estimation

- The analytic (`fast = TRUE`) outer gradient of an `ll()` endpoint
  (also `est = "laplace"`) differenced the inner Hessian with 2 points,
  which biased the column of a residual theta such as `prop.sd` by about
  2e-5 relative. Non-mu-referenced thetas now take a 4-point difference
  (two more solves each; 13-24% slower gradient on the tested models).

- `est = "saem"`’s uninformative-eta test no longer flags an eta that
  enters the prediction linearly (e.g. `v <- tv + eta.v` in a dose-free
  model); it only looked at the prediction’s curvature, so those etas
  were frozen and Omega collapsed to 0
  ([\#1756](https://github.com/nlmixr2/nlmixr2est/issues/1756)).

- `est = "imp"`/`"impmap"` with `combSens = FALSE` now estimate the
  non-mu thetas of a [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html) or `cauchy()` endpoint; the
  separate theta-sensitivity model gave the prediction where the M-step
  reads the log-density, so those thetas never moved
  ([\#1713](https://github.com/nlmixr2/nlmixr2est/issues/1713)).

- `tad()`, `tlast()` and `dosenum()` no longer read `NA` at every
  observation during estimation: the estimators’ walk over a subject’s
  records now replays its doses as
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  does, so FOCEi no longer returns the penalty objective for such a
  model ([\#1626](https://github.com/nlmixr2/nlmixr2est/issues/1626)).

- `est = "fo"` and `est = "foi"` now build the residual covariance from
  the observed rows only, so an `mtime()` record or the hidden start
  record rxode2 adds for a subject whose data start after time 0 no
  longer changes the objective, estimates or covariance. With no
  observations at all, FO now gives an objective of 0, as FOCEi does,
  instead of an error or a wrong value.

- A FOCE or FOCE+ fit (`interaction = 0`) from `est = "posthoc"`,
  `"ifoce"`, `"mfoce"`, `"ifocep"` or `"mfocep"` no longer reports, as
  its `$objf`, a FOCEi objective that the table step added and evaluated
  at the FOCE ETAs. It now reports its own FOCE objective, which matches
  a zero-iteration `est = "foce"` (`est = "focep"` for FOCE+)
  ([\#1746](https://github.com/nlmixr2/nlmixr2est/issues/1746)). Use
  `setOfv(fit, "focei")` to add the FOCEi objective.

- `est = "fo"`/`"foi"` with `posthoc = FALSE` no longer reports a
  FOCE/FOCEi objective evaluated at eta = 0 as `$objf`; it reports the
  FO objective
  ([\#1746](https://github.com/nlmixr2/nlmixr2est/issues/1746)).

- `est = "posthoc"` now converts a FOCEi-family control
  ([`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md),
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md),
  [`mfoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfoceiControl.md),
  …, such as a fit’s own `fit$control`) keeping its settings, instead of
  replacing it by
  [`posthocControl()`](https://nlmixr2.github.io/nlmixr2est/reference/posthocControl.md)
  defaults. Re-evaluating a FOCEi fit this way now gives the FOCEi
  objective rather than FOCE. Posthoc always turns the mu-referenced
  regression (`muModel`) off so the thetas stay fixed
  ([\#1729](https://github.com/nlmixr2/nlmixr2est/issues/1729)).

- `est = "posthoc"` now also converts a
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md)
  (and
  [`mlaplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mlaplaceControl.md)/[`ilaplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ilaplaceControl.md)),
  keeping the Laplace treatment of Gaussian endpoints in the new
  `posthocControl(laplace = TRUE)`, so posthoc with a Laplace fit’s
  `fit$control` reproduces its objective
  ([\#1747](https://github.com/nlmixr2/nlmixr2est/issues/1747)).

- `est = "posthoc"` now also converts a
  [`stieltjesControl()`](https://nlmixr2.github.io/nlmixr2est/reference/stieltjesControl.md),
  keeping its quadrature settings (`nAGQ`, `agqRule`, `agqGrid`, …) and
  dropping the `stage1` method, which does not apply to a posthoc
  evaluation. A Stieltjes fit’s `fit$control` now carries the quadrature
  grid the fit froze (`agqStartGrid`), so posthoc with it reproduces the
  fit’s objective
  ([\#1747](https://github.com/nlmixr2/nlmixr2est/issues/1747)).

- The analytic FOCEI outer gradient (`foceiControl(fast = TRUE)`) and
  the covariance builder no longer reuse an eta’s sensitivity direction
  for a mu-referenced theta or covariate coefficient that also moves
  another model line (e.g. `q <- 2*exp(wtcl*log(WT/70))` or
  `q <- 2*exp(tcl)` next to
  `cl <- exp(tcl + eta.cl + wtcl*log(WT/70))`), including a use inside
  an `if()` block; that parameter’s gradient was wrong and it now gets
  its own sensitivity direction.

- The closed-form mu-referenced updates no longer move such a parameter:
  the `muModel` regression (`mfocei`, `ifocei`, …) leaves its group to
  the outer optimizer, `impmap`/`imp` estimate it by their Newton step
  instead of the intercept shift, `npag`/`npb` treat it as a regressor
  and keep its eta’s mean, `advi` treats its eta as free, and the FOCEi
  theta reset skips it. A fixed covariate coefficient shared between
  groups is still allowed.

- `est = "saem"` with `nBurn = "auto"` and `covMethod = "sa"` no longer
  keeps updating its posterior-mean and information averages through the
  covariance phase when the burn-in stopped early; every gain is now 0
  there.

- `est = "saem"` now lets rxode2 handle an `evid = 3`/`4` reset that
  restarts time, instead of moving the episode to later times. After
  such a reset the model’s `t`, `tlast()` and `dosenum()` now match
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html),
  so a model whose ODE depends on `t` is no longer fitted to shifted
  times ([\#1638](https://github.com/nlmixr2/nlmixr2est/issues/1638)).

- SAEM fits of censored data (`CENS`/`LIMIT`) use the censoring again;
  the change for time-restarting resets
  ([\#1638](https://github.com/nlmixr2/nlmixr2est/issues/1638)) had
  passed rxode2 an event table without `DV`, which drops the censoring
  columns.

- `est = "emvi"` and `est = "vae"` now let a population likelihood
  penalty that reads omega move the estimated covariances of a block
  omega, not only its variances
  ([\#1590](https://github.com/nlmixr2/nlmixr2est/issues/1590)).

- `est = "vae"` now keeps the model’s eta order in the fitted
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) when
  the model has an omega block; the block used to move after the other
  etas, so `fit$omega` was reordered and `fit$likPenalty` evaluated a
  position-based omega penalty on the wrong entries.

- An omega-dependent population penalty now also moves `est = "saem"`’s
  mixture-component eta variances and its pooled two-level IOV occasion
  variance, which its omega M-step used to leave unpenalized
  ([\#1591](https://github.com/nlmixr2/nlmixr2est/issues/1591)).

- Under an IOV model `est = "saem"` now hands an omega-dependent penalty
  the omega in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) eta
  order: one occasion variance rather than one per level, and for
  `iovMethod = "collapsed"` the between-subject and occasion variances
  rather than the collapsed per-occasion block
  ([\#1591](https://github.com/nlmixr2/nlmixr2est/issues/1591)).

- `est = "saem"`’s Gaussian-quadrature objective was `Inf`, and the
  residual error’s linearized standard error missing, for a
  proportional-only error when an observation’s prediction was 0 (for
  example a concentration at the dose time). SAEM now treats a zero
  prediction as FOCEi does: the residual variance comes from the
  prediction itself, a variance of 0 is taken as 1 and a tiny one is
  floored, in the estimation and in both objectives. Before, it took a
  zero prediction as 1 in the proportional term, which
  `saemControl(propZero = "legacy")` keeps
  ([\#1625](https://github.com/nlmixr2/nlmixr2est/issues/1625)).

- `est = "saem"`’s Gaussian-quadrature objective now uses the residual
  SD the SAEM kernel fits: combined2 (the default for `add() + prop()`)
  adds the components in quadrature, `pow()` uses its exponent and
  `propT()` the transformed prediction. It used `add.sd + prop.sd*|f|`
  for all of them, so the objective, AIC and BIC of those fits were
  wrong ([\#1625](https://github.com/nlmixr2/nlmixr2est/issues/1625)).

- `est = "saem"`’s linearized covariance (`covMethod = "linFim"` and the
  residual/omega block added to `"sa"`) now uses the same residual SD
  form, and differentiates the combined2 residual variance as combined2
  ([\#1625](https://github.com/nlmixr2/nlmixr2est/issues/1625)).

- `est = "saem"`’s linearized covariance now tells residual parameters
  apart by their role in the error model instead of by name. A `pow()`
  exponent gets its own variance derivative; it used to share the power
  SD’s, which left the block singular and the SEs missing. A
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda or [`ar()`](https://rdrr.io/r/stats/ar.html) correlation is no
  longer treated as an additive SD and is left out of the residual block
  ([\#1632](https://github.com/nlmixr2/nlmixr2est/issues/1632)).

- `est = "nls"` divided a residual by a variance of 0 (a proportional
  error at a zero prediction), which wrecked the fit. `nls`, the nlm
  family and the
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html)/[`t()`](https://rdrr.io/r/base/t.html)/`cauchy()`
  endpoints of the FOCEi family now take a residual variance of 0 as 1
  and floor a tiny one, as the FOCEi likelihood does; the nlm family
  uses FOCEi’s closed-form normal log-density to do so. Every estimation
  control takes `propZero = "legacy"` for the old handling
  ([\#1625](https://github.com/nlmixr2/nlmixr2est/issues/1625)).

- `est = "saem"` now keeps a bounded mu-referenced covariate coefficient
  (for example `clWt <- c(-5, 0.5, 5)` in
  `exp(lcl + eta.cl + clWt * log(WT / 70))`) in its closed-form M-step
  and holds it inside its bounds there, instead of transforming it out
  of the covariate regression. The coefficient was mis-estimated and
  reported on its internal scale
  ([\#1347](https://github.com/nlmixr2/nlmixr2est/issues/1347)).

- `est="saem"` now re-solves its cached predictions after the M-step
  moves a theta without an eta, so the next E-step no longer scores the
  current state at the previous theta (non-mixture fits; mixtures
  already re-solved).

- `est="saem"` now starts additive and proportional residual errors at
  their [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  values instead of fixed placeholders (`10` and `1`), as the power and
  lambda parameters already did. The residual warm-start
  (`saemControl(residWarmStart=TRUE)`) is now clamped around the
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) values,
  and with `residWarmStart=FALSE` (or a mixture model) the first E-step
  samples under the
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  residual error.

- FOCEi: a `linCmt()` model with an `ll()` (or other generalized)
  endpoint and an eta on `f()` or `alag()` no longer gets a zero inner
  gradient for that eta, so its EBEs and objective now match the ODE
  form of the model
  ([\#1530](https://github.com/nlmixr2/nlmixr2est/issues/1530)).

- The mu-referenced IRLS M-step (`muModel = "irls"`,
  e.g. `est = "ifocei"`) now scales the design rows by the per-subject
  weights instead of forming a dense subjects x subjects weight matrix,
  so its memory and time grow linearly in the number of subjects
  ([\#1355](https://github.com/nlmixr2/nlmixr2est/issues/1355)).

- `est="imp"`, `"impmap"` and `"qrpem"` now refuse a model without
  random effects with the same clear message as `"saem"`, instead of
  failing with `Could not fit data`
  ([\#1467](https://github.com/nlmixr2/nlmixr2est/issues/1467)).

- `saem` now fits an additive residual that is a theta times a known
  weight of `time` and covariates
  (e.g. `cp ~ add(add.sd * exp(-time / 8))`) on its closed-form additive
  path, scaling the observations by the weight, instead of as a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) likelihood with a
  temporary eta. Such fits are several times faster and no longer let
  the residual SD vary between subjects
  ([\#1463](https://github.com/nlmixr2/nlmixr2est/issues/1463)).

- `saem` likewise fits a proportional residual that is a theta times a
  known weight (e.g. `cp ~ prop(prop.sd * (1 + time / 12))`) in closed
  form, with the weight as a per-observation multiplier of the residual
  SD ([\#1463](https://github.com/nlmixr2/nlmixr2est/issues/1463)).

- A multiplicative 0/1 covariate effect,
  `exp(tcl + eta.cl) * (1 + clSex*SEX)`, is now fit as the equivalent
  mu-referenced `log(1 + clSex)*SEX` (“mu5”) by every mu-referenced
  method (`saem`, the `m*`/`i*` FOCEi family, `imp`, `vae`, …) and
  `clSex` is reported; `saem` previously estimated `clSex` with the
  wrong sign
  ([\#1315](https://github.com/nlmixr2/nlmixr2est/issues/1315)).

- `est="emvi"` no longer overestimates a proportional or eta-dependent
  residual error (about 2x on `prop()`) or shrinks the between-subject
  variances with it. A single heavy-tailed draw of the residual score
  inflated the step-size accumulator and left each subject’s variational
  posterior near the prior. The new default
  `emviControl(optim = "gaussNewton")` updates that posterior by a
  damped Gauss-Newton fixed point on the eta Hessian, and the thetas
  without a mu-referenced eta by a damped Gauss-Newton M-step; it
  searches no step size, so it is also faster. `optim = "advi"` restores
  the previous optimizer
  ([\#1462](https://github.com/nlmixr2/nlmixr2est/issues/1462)).

- `est="fbvi"` uses the same `optim = "gaussNewton"` default, with a
  Gauss-Newton step for its population block, and so recovers
  proportional residual error too. The SEs of mu-referenced thetas now
  come from their information with the etas integrated out and match
  FOCEi’s; they used to depend on where the step-size sequence stalled
  ([\#1462](https://github.com/nlmixr2/nlmixr2est/issues/1462)).

- M3/M4-censored rows no longer carry a `log(2*pi)` constant in the
  objective, matching NONMEM. The reported objective of a censored fit
  moved by `ncens*log(2*pi)` (up for
  `+ dnorm()`/[`t()`](https://rdrr.io/r/base/t.html) endpoints, down
  otherwise), and
  [`logLik()`](https://rdrr.io/r/stats/logLik.html)/AIC/BIC now add
  `log(2*pi)` only for the uncensored rows
  ([\#1478](https://github.com/nlmixr2/nlmixr2est/issues/1478)).

- A population-only (no-eta) fit with a log-density endpoint (`ll()`,
  `+ dnorm()`, [`t()`](https://rdrr.io/r/base/t.html), …) added
  `log(2*pi)` per row to the objective instead of dropping it, so it was
  `2*n*log(2*pi)` above the same Gaussian model; the constant is now
  dropped as it is with etas
  ([\#1478](https://github.com/nlmixr2/nlmixr2est/issues/1478)).

- The mu-referenced FOCEi family (`mfocei`, …) and
  `imp`/`impmap`/`qrpem` no longer regress a time-varying mu-referenced
  covariate on its baseline value; its coefficient is estimated by the
  outer optimizer / M-step (it was left at its initial value, or at 0
  when the baseline was 0 for everyone)
  ([\#1461](https://github.com/nlmixr2/nlmixr2est/issues/1461)).

- `est="saem"`: when an endpoint’s residual error cannot be matched to
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  parameters, the error now names the endpoint and the error argument(s)
  that are not
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  parameters
  ([\#1516](https://github.com/nlmixr2/nlmixr2est/issues/1516)).

- `est="saem"` with a modeled residual error
  (e.g. `a <- add.sd; cp ~ add(a)`) no longer lists the temporary eta in
  `$parFixedDf`/`$parFixed`, and reports the residual’s back-transformed
  value and CI on its own scale instead of
  [`exp()`](https://rdrr.io/r/base/Log.html) of it
  ([\#1516](https://github.com/nlmixr2/nlmixr2est/issues/1516)).

- `est="agq"` now checks the quadrature grid size (`nAGQ^neta`) before
  building it: it warns above 10,000 nodes and stops above 1,000,000,
  instead of silently exhausting memory with many etas
  ([\#1412](https://github.com/nlmixr2/nlmixr2est/issues/1412)).

- The mu-referenced theta M-step of `mfocei`/`ifocei`
  (`muModel = "lin"`) and imp/impmap/qrpem now weights the data by the
  eta’s precision when an
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) prior
  or a population likelihood penalty is folded in, so the prior no
  longer gets omega times its proper weight.

- [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  on an rxode2 ui or a fit now passes its extra arguments on to
  estimation interceptors in `env$.nlmixr2Dots`; only a model function
  did before.

- Model functions that need the data (`uiUseData = TRUE`, e.g. rxode2’s
  `linMod(..., data = TRUE)`) are expanded against the estimation data
  again;
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  handed the unexpanded model to the estimator.

- A `fast = TRUE` control converted to another FOCEi-family method (for
  example a
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md)
  given to `est = "mfoce"`) no longer fails with “Expecting a single
  value”; its `outerOpt` was left unresolved.

- `est = "vae"` with `nonMuTheta = "grad"` again takes the gradient at
  the encoder’s etas without the inner-mode score correction, which
  moved it away from the optimum.

- FOCEi now excludes `EVID = 2` records and inserted `EVID = 9`
  initialization records from `fit$nobs`
  ([\#1342](https://github.com/nlmixr2/nlmixr2est/issues/1342)).

- `saem` mixture fits with `saemControl(mixProbMethod = "annealed")` no
  longer error with “Mat::operator(): index out of bounds” when entering
  the SA covariance phase
  ([\#1297](https://github.com/nlmixr2/nlmixr2est/issues/1297)).

- The FOCEi residual-variance floor is now `DBL_MIN^(1/8)` (about
  3.5e-39) instead of `sqrt(.Machine$double.eps)`. A proportional-error
  prediction below about 6e-4 (at a 0.2 SD) is no longer floored; the
  floor had biased -2LL upward, more the smaller the prediction, and
  broken scale invariance
  ([\#1285](https://github.com/nlmixr2/nlmixr2est/issues/1285)).

- `outerOpt="trust"` now holds a parameter on its bound when its steps
  keep leaving the box there, and releases it when the gradient pulls it
  back inside; `$optReturn$activeBounds` lists the held parameters. Fits
  with an active bound previously stopped well above the optimum while
  reporting convergence.

- The `linCmt()` FOCEi sensitivity carry matches finite differences
  again for an `alag()` dose with a time-varying covariate. rxode2 now
  adds a hidden record (`EVID` 8) at a lagged dose’s data time, so the
  carry reads that covariate knot like any other record
  (nlmixr2/rxode2#1584).

- `est = "nlm"` and `est = "nls"` with the `linCmt()` sensitivity carry
  (`linCmtSensCarry = "auto"`, the default) now reach the optimum. The
  record walk that builds their gradient started each subject from the
  carry its solve had already advanced, so the carried theta gradient
  was wrong (for `tcl`, -49.1 where the objective’s derivative is -0.49,
  in a one-compartment model with a time-varying weight). nlm stopped
  near the initial estimates (objective -21.88 against -27.21 for its
  ODE twin under nocb) and nls short of the optimum (-27.19). Both now
  equal the ODE twin.

- Importance-sampling fits install the matching event callbacks for
  inner and theta-sensitivity solves, preventing heap corruption with
  separate models.

- Per-subject FD gradient fallbacks temporarily tighten inner and ODE
  tolerances to improve derivative accuracy.

- Analytical FOCEi gradients include the remaining inner score when
  finite tolerances leave the ETA mode approximate.

- Pooled inner and second-order models read their solves at the stride
  and compartment basis they were solved with, fixing failed fast fits
  ([\#1115](https://github.com/nlmixr2/nlmixr2est/issues/1115),
  [\#1133](https://github.com/nlmixr2/nlmixr2est/issues/1133)).

- A conditional (`innerHessian`/`detHessian = "conditional"`) or fast
  `ll()` Hessian now solves its model under its own dose-event
  sensitivities, so an eta in `f()`, `alag()`, `rate()` or `dur()` gets
  its second-order dose jumps. Such fits run their subject loops
  serially.

- Fast FOCE, FOCE+ and AGQ fits default to gradient-only `nlminb`;
  ordinary fits retain `bobyqa`. Explicit outer optimizer choices are
  preserved.

- Fast fits default `nlminb`’s `rel.tol` to `10^(-sigdig-2)`; at
  `10^(-sigdig)` relative convergence stopped short of the optimum.

- `nlminb` curvature is opt-in through `outerTrustHessian="analytic"` or
  `"fd"`; `"auto"` and `"bfgs"` retain its BFGS approximation.

- FD Hessian probes capture the base gradient before moving solver state
  and restore state after failures; unavailable curvature uses the
  existing fallback.

- Analytical gradients reuse the evaluated objective point and preserve
  valid zero components without resetting parameters or changing
  optimizers.

- Fast FOCEi ETA predictions use EBEs from the last gradient evaluation,
  making repeated line-search trials independent of ETAs left by other
  trials.

- A zero-iteration fast fit again reports the same ETAs, objective and
  covariance as `fast = FALSE`; its diagnostic gradient no longer seeds
  the final inner problem through the ETA predictor
  ([\#1057](https://github.com/nlmixr2/nlmixr2est/issues/1057)).

- The NN outer-training matrix reads the inner solve at the inner
  model’s own stride and compartment basis in a pooled fit.

- The fast FOCEi augmented sensitivity model is optimized in a single
  `rxOptExpr()` pass, so its CSE temporaries no longer collide
  ([\#1133](https://github.com/nlmixr2/nlmixr2est/issues/1133)).

- FOCEi caches reuse compiled models to reduce setup time and keep
  rxode2 versions/builds separate to prevent bundle collisions
  ([\#1133](https://github.com/nlmixr2/nlmixr2est/issues/1133)).

- `saemControl(mixProbMethod = "regress")` now classifies each subject
  at its own eta mode under every mixture component, with the residual
  re-estimated from the classified fits, instead of at the initial eta
  draws. Under proportional error the old classification put many
  subjects in whichever component over-predicted. Split-eta mixtures now
  keep fixed membership instead of always falling back to
  `"regularized"`
  ([\#1296](https://github.com/nlmixr2/nlmixr2est/issues/1296)).

- A `saem` mixture fit no longer diverges (residual SD near 1e40, omega
  in the thousands) under some seeds. Each mixture chain’s current state
  is re-solved before its MCMC step, so the population reset of
  fixed-effect-only thetas between iterations no longer leaves a stale
  likelihood that froze the chain at a state that no longer fit
  ([\#1298](https://github.com/nlmixr2/nlmixr2est/issues/1298)).

- A `saem` fit whose estimates diverge (a non-finite value, a theta or
  omega variance above 1e10 in magnitude, or one inside
  [`exp()`](https://rdrr.io/r/base/Log.html) large enough that its
  back-transform or CV% overflows) now says so in `$runInfo` (“estimates
  diverged: …”) instead of returning as an ordinary fit with only a
  covariance failure noted
  ([\#1298](https://github.com/nlmixr2/nlmixr2est/issues/1298)).

- A covariate compared to string literals (`b2 * (tnom == "2")`) no
  longer gets permuted estimates or `PRED`. Each generated model (inner,
  pred, outer, saem, nlm, nlme, …) numbered the literals in its own
  order while the data was coded once in the model’s order; the
  generated models now use the data’s order, and a mismatch is an error
  ([\#1299](https://github.com/nlmixr2/nlmixr2est/issues/1299)).

- A model without etas whose covariate is compared to string literals no
  longer fails the table step (“error calculating tables”)
  ([\#1299](https://github.com/nlmixr2/nlmixr2est/issues/1299)).

- `saem` now estimates the component thetas of an eta shared by several
  `mix()` components (`mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))`)
  as that eta’s mean within each component. They used to be
  fixed-effect-only search parameters, so the components drifted apart
  while the shared eta’s variance absorbed the split; they also get an
  SA covariance SE now
  ([\#1296](https://github.com/nlmixr2/nlmixr2est/issues/1296)).

- `saem`’s soft-EM mixture methods (`mixProbMethod = "regularized"` and
  `"annealed"`) now weigh each component by the likelihood of the state
  its chain kept. They used the last rejected proposal’s, so the
  responsibilities were noise and the components merged into one
  ([\#1296](https://github.com/nlmixr2/nlmixr2est/issues/1296)).

- A parameter in a `delay()` duration (for example `delay(central, TR)`
  with `TR <- exp(lTR + eta.TR)`) is now finite-differenced in FOCEi,
  its family and the nlm family. Its symbolic sensitivity was zero (the
  lag’s own term and the jump each dose makes at `t + TR` were missing),
  so the fit left the delay at its initial estimate. The analytic
  covariance, the analytic outer gradient and the theta-sensitivity
  models fall back for such a model
  ([\#1300](https://github.com/nlmixr2/nlmixr2est/issues/1300)).

- A FOCEi fit whose `delay()` duration is estimated now solves three
  orders tighter than `sigdig` sets (`rtol = 1e-9` at `sigdig = 3`)
  unless the tolerance was given. Doses make the delayed state jump at
  `t + tau`, which the solver steps over, so the objective was jagged in
  `tau` and the optimizer stalled
  ([\#1300](https://github.com/nlmixr2/nlmixr2est/issues/1300)).

- A FOCEi fit whose final objective is more than
  `foceiControl(finalEtaTol=)` (default 1) above the lowest objective
  its search evaluated now re-solves the final ETAs from that
  evaluation’s ETAs, keeping per subject the lower objective, and
  reports the lowest point if it is still lower
  ([\#1286](https://github.com/nlmixr2/nlmixr2est/issues/1286)).
  Warm-started ETAs could fall into a secondary mode during the search
  and stay there, so a fit could end tens of points above an earlier
  iterate at nearly the same estimates. A remaining gap now warns that
  the fit did not converge.

- `saem` with `ebe = "mode"` no longer stops with “inv(): matrix is
  singular” when an eta’s estimated variance collapses to zero
  ([\#1270](https://github.com/nlmixr2/nlmixr2est/issues/1270)).

- An error inside `saem`’s Gaussian-quadrature objective or its
  linearized covariance, or while FOCEi or `nlm` builds its sensitivity
  model, now reaches the user as itself. Each calculation closed its
  progress bar in a way that raised the bar’s own message (“Error
  calculating likelihood”, “Error calculating covariance via
  linearization”, “Aborted calculation”) in place of the error that
  stopped it.

- `foceiControl(fast = TRUE)` now falls back to `fast = FALSE` for an
  [`ar()`](https://rdrr.io/r/stats/ar.html) residual whose correlation
  is fixed (`ar1.cor <- fix(0.9)`) or modeled (`ar(corv)`), as it
  already did for an estimated one. Such a fit stopped with “The
  following parameter(s) are required for solving: rx_arNf_cp,
  rx_arEp_cp, rx_arT_cp”: the check for an
  [`ar()`](https://rdrr.io/r/stats/ar.html) residual looked only at the
  estimated correlations, so the analytic gradient was built without the
  AR(1) lines. For the same reason `covMethod = "analytic"` now declines
  such a fit up front with the [`ar()`](https://rdrr.io/r/stats/ar.html)
  reason (“an ar() residual is out of analytic-covariance scope”) and
  uses the finite-difference covariance; for a modeled correlation it
  used to try the analytic one and fall back only when its information
  matrix would not invert.

- `saem` now keeps each iteration’s `phiM` draws in memory instead of a
  temp file. A temp-space cleaner (common on HPC clusters) could delete
  that file during a long fit, which then failed after its last
  iteration with “cannot open the connection”
  ([\#1276](https://github.com/nlmixr2/nlmixr2est/issues/1276)). The
  objective also no longer uses the 4-digit text copy of the draws, so
  it can differ slightly from earlier versions.

- `foceiControl(mceta = n)` with `n >= 1` again optimizes only the best
  starting point (eta=0 or an Omega draw), as before 7.1.0; it no longer
  also solves from eta=0 when a draw wins. The new `mcetaOpt = TRUE`
  instead optimizes from every draw and from eta=0 and keeps the lowest
  converged optimum, which can find an optimum the starting objective
  misses (and never ends above `mceta = 0`) at the cost of one inner
  optimization per start
  ([\#1242](https://github.com/nlmixr2/nlmixr2est/issues/1242)).

- A model that reads `newind` is now estimated as rxode2 solves it: 1 at
  a subject’s first record and 2 after. The estimators’ own walks over a
  subject’s records (the FOCEi family, `saem`, `nlm`) never advanced it,
  so the model read 1 at every record while the fit’s table, from
  rxode2, read 2, and the fit differed from the same model reading a
  first-record column of the data. This takes effect with an rxode2 that
  has `setIndNewind()` in its C pointer table; with an older rxode2 the
  estimators read `newind` as before.

- `saem` no longer crashes R on a model with a lagged dose (`alag()`) or
  a modeled infusion duration when the data has no more subjects times
  chains (`nmc`) than the model has states. Its prediction walk, and the
  search for each subject’s conditional mode, read the lag or duration
  from the subject numbered by the state count rather than from the
  subject walked; with enough subjects that read another subject’s
  values, without changing the fit.

- SAEM no longer samples a [`fix()`](https://rdrr.io/r/utils/fix.html)ed
  theta without an eta (such as a fixed allometric exponent or a
  covariate effect fixed at 0) per subject. Its starting jitter and MCMC
  draws made it act as an extra random effect during burn-in, so a
  covariate term fixed at 0 gave a different fit from the model without
  it. Such a model now fits exactly like the model without the term and
  like `saemControl(literalFix = TRUE)`. The earlier behavior, where the
  theta moves during the fit and arrives at its fixed value, is kept as
  `saemControl(fixedNoEta = "converge")`
  ([\#1287](https://github.com/nlmixr2/nlmixr2est/issues/1287)).

- `setOfv(fit, "focei")` (and `"foce"`/`"fo"`) now substitutes the fit’s
  fixed thetas before evaluating the objective. A `linCmt()` SAEM fit
  whose time-varying covariate entered only through a fixed theta could
  need more sensitivity-carry columns than rxode2 provides and stopped
  ([\#1287](https://github.com/nlmixr2/nlmixr2est/issues/1287)).

- A FOCEi-family `linCmt()` fit whose (parameter, eta) pairs need more
  sensitivity-carry columns than rxode2 provides now first drops the
  pairs whose covariates are constant within every subject of the data
  (their standard gradient is exact) instead of stopping. A
  2-compartment oral model with allometric weight on four parameters and
  a time-varying flag on CL and F now fits
  ([\#1287](https://github.com/nlmixr2/nlmixr2est/issues/1287)).

- A `linCmt()` model with a time-varying covariate on a compartment
  parameter is now fitted by FOCEi, foce, fo and posthoc as its ODE twin
  is, under `"locf"`, `"midpoint"` and `"nocb"` and a covariate’s own
  declaration of one of them (`nocb(wt)`); a declared `linear()` is
  carried as the mean of its two records. The sensitivity carry read the
  covariates of the record ending each interval, while rxode2 advances
  the interval with its own: on theo_sd with a covariate step at 6 h,
  focei at the initial thetas gave 321.4099 (`"locf"`) and 325.7027
  (`"midpoint"`) against the ODE model’s 318.8375 and 324.3126. They are
  now equal. With an rxode2 that advances every interval with the end
  record’s covariates, as rxode2 5.1.8 does, the carry reads them the
  same way.

- FOCEi now fits a `linCmt()` model with inter-occasion variability
  whose occasion changes within a subject as its ODE twin. The
  sensitivity carry left such models alone (the IOV rewrite puts the
  subject and the occasion etas in one parameter), so their gradient
  ignored the change of occasion: on theo_md with IOV on `cl` and the
  occasion stepping at 144 h, the objective at the initial estimates was
  487.3129 against the ODE model’s 473.1587, and `setCov(fit, "imp")`
  installed the repaired `"|imp|"`. They now agree to the solver’s
  tolerance (to 1e-7 at `atol = rtol = 1e-10`; 473.1498 against 473.1587
  at the defaults), under either `iovMethod`. The carry has as many
  columns as the loaded rxode2 provides (8 with rxode2 5.1.8; see
  [`rxode2::linCmtCarryMaxPairs()`](https://nlmixr2.github.io/rxode2/reference/linCmtCarryMaxPairs.html)).
  A FOCEi-family fit of a model needing more columns than that is solved
  as ODEs, with a warning, rather than giving the etas past the cap the
  standard gradient: that made the objective depend on the order the
  etas were declared in, and match neither the ODE model nor
  `linCmtSensCarry = "none"`
  ([\#1318](https://github.com/nlmixr2/nlmixr2est/issues/1318)). A model
  is translated only when, after the subject-constant pairs are dropped
  ([\#1287](https://github.com/nlmixr2/nlmixr2est/issues/1287)), the
  pairs still past the cap have a covariate that varies within a subject
  in the data (or the build would otherwise stop), and a numeric `cmt`
  in the data keeps naming the same compartment. Such a fit with
  [`fix()`](https://rdrr.io/r/utils/fix.html) thetas or zero omegas
  reports the ODE model as its `$ui`, so its data and refits
  ([`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md))
  agree. The `agqf`, `fagq`, `flaplace` (and their `m`/`i` variants) and
  `vae` methods now also get the ODE translation of a mixed
  `linCmt()`/ODE model that the rest of the FOCEi family gets.

- `vaeControl(nonMuTheta = "eta")` and `"fix"` now inject the temporary
  eta without changing the model when the theta sits under `*`, `/`, `^`
  or a unary minus: `exp(e_cov_f * COV)` becomes
  `exp((e_cov_f + eta.e_cov_f) * COV)`, not
  `exp(e_cov_f + eta.e_cov_f * COV)`
  ([\#1234](https://github.com/nlmixr2/nlmixr2est/issues/1234)).

- A `saem` fit with inter-occasion variability now reports its
  Gaussian-quadrature objective. Since IOV arrived (6.0.0), every such
  fit reported a FOCEi objective in its place, so its AIC and BIC were
  not comparable with other `saem` fits; the only sign was the message
  “gaussian quadrature failed, changed to focei” when the objective was
  first read. The quadrature, which runs after the fit, solved with an
  event matrix rebuilt from the data, which had lost the occasion
  column.

- `foceiControl(outerOpt = "newuoa")` now stops the outer optimization
  at `maxOuterIterations` function evaluations, as `outerOpt = "uobyqa"`
  and `"bobyqa"` do; it used to ignore the limit and run NEWUOA to
  convergence.

- A mixture (`mix()`) model that declares a covariate’s interpolation,
  such as `locf(WT)`, now fits with `focei`; it stopped with “syntax
  errors” and “‘WT’ cannot have more than one interpolation method”,
  since the declaration reached its EBE model twice.

- `saem` now reports the non-mu-referenced thetas it actually used. With
  `nonMuTheta = "regress"` (the default) the model ran at the directly
  optimized values, but `$theta` showed the regression estimate taken
  before that optimization, so the reported thetas, etas and tables
  disagreed.

- A population parameter (`theta`) that starts at exactly 0, such as a
  covariate effect, is now estimated instead of staying at about 0
  ([\#1228](https://github.com/nlmixr2/nlmixr2est/issues/1228)). Its
  scale used to be the `zeroTheta` nudge (0.001); it is now a typical
  magnitude, `1/sd()` of the covariate it multiplies (or 1), for FOCEi,
  nls and the nlm family. FOCEi also moves its start by one Newton step
  (`foceiControl(zeroThetaStep=)`) when that lowers the objective.

  Likewise a general-likelihood fit (`ll()`,
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html), …) now reports the
  mu-referenced thetas its direct optimization settled on rather than
  the sampled-mean update.

- `saem` now uses censoring (M2/M3/M4) for
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html) and `cauchy()` endpoints; it
  scored a censored observation by its density at the limit.

- Building the `saem` model from a compressed ui (as
  `rxUiGet.saemModel()` receives outside a fit) no longer stops with
  “invalid ‘envir’ argument”.

- M2 censoring (`CENS = 0` with a finite `LIMIT`) now conditions on the
  side of the limit the observation is on, not the prediction. Before,
  the objective had a kink wherever a prediction crossed the limit, and
  an observation predicted on the wrong side of it was scored against
  the wrong tail.

- On Windows with more than one thread, `est = "imp"` and `"impmap"` no
  longer crash (ODE models) or give estimates that depend on the number
  of threads (`linCmt()` models); affected since 7.1.0. Linux and macOS
  were not affected.

- A population parameter (`theta`) that starts at exactly 0, such as a
  covariate effect, is now estimated instead of staying at about 0
  ([\#1228](https://github.com/nlmixr2/nlmixr2est/issues/1228)). Its
  scale used to be the `zeroTheta` nudge (0.001); it is now a typical
  magnitude, `1/sd()` of the covariate it multiplies (or 1), for FOCEi,
  nls and the nlm family. FOCEi also moves its start by one Newton step
  (`foceiControl(zeroThetaStep=)`) when that lowers the objective.

- A fit that fails late in its output step (for example a `saem` fit
  whose inter-occasion variability cannot be finalized) now reports its
  own error. The timing step read the fit’s time table before the fit
  had one, and its “object ‘time’ not found” replaced the error.

- `est = "vae"`, `"emvi"` and `"fbvi"` count as observations the records
  FOCEi’s translated data keeps as observations, so an EVID 0 record
  with a missing DV, `MDV = 1`, a missing TIME or a compartment-off
  (negative) CMT is not one; with a missing DV at an observation time
  `est = "vae"` stopped on missing values. The three also give data
  without an EVID column the EVID FOCEi gives it: with an AMT column, an
  MDV column stands for the EVID, and without one a NaN AMT is a dose,
  which all three used to read as no dose; with no AMT column (for
  example ID, TIME and DV only) every record is EVID 0, where `"emvi"`
  and `"fbvi"` used to stop with “replacement has 0 rows”. These
  estimators and the benchmark observation count now stop with FOCEi’s
  message, and in FOCEi’s order, on an EVID, MDV or AMT column not
  stored as numbers, an infinite TIME or a missing ID, instead of
  reading the data anyway; a logical ID, which FOCEi cannot read either,
  stops too.

- `est = "vae"`, `"emvi"` and `"fbvi"` drop a subject that has records
  but no observations, with a warning naming it, as FOCEi does; they
  used to stop with “The etaMat must have the same number of ETAs (rows)
  as subjects”. A record with a missing ID is now an error that says so.

- `est = "vae"` now gives the same fit for data that is not sorted by
  time within a subject as for sorted data, as `"emvi"` and `"fbvi"`
  already did; it used to pair the predictions with the observations in
  data order (the estimates moved by about 1%).

- Whether a model has inter-occasion variability is now read from the
  model itself, not from the last fit’s IOV rewrite. The
  analytic-gradient scope checks called outside a fit (`ui$foceiOuter`,
  the VAE gradient scope) no longer depend on the previous fit in the
  session; inside a fit they were not affected, since each fit sets the
  rewrite before they run. A theta named like an IOV variable of the
  previous fit is no longer taken for an IOV magnitude, which left it
  out of `ui$foceiSkipCov`’s covariance thetas, the mu-referenced thetas
  and, during an `est = "vae"` fit, the nonMuTheta handling.

- A subject-level repeated omega block (`same()`, lotri 1.0.5) beside
  inter-occasion variability no longer stops a FOCEi-family fit with
  “invalid first argument”. A method that cannot keep a repeated block’s
  variances equal now refuses a model built with one and names the
  methods that can: `est = "nlme"` estimated each copy on its own
  without a word, and `saem`, `imp`, `impmap`, `qrpem` and the `npag`
  and `npb` family stopped with unrelated errors. A third-party method
  is refused too until it declares
  `attr(nlmixr2Est.<method>, "sameBlock")`: `TRUE` when it keeps the
  tie, `"fixed"` when it does not estimate omega (see
  [`?nlmixr2Est`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)).

- A fit’s model (`fit$ui`) kept a repeated (`same()`) block’s copies as
  ordinary etas, so a refit from it, or from
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) on it,
  estimated each copy on its own. It now keeps the tie, and a method
  that cannot keep it refuses such a refit too. A fit made before this
  change keeps its old model (the copy at condition `"id"`), so a refit
  from it still runs untied; rerun the fit to get the tie.

- With a time-varying covariate on a `linCmt()` parameter, an eta whose
  block repeats another’s (`same()`) was left out of the sensitivity
  carry added in 7.1.0, so its analytic gradient took the parameter as
  constant within a subject; it now gets the carry like any other
  subject-level eta.

- An interrupt (or another C++ error) during an `est = "lbfgsb3c"` fit
  no longer leaves R’s error handling broken. The error passed through
  R’s own frames while it unwound, and the next R error could crash the
  session; it is now held until those frames have returned.

- [`addCondDist()`](https://nlmixr2.github.io/nlmixr2est/reference/addCondDist.md)
  on a SAEM fit that stopped early (autoStop, plateau, `stopFile`,
  `maxTime`) now draws from the last half of the `nEm` iterations that
  ran, not of the configured `nEm`, so the draws no longer reach back
  into burn-in
  ([\#1755](https://github.com/nlmixr2/nlmixr2est/issues/1755)).

- [`etaSamples()`](https://nlmixr2.github.io/nlmixr2est/reference/etaSamples.md)
  on a SAEM fit with `nBurn = "auto"` now counts the `nEm` iterations
  from the burn-in the fit used, not from `nBurnMax`, so it reuses the
  fit’s own chains instead of running a new MCMC
  ([\#1755](https://github.com/nlmixr2/nlmixr2est/issues/1755)).

#### NPDE

- NPDE now decorrelate a subject’s observations. The Cholesky route
  multiplied by `inv(U)` instead of `inv(U)'` and the eigen fallback
  used `V^(1/2)` instead of `V^(-1/2)`, so NPDE within a subject stayed
  correlated
  ([\#1592](https://github.com/nlmixr2/nlmixr2est/issues/1592)).

- NPDE of censored observations now draws each censored value from the
  subject’s simulated predictive distribution (a Gaussian copula of the
  simulations), conditional on its measured observations and truncated
  to its censoring interval, for every `tableControl(censMethod =)` but
  “omit”. The simulations themselves are left untruncated. Before, NPDE
  under “truncated-normal”, “ipred” and “pred” used whatever the
  residual step had written into the shared DV (a draw around IPRED, or
  IPRED/PRED), and “epred” used the LOQ itself. The residual columns are
  unchanged.

- NPDE under `censMethod = "omit"` now gives censored observations NA
  and leaves them out of the decorrelation. Before, the residual step’s
  NA spread through the decorrelation and the subject’s NPDE were
  meaningless.

- NPDE under `censMethod = "cdf"` now imputes censored observations the
  same way as the other methods, so it is N(0, 1) when the model is true
  ([\#1226](https://github.com/nlmixr2/nlmixr2est/issues/1226)). Before,
  it rescaled a decorrelated pd that had used the LOQ as the
  observation, ignored censoring limits, and drifted negative as the
  censored fraction grew.

- `censMethod = "cdf"` and `"epred"` now compute the residuals (RES,
  CWRES) of censored observations from the DV the NPDE pass imputed, as
  documented. Before, the NPDE pass’s DV was handed on but never used,
  so those residuals used the LOQ.

- NPDE’s back-transformation of EPRED and DV now uses each observation’s
  own transform; it used the first subject’s rows for every subject.
  \### Tables

- The `IWRES` column of `fit$shrink` reported a `p-value` above 1 for a
  positive mean; it is now the two-sided t-test, as for the ETAs
  ([\#1728](https://github.com/nlmixr2/nlmixr2est/issues/1728)).

- `tidy()` fixed-effect `p.value`s are now two-sided t-test p-values;
  they were the one-sided upper tail, so a negative estimate reported a
  p-value near 1
  ([\#1593](https://github.com/nlmixr2/nlmixr2est/issues/1593)).

- The BSV/IOV CV% in the parameter table switched to scientific notation
  (e.g. `7.64e+35`) at or above 1e6; it printed every digit of a huge
  log-normal CV%
  ([\#1386](https://github.com/nlmixr2/nlmixr2est/issues/1386)).

- CWRES/WRES no longer build two dense observations x observations
  matrices (`F Omega F'`) to read their diagonals; the eta sensitivities
  are kept sparse and only the diagonal is computed, so the table step
  of a large dataset no longer runs out of memory there
  ([\#1354](https://github.com/nlmixr2/nlmixr2est/issues/1354),
  [\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- The table step solves the fit’s ipred/pred and display models in one
  shared ODE pool over the fit’s own events instead of three separate
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  setups, writing only the columns the tables use. The tables are
  unchanged, including the ODE method/tolerance fallback;
  `options(nlmixr2.tablePool = FALSE)` restores the old route
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- With an rxode2 that exports its output-record walk, `addDosing = TRUE`
  tables (with either `subsetNonmem`) are solved in the pool too, and
  the rows, dose columns and kept columns come from rxode2’s own walk,
  so they are the rows
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  gives ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- Mixture (`mix()`) fits’ tables are solved in the pool as well, each
  subject with its own mixture assignment; the two routes share the code
  that passes the assignments to rxode2
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- Fits with resets (EVID 3), `mtime()` records or a string assignment
  solve their tables in the pool too, laid out by rxode2’s own record
  walk; the rxSolve() route’s drop of the `mtime()` rows is shared by
  both routes
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- With an rxode2 that says which solves
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  refuses, tables of fits solved with any ODE method (not only liblsoda,
  lsoda and dop853) are solved in the pool; a solve
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  would refuse goes to
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  for its own error
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- A `keep =` column the fit’s data lacks no longer sends the table to
  the
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  route: rxode2 leaves it out, with its own warning, as before
  ([\#1356](https://github.com/nlmixr2/nlmixr2est/issues/1356)).

- `addDosing = TRUE` tables of a single subject no longer stop with
  “subject code 0 of the solved rows has no row in the eta table”: the
  solve has no id column for one subject, and its `ID` was put back only
  when the frame began at `time`.

- `addDosing = TRUE` tables with `npde = TRUE` now give each observation
  the NPDE of the same table without dosing rows and `NA` on dosing
  rows; the NPDE columns were longer than the table and out of row
  order, and the dosing rows changed the simulations.

- Printing a fit with estimated correlations no longer leaves the
  `broom.mixed.sep1`/`sep2` options set, which renamed later
  [`confint()`](https://rdrr.io/r/stats/confint.html) and `tidy()` terms
  to `sd:eta`/`cor:eta.v,eta.cl`.

- `tidy()` and [`confint()`](https://rdrr.io/r/stats/confint.html) now
  report only the model’s thetas. A non-mu-referenced eta’s row of
  `$parFixedDf` (and an IOV fit’s occasion variability row) used to be
  listed as a fixed effect or interval of `NA`s, and
  `confint(exponentiate = NA)` and `tidy(exponentiate = NA)` stopped on
  it (“NAs are not allowed in subscripted assignments”).

- [`confint()`](https://rdrr.io/r/stats/confint.html) now lists the
  subject-level variability after the thetas, as lme4 lists its variance
  components: one `sd__<eta>` row per eta and one `cor__<eta>.<eta>` row
  per estimated correlation, with the same values
  `tidy(effects = "ran_pars")` reports. Their intervals (`method=` in
  [`confint()`](https://rdrr.io/r/stats/confint.html), `conf.method=` in
  `tidy()`) come from the Omega rows of `$cov` (delta method, Wald on
  log(SD) and Fisher z) when present, otherwise from the Wishart
  distribution of Omega over the subjects (`"auto"`, the default; or
  `"cov"`/`"wishart"`). A fixed Omega element, or any under
  `est = "posthoc"`, has no interval. `tidy(scales = "vcov")` (one value
  per element of `effects`, as broom.mixed) and
  `confint(scales = "vcov")` report the same terms as `var__`/`cov__`
  variances and covariances, as broom.mixed does for lme4. An IOV fit’s
  occasion variability follows, grouped under its occasion variable
  (e.g. `occ`); its Wishart interval counts subject-occasions. The
  residual-error rows of `tidy()` kept their `conf.int` interval; it was
  `NA`. `tidy()` also accepts broom.mixed’s `effects = "ran_coefs"`.

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) under
  `covsInterpolation = "midpoint"` now fills its grid covariates with
  the mean of the two neighboring records, as rxode2 and
  `approxfun(method = "constant", f = 0.5)` do; it stepped at the
  midpoint, so its curves disagreed with the fit. Occasion columns step
  at the previous record (locf) under midpoint
  ([\#1283](https://github.com/nlmixr2/nlmixr2est/issues/1283)).

- `tableControl(npde = TRUE)` and
  [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  no longer abort R when a subject has no observations (“Col::subvec():
  indices out of bounds”). That subject’s NPDE columns are `NA`, as its
  other table columns are. The NPDE of a fit with a single subject no
  longer fails either.

- In a model with labels, the `Parameter` column of `$parFixed` is now
  empty for a non-mu-referenced eta’s row; it printed `<NA>`.

- In a model with a normal and a non-normal endpoint (such as
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html)), a subject with no
  observations of the normal endpoint left every subject before it in
  the data (the next subject, when it was the first) with CWRES, CRES
  and CPRED computed from another subject’s etas (or none), since
  nlmixr2est 2.1.0. Each row now takes its own subject’s.

- A finite-difference gradient or Hessian no longer takes a slope of 0
  where its differences do not solve.

  - When the steps on one side of a parameter never solve, the step
    search takes the one-sided difference on the other side. It did that
    already when the minus side failed; when the plus side failed at
    every step, it returned 0.
  - When neither side solves, every nlm-family optimizer (`nlm`,
    `nlminb`, `optim`, `n1qn1`, `lbfgsb3c`, `trust`) stops with an error
    naming the parameter (“the gradient of ‘x’ is not finite: its finite
    differences solved on neither side”). Its slope used to be 0, so the
    parameter kept its initial value without a warning; `nlm` and
    `nlminb` returned every initial estimate. `nls` keeps its handling:
    it takes such a slope as 0 and warns (“solved items that were NaN/NA
    were replaced with 0.0”).
  - FOCEi keeps such an eta’s slope (and its eta Hessian column) at 0
    and says how often in the fit’s `runInfo` (“eta finite differences
    solved on neither side N times; slope 0”). With `innerOpt = "trust"`
    the quasi-Newton Hessian methods now start from that finite Hessian;
    a `"bofill"` fit of such a model could end at a meaningless
    objective. The outer `shi21maxOuter` gradient asks for a reset, as
    the other outer gradients do, and `est = "imp"`, `"impmap"` and the
    variational methods drop the sample.
  - A step search also stops at a step shrunk too small to move its
    parameter, and a difference at a step that does not move it gives no
    slope. It used to difference the parameter with itself and report 0.
    A Hessian column at a saved step that does not move its parameter is
    likewise no slope rather than 0, and a forward search whose plus
    step rounds away takes the backward difference when that side moves.
  - A search allowed no iterations (`shi21maxFD = 0` and the like) takes
    the difference at its starting step. It used to give a slope of 0 on
    the evaluation that searched for the step (for an eta, the first for
    each subject); later evaluations reuse the saved step and were not
    affected.

  Fits whose differences solve are unchanged, apart from that last case.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  now rejects the integer codes it has no case for, `eventType = 1` and
  `optimHessType = 2` or `optimHessCovType = 2`, with an error that
  names the accepted values. They used to be accepted: `eventType = 1`
  left the finite-difference eta gradient at 0, and Hessian type 2 gave
  a Hessian of zeros. The names and the codes the control stores
  (`eventType` 2 and 3, the Hessian types 1 and 3) are accepted as
  before.

- A fixed eta that estimation leaves out, such as `eta.v ~ fix(0)`, no
  longer prints [`fix()`](https://rdrr.io/r/utils/fix.html) in the BSV
  column of `$parFixed` when the model also has a fixed theta; the cell
  is empty, as it is without one.

#### Predictions

- `predict(fit, newdata, level = "individual")` now gives each subject
  the fit’s etas for its own ID. They went to the subjects by position:
  - with the subjects of `newdata` in another order, each took another
    subject’s etas (up to 5.4 off on theo_sd);
  - with only some of them, rxode2 repeated those subjects over the rows
    of etas, as a simulation: two subjects of a 12-subject fit came back
    as 6 sets, 132 rows;
  - a subject the fit did not estimate silently took the etas at its
    position. It now gets etas of 0, with a warning (“1 subject(s) not
    in the fit get etas of 0”), also when its observation records have
    no DV, as a prediction grid’s;
  - a fit with a subject that has no observations stopped with “number
    of parameters (11) solved by rxode2 for multi-subject data needs to
    be a multiple of the number of subjects (12)”.

  A numeric ID matches the fit’s by value (`1e5` matches subject
  100000). `newdata` without an ID column, such as an event table of one
  subject, is still predicted once for each fitted subject.

#### Inter-occasion variability

- After a saem fit with `iovMethod = "collapsed"`, `$parFixed` and
  `$parFixedDf` now report the user’s theta (e.g. `tcl`), with the SE of
  the copies’ shared mean and the BSV of the restored eta, instead of
  the internal per-occasion copies `rx.tcl.<k>`
  ([\#2007](https://github.com/nlmixr2/nlmixr2est/issues/2007)).
  `$shrink` likewise reports the restored etas (`id`) and occasion
  deviations (`occ`) rather than the copies `rx.eta.cl.<k>`, so the
  theta’s `Shrink(SD)%` cell is filled. per-occasion copies `rx.tcl.<k>`
  ([\#2007](https://github.com/nlmixr2/nlmixr2est/issues/2007)).

- Under saem’s `iovMethod = "collapsed"`, a theta likelihood penalty
  (e.g. `thetaL2`) on a theta the rewrite splits per occasion (`tcl` -\>
  `rx.tcl.<k>`) errored with “likelihood penalty theta not in model”;
  the penalty now reads the copies’ shared mean
  ([\#1810](https://github.com/nlmixr2/nlmixr2est/issues/1810)).

- The pooled occasion column of an IOV fit’s `$shrink` divided the
  unit-variance occasion etas’ variance by the occasion variance, so its
  shrinkage was wrong (strongly negative for a small variance); the
  occasion columns’ `mean`/`var`/`sd` are now on the scale of `$iov`
  ([\#1728](https://github.com/nlmixr2/nlmixr2est/issues/1728)).

- saem’s two-level IOV (`iovMethod = "twoLevel"`, `"theta"` and
  `"collapsed"`) no longer shrinks the occasion variance toward zero
  when subjects have different numbers of occasions. The pooled variance
  now averages over the subject-occasions in the data instead of
  counting each absent occasion as a zero deviation
  ([\#1504](https://github.com/nlmixr2/nlmixr2est/issues/1504)).

- `saemControl(iovMethod = "collapsed")` now samples a subject’s absent
  occasions from their conditional prior instead of freezing them at the
  mean, which pinned the subject’s between-subject deviation toward zero
  on unbalanced occasion designs
  ([\#1504](https://github.com/nlmixr2/nlmixr2est/issues/1504)).

- `saemControl(iovMethod = "theta")`, also the automatic fallback for
  models `"twoLevel"` does not cover, no longer underestimates the
  occasion variances 4-6 fold (one collapsed to zero). For saem, the
  shared rewrite now gives each occasion level an eta, all sharing one
  variance with a closed-form update, instead of a magnitude theta moved
  as a fixed effect
  ([\#1319](https://github.com/nlmixr2/nlmixr2est/issues/1319)). The
  parameter table keeps an `iov.x` row with its CV (or SD), which
  `"twoLevel"` fits now get too, and
  [`logLik()`](https://rdrr.io/r/stats/logLik.html), AIC and BIC count a
  pooled variance once instead of once per occasion.

- saem refuses a `prior()` on an occasion variance again; the IOV
  rewrite dropped it before the prior check ran, so the fit ignored it
  ([\#1319](https://github.com/nlmixr2/nlmixr2est/issues/1319)).

- A saem fit with pooled occasion variances (`iovMethod = "twoLevel"` or
  `"theta"`) now reports each one once, as `om.iov.x` in `$cov` and
  `V(iov.x)` in `$parHistData`, under every `covMethod` and with a
  single occasion level. Its standard error comes from the information
  restricted to one shared variance, rather than the average of the
  per-occasion covariances, which overstated it for unbalanced occasions
  ([\#1319](https://github.com/nlmixr2/nlmixr2est/issues/1319)).

- A model whose occasion-level eta name starts with `eta.`
  (`eta.ka.occ ~ 0.1 | OCC`) now fits. The SAEM temporary-eta cleanup
  took every `rx.eta.` name, including the `rx.eta.ka.occ.<occ>`
  occasion columns, so every estimator stopped with “incorrect number of
  dimensions”. It now removes only the temporary etas saem records
  creating
  ([\#1233](https://github.com/nlmixr2/nlmixr2est/issues/1233)).

- The occasion of an IOV model now steps at its first record (locf)
  under every `covsInterpolation`, as rxode2 steps the occasion
  variables of a nested omega. The IOV rewrite read the occasion as a
  covariate, so under `"nocb"` an occasion’s etas took effect from the
  record before, and under `"midpoint"` or `"linear"` a fractional
  occasion between two took neither occasion’s etas. Fits of IOV models
  under those interpolations change: on theo_sd with an occasion change
  at 5 h, focei’s objective at the initial estimates was 136.2144 under
  `"nocb"` and 140.5934 under `"midpoint"`; it is now 132.0456, as under
  `"locf"`. Individual
  [`predict()`](https://rdrr.io/r/stats/predict.html) and
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) step the
  occasion etas the same way, so they equal the fit’s IPRED under every
  interpolation. A model that declares `nocb()`, `linear()` or
  `midpoint()` for an occasion variable stops: “occasion variable(s)
  ‘occ’ (nocb) must use ‘locf’ interpolation”.

- A fit with inter-occasion variability keeps its `omega` as the nested
  `lotri` list it is, one block per level, so `rxSolve(fit)` works; it
  stopped with “The following parameter(s) are required for solving:
  iov.cl, eta.v”. `as.matrix(fit$omega)` now stops for such a fit
  (“cannot convert multiple level lotri matrix to simple matrix”);
  `lotri::lotriMat(fit$omega)` gives the whole matrix.

- `predict(fit, level = "individual")` now works on a fit with
  inter-occasion variability; it stopped with “attempt access index 0/0
  in VECTOR_ELT”. Each record takes its subject’s estimates, joined on
  the subject and its occasion, so the predictions are the fit’s IPRED,
  in any row order of `newdata`. A subject or occasion the fit did not
  estimate gets etas of 0, with a warning.

- Population [`predict()`](https://rdrr.io/r/stats/predict.html) of a
  fit with inter-occasion variability now works, and gives its PRED; it
  stopped with “The following parameter(s) are required for solving:
  iov.cl, eta.v”.

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) now works on
  a fit with inter-occasion variability; it stopped with “The following
  parameter(s) are required for solving: iov.cl”. Its individual curve
  carries each occasion from its first record (locf, in the fit’s record
  order), and its population curve sets every eta, of every level, to
  zero.

- A model whose only random effects are occasion ones
  (`iov.cl ~ 0.1 | occ` with no subject-level eta) now fits with
  `focei`, `foce`, `saem`, `laplace`, `agq`, `imp` and `npag` (`focei`
  and `foce` in either IOV expansion; `saem`’s `"twoLevel"` and
  `"collapsed"` IOV methods, which need a subject-level eta on the same
  parameter, fall back to `"theta"`). It used to stop with “missing
  value where TRUE/FALSE needed” or “arguments imply differing number of
  rows”: the IOV rewrite copied its template rows from an eta that was
  not there, and its output step lost the shape of tables left with one
  column.

- A `saem` IOV fit no longer warns that `iov.cl` “has the following
  user-defined boundaries”: the bound was the IOV rewrite’s own, not the
  user’s.

#### Documentation

- New
  [`?nlmixr2Shrinkage`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Shrinkage.md)
  documents the rows of `fit$shrink`: its shrinkage is centred on the
  ETA mean with an `n-1` divisor, which differs from an uncentred
  root-mean-square form when the ETA mean is far from 0
  ([\#1728](https://github.com/nlmixr2/nlmixr2est/issues/1728)).

- [`?foceiControl`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  now says that the ODE solver sets the FOCEi objective’s noise floor at
  fixed parameters, and that `rxControl(method = "dop853")` gives a much
  smoother objective for a non-stiff model
  ([\#1278](https://github.com/nlmixr2/nlmixr2est/issues/1278)).

- [`?tableControl`](https://nlmixr2.github.io/nlmixr2est/reference/tableControl.md)
  now says that NPDE under `censMethod = "omit"` are not expected to be
  N(0,1) once observations are censored: below a lower limit the
  quantified observations it keeps are the high ones, so their mean
  drifts upward as more is censored. It points to `"truncated-normal"`,
  which keeps the censored rows
  ([\#1227](https://github.com/nlmixr2/nlmixr2est/issues/1227)).

- [`?augPred`](https://rdrr.io/pkg/nlme/man/augPred.html) says that its
  curves for a `linCmt()` model with time-varying covariates are
  approximate with rxode2 5.1.8 or earlier: under the default `"locf"`
  interpolation that rxode2’s `linCmt()` took a covariate’s value at the
  end of each interval, so the times
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) adds moved
  where a change takes effect. Later rxode2 versions solve such a model
  as the equivalent ODE model does.

- [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  and
  [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md)
  now work on a fit with inter-occasion variability, including one run
  with `calcTables = FALSE`. They stopped with “The following
  parameter(s) are required for solving: occ, …” (the parameters listed
  depend on the model and the method). A fit with inter-occasion
  variability now keeps the model it estimated (the occasion rewrite, or
  `saem`’s two-level or collapsed model) with its thetas and etas, and
  they,
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  and
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md)
  evaluate that model, without refitting it. They give the columns and
  NPDE the fit computes itself, also for `iovMethod = "collapsed"`
  ([\#1243](https://github.com/nlmixr2/nlmixr2est/issues/1243)).

- [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  no longer refits the model with no iterations. Its columns come from
  the fit’s own table step, with the fit’s table settings (such as
  `addDosing`), and its objective from
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md).

- [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md)
  and
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  now work on a fit with mu-referenced covariates (such as
  `log(WT/70)`). The fit’s compiled models read the internal
  `nlmixrMuDerCov#` columns, so they stopped with “The following
  parameter(s) are required for solving: nlmixrMuDerCov1”; they are now
  rebuilt from the user’s model when needed.

- A fit with inter-occasion variability is now finished like any other
  when it is run with `tableControl(npde = TRUE)` or has a subject with
  no observations. Its model, fixed and random effects, `omega`,
  parameter table and data kept the expanded occasion etas (such as
  `rx.iov.cl.1`) and their magnitude thetas.

- A `saem` fit with a mu-referenced covariate (such as
  `cl <- exp(tcl + eta.cl + wt.cl * log(WT / 70))`) run with
  `tableControl(npde = TRUE)` is now finished like one without NPDE. Its
  table, data and model kept the `nlmixrMuDerCov1` column it was fitted
  with.

- [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md)
  now applies the `keep` and `drop` of its `table`, as it applies its
  `keep` and `drop` arguments; it ignored them.

- [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  now records its time in the fit’s `time` table; it was lost.

## nlmixr2est 7.2.1

CRAN release: 2026-10-14

### Bug fixes

- The Gill (1983) finite-difference step search now floors its estimate
  of the error in the objective at `gillRtol`
  (`max(|f|, 1) * gillRtol`), so an objective near 0 no longer shrinks
  the steps to roundoff. This fixed the
  [`nlmixr2GradFun()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2GradFun.md)
  example erroring with a zero gradient on macOS and linux-arm64. A
  search that accepts an interval with zero curvature (f locally linear)
  now keeps its starting interval instead of an infinite one, and a
  search that ends as “Odd/Linear Grad” reports the central difference
  at its starting interval rather than at its last, largest trial step.

- A test compared the C++ damped-BFGS update bitwise with the former R
  one; it now allows for rounding differences (failed on CRAN’s noLD
  check).

## nlmixr2est 7.2.0

CRAN release: 2026-10-13

### New features

- `nlminbControl(solveType = "hessian")`, the default, now takes the
  covariance from central differences of the analytic gradient at the
  estimates (`covMethod = "nlminb"`, labelled `"r (nlminb)"`), the
  Hessian `nlmControl(covMethod = "nlm")` uses, instead of a separate
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  stencil. On theo_sd the standard errors match the stencil’s and the
  covariance takes 0.01 s instead of 0.9 s; on a pooled warfarin model
  the stencil differenced solver noise along the ka/ktr ridge.
  `covMethod = "r"` keeps the stencil.

- `setCov(fit, "sa")` on a SAEM fit continues the fit’s own MCMC chains:
  the covariance phase starts from the fit’s last iteration and runs no
  new warm-up iterations (`nSaCov` instead of `nBurn + nEm + nSaCov`).
  The Monte Carlo path differs from a cold start, so the standard errors
  differ by Monte Carlo noise; `saControl(warmStart = FALSE)` restores
  the cold start. Warm or cold, the Louis residual score reads an
  estimated additive or proportional sigma at its held value rather than
  the warm-up’s residuals.

- The imp covariance (`covMethod = "imp"`) no longer solves the model at
  the finite-difference points that move only Omega parameters: its
  importance samples are fixed in eta-space, so those points change only
  the eta prior, and each sample’s data part is reused from the
  evaluation at the estimates (`fit$env$impCovReused` counts them).

- `foceiControl(covFallback=)`, `saemControl(covFallback=)` and
  `emviControl(covFallback=)` say what each covariance method falls back
  to when it gives no usable covariance, as a named list (by default as
  before: for FOCEi `"r,s"` to `"r"` then `"s"`, `"r"` to `"s"`,
  `"analytic"` to `"r,s"`, `"r"` then `"s"`; for SAEM `"sa"`, `"fim"`
  and `"analytic"` to `"linFim"` then `"Ha"`, `"linFim"` to `"Ha"`; for
  emvi/fbvi each FOCEi chain then the variational covariance `"vi"`). A
  FOCEi list may also name `"sa"` and `"imp"`, which are computed after
  the fit when the methods before them gave no covariance.
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  falls back only as `rsControl(covFallback=)` lists (by default not at
  all, as before); the list decides only what is installed, so a
  covariance the fit already holds is reused whatever the list. A
  theta-only `"r,s"` fit now keeps its `"r"` and `"s"` covariances in
  `fit$covList`, so
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  switches to them without computing anything. A list you give replaces
  the default, so a method it does not name has no fallback. The choice
  among the R, S and sandwich covariances is now made in R
  (`.covSelectFocei()`), `fit$env$covTried` records each method tried
  and why it was not used, and a fit that falls back or gets no
  covariance says so in one warning
  (e.g. `"r,s" not usable (S not PD); installed "r"`) instead of the
  earlier separate ones.

- The FOCEi covariance step does less work (issue 1140). With
  `covFull = TRUE` (the default) one finite-difference computation over
  theta, sigma and Omega gives both shapes: the structural-theta
  covariance is its theta block, so the separate theta-only step search,
  R stencil and S legs no longer run, and both shapes use the covariance
  step sizes (`gillKcov`, `gillStepCov`, `gillFtolCov`); `rmatNorm`,
  `smatNorm` and `covGillF` now apply only to a theta-only stage that
  runs on its own (`covFull = FALSE`, mixtures, mu-referenced models, a
  generalized log-likelihood, `gillKcov = 0` or
  `covDerivMethod = "forward"`). The S matrix is read from the points
  the R stencil already evaluates; with `covFull = FALSE` this also
  holds for `smatNorm = FALSE`, whose S steps are the R stencil’s.
  `covMethod = "analytic"` runs no step search unless the analytic R is
  declined. On `theo_sd` and the warfarin model of the audit the default
  covariance takes about a quarter fewer objective evaluations (242 to
  178, 505 to 368) and 30-45% less time, and the theta-only standard
  errors move closer to the analytic ones (theo_sd 2.9% to 0.3%,
  warfarin 28% to 6%). The fit’s `env$covEvals` counts the evaluations
  of each stage. With `covFull = TRUE` the covariance columns of
  `$scaleInfo` read “Not Assessed”, since no theta-only step search
  runs.

- [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  reads what the fit’s earlier covariance steps computed for the same
  estimates and settings (the fit’s `env$covStore`: the
  finite-difference R, S and steps) and computes only what is missing,
  with the same result: after an `"r"` covariance, `"r,s"` computes only
  S, and `"r"` or `"s"` after `"r,s"` computes nothing. Every fit starts
  with an empty store.

- A
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  finite-difference covariance of the full shape (`"r,s (full)"`,
  `"r (full)"`, `"s (full)"`) can start from what the fit already holds:
  `foceiControl(covPrecursor=)` and `rsControl(covPrecursor=)` name the
  sources, `"fd"` (a full-stage R the fit computed under other settings)
  and `"analytic"` (the analytic covariance it holds), in order of
  preference. The precursor’s diagonal seeds each step search, which
  then usually takes its first step (21 instead of 25 evaluations on
  `theo_sd`, 33 instead of 39 on the warfarin model); every step still
  passes the same acceptance test. A fresh fit holds no precursor, so
  its own covariance is unchanged. `NULL` turns it off;
  `fit$env$covPrecursorUsed` and the fit print say how one served.

- With a precursor, `foceiControl(covShortcut = TRUE)` (opt-in, also in
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md))
  predicts the full R from the measured diagonal and the precursor’s
  correlations, checks it against the objective along four fixed
  directions, and when each agrees to 1% does not measure the
  off-diagonals. On `theo_sd`, `setCov(fit, "r,s (full)")` after an
  analytic fit took 95 evaluations instead of 175 (0.9 s instead of 1.3
  s), with standard errors within 0.4% of the measured ones. When a
  check disagrees the off-diagonals are measured as before, at the cost
  of the check’s evaluations (12 on the warfarin model, where one
  direction missed by 1.9%). The default `covShortcut = FALSE` always
  measures them, since four directions cannot see every pattern of wrong
  correlations.

- nlmixr2est now tells the rxode2 event bus
  ([`rxode2::rxEventListen()`](https://nlmixr2.github.io/rxode2/reference/rxEventListen.html))
  about top-level work, so loggers such as nlmixr2log can record it:
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  emits `fitComplete` (or `solveComplete` for simulations and
  predictions);
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md),
  [`addTable()`](https://nlmixr2.github.io/nlmixr2est/reference/addTable.md),
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md)
  and reading a deferred objective emit `fitUpdate`;
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  and [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) emit
  `solveComplete`. Internal refits and solves are silent. Without an
  rxode2 that has the bus nothing changes.

- [`nlmixrUpdateObject()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixrUpdateObject.md)
  now returns whether it rebound the object, and
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  and `addTable(updateObject = TRUE)` no longer error when called on an
  expression such as `fits[[1]]`.

- With an rxode2 that supports `rxControl(nonmem = TRUE)`, the
  estimation methods now honor it: `time` read in a statement that does
  not depend on a state (NONMEM’s `$PK`) is the time of the record
  ending the interval, also after it is inlined into `d/dt()` (via
  `rxS(pkTime = TRUE)`), and the fit’s tables,
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) and `vpc()`
  solve with it too
  ([\#1167](https://github.com/nlmixr2/nlmixr2est/issues/1167)). ADDL
  doses are expanded in `$dataSav`, so they still act as records there.

- `foceiControl(innerOpt = "lbfgsb3c")` runs L-BFGS-B on the per-subject
  ETA problem, using `lbfgsb3c`’s thread-safe port
  (`lbfgsb3c >= 2024-3.6`). It replaces `innerOpt = "BFGS"`, which
  silently fell back to `"n1qn1"`
  ([\#927](https://github.com/nlmixr2/nlmixr2est/issues/927),
  [\#1160](https://github.com/nlmixr2/nlmixr2est/issues/1160)). Its
  tolerances are set by the new `innerLbfgsLmm`, `innerLbfgsFactr`,
  `innerLbfgsPgtol`, `innerLbfgsAbstol` and `innerLbfgsReltol`
  arguments, separate from the outer L-BFGS-B ones; the tolerances
  default from `sigdig`. `innerOpt = "auto"` never picks it.

- `est = "lbfgsb3c"` now runs lbfgsb3c’s thread-safe L-BFGS-B directly
  from C++ on the nlm-family objective, with no R callback per
  evaluation, and `foceiControl(outerOpt = "lbfgsb3c")` uses the same
  port. Results are unchanged. The FOCEi fit now reports the L-BFGS-B
  exit message (it was empty), and `lbfgsb3cControl(trace=)` is ignored.

- `foceiControl(trustPolish = TRUE)` finishes each converged
  `innerOpt="trust"` solve with Newton steps on the ETAs, down to
  `trustFterm`. The default trust solve can stop up to
  `sqrt(trustFterm)` short of the mode, which the FOCEi `log|H|` term
  turns into objective noise that depends on the previous evaluation’s
  ETAs; on `pheno_sd` that stopped the outer search 0.03 OFV short with
  inflated full-sandwich SEs
  ([\#1152](https://github.com/nlmixr2/nlmixr2est/issues/1152)). It is
  off by default: across a 372-case FOCEi corpus it moved most fits
  toward their minimum for about 6% more time, but not every fit.

- With `foceiControl(trustPolish = TRUE)` the `"bobyqa"` outer search
  now restarts once from where it stops, for about twice the outer
  evaluations. The objective noise that remains can still shrink
  bobyqa’s trust region early: from 10 starting estimates of `pheno_sd`,
  2 fits stopped up to 0.05 OFV short, and the polished fit of the
  [\#1152](https://github.com/nlmixr2/nlmixr2est/issues/1152) model
  stopped 0.018 short once residual-error parameters kept their own
  scaling; with the restart every fit reaches the minimum.

- The table of a mixture fit now has a `mixest` column: each subject’s
  fitted mixture component (as in `$mixNum`).

- `foceiControl(priorMethod = "none")` builds no prior specification:
  the `ini({})` priors stay on the model but are not evaluated, so the
  objective is the plain likelihood. It is for callers that handled the
  priors elsewhere and only finalize through the FOCEi family’s control
  – ‘nlmixr2bayes’ finalizes a Stan posterior this way. Before this,
  finalizing such a fit built a FOCEi prior specification it never used,
  and that build refused any prior the shared kernel cannot evaluate
  ([`dbeta()`](https://rdrr.io/r/stats/Beta.html),
  [`dgamma()`](https://rdrr.io/r/stats/GammaDist.html),
  [`dlnorm()`](https://rdrr.io/r/stats/Lognormal.html),
  [`dexp()`](https://rdrr.io/r/stats/Exponential.html),
  [`dunif()`](https://rdrr.io/r/stats/Uniform.html),
  [`dweibull()`](https://rdrr.io/r/stats/Weibull.html),
  [`dlogis()`](https://rdrr.io/r/stats/Logistic.html)), failing a fit
  whose sampler had already handled those priors correctly.

### Bug fixes

- Now requires ‘rxode2’ \>= 5.1.8, which no longer parses models in
  parallel with a ‘dparser’ that is not thread-safe; this fixes the
  segfault in `rxOptExpr()` seen in the CRAN r-devel clang checks of
  7.1.0.

- ‘Matrix’ moved from Imports to Suggests; it is only used in the tests.

- The analytic FOCE outer gradient (`fast = TRUE`) now
  finite-differences a subject whose frozen-variance ETAs it cannot find
  (a failed solve, or a mode it does not reach) on its own, as FOCEi
  does a subject whose sensitivity solve fails. One such subject sent
  the whole gradient to finite differences.

- The damped-BFGS curvature of `outerOpt = "trust"` and
  `hessianMethod = "bfgs"`
  ([`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md),
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md))
  is now one C update. The two had rounded differently (bitwise apart in
  177 of 200 random updates); an `outerOpt = "trust"` fit is unchanged,
  and a `hessianMethod = "bfgs"` one may move at the last digits.

- The default FOCEi outer search (`outerOpt = "bobyqa"`) now checks that
  its normal exit is a stationary point: a central-difference gradient
  and a short downhill probe, restarting bobyqa (up to 3 times) when the
  probe lowers the objective by more than `10^(1-sigdig)`. In a narrow
  curved valley bobyqa shrank its trust region and stopped early; an
  [`ar()`](https://rdrr.io/r/stats/ar.html) fit stopped at OFV -1132.2
  with `ar1.cor` 0.44 (truth 0.70) and now reaches -1222.5 with 0.70
  ([\#1196](https://github.com/nlmixr2/nlmixr2est/issues/1196)). A
  converged fit pays `2n + 4` extra evaluations and is otherwise
  unchanged; `foceiControl(bobyqaStationary = FALSE)` skips the check.

- A Gill83 step search with a nonzero `gillFtol`/`gillFtolCov` whose
  derivative failed the error test fell back to a central-difference
  step equal to the slope (possibly negative) and a slope as the
  curvature; it now keeps the saved trial’s step and curvature, and no
  longer saves a step the search rejected for roundoff
  ([\#1194](https://github.com/nlmixr2/nlmixr2est/issues/1194)).

- A Gill83 search that finds the objective constant in a parameter now
  reports its error estimate rather than leaving it unset
  ([\#1194](https://github.com/nlmixr2/nlmixr2est/issues/1194)).

- A Gill83 step search no longer labels an accurate derivative “High
  Grad Error” when the slope is negative or the accepted interval came
  from shrinking the step; these spurious labels raised the “gradient
  problems” warning and, with a nonzero `gillFtol`, replaced a good step
  ([\#1194](https://github.com/nlmixr2/nlmixr2est/issues/1194)).

- A Gill83 step search that shrank its step into roundoff and backed off
  to the previous step now computes the forward interval from that
  step’s curvature, not from the rejected step’s
  ([\#1197](https://github.com/nlmixr2/nlmixr2est/issues/1197)).

- `foceiControl(fast = TRUE)` no longer stops on a model with an
  [`ar()`](https://rdrr.io/r/stats/ar.html) residual (“required for
  solving: rx_arEp_cp, rx_arT_cp”); the fit uses the finite-difference
  gradient instead, and `covMethod = "analytic"` falls back to the
  finite-difference covariance
  ([\#1195](https://github.com/nlmixr2/nlmixr2est/issues/1195)).

- The nlm-family covariance (`covMethod = "r"`, from
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md))
  now runs its finite-difference stencil at the ODE tolerances FOCEi’s
  covariance step uses (the fit’s times 1e-3, capped at 1e-7). At the
  fit’s own tolerance (`rtol` 1e-3 by default) the stencil differenced
  solver noise: an `nlminb` fit with `solveType = "fun"` reported a
  repaired `|r|` covariance with standard errors about 6 times too
  small.

- The importance-sampling covariance (`covMethod = "imp"`) now evaluates
  its finite differences at the same covariance probe tolerances. At the
  fit’s own tolerance an `impmap` fit on `theo_sd` reported a repaired
  `|imp|` covariance with the `tka` standard error about 3 times too
  small.

- `nlmControl(covMethod = "nlm")`, the default with
  `solveType = "hessian"` or `"grad"`, now builds its Hessian from
  central differences of the analytic gradient at the estimates, over
  [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  steps and at the covariance probe tolerances. It used
  `stats::nlm(hessian = TRUE)`’s, which differences function values over
  a step of about 10%; on `theo_sd` its standard errors were 9-15% off.
  `solveType = "fun"` still uses nlm’s own.

- `trustControl(hessianMethod = "fd")` with the default
  `covMethod = "r"` now takes its covariance from the same
  gradient-difference Hessian at the estimates. It used the last
  iteration’s Hessian, whose steps are searched afresh at every
  iteration, and on `theo_sd` reported the `add.sd` standard error 16%
  high.

- A fit with ODE tolerances below about 1e-10 now gets a covariance. The
  covariance step’s probe tolerances (the fit’s times 1e-3) were floored
  at 1e-14, where the probe solves failed: a FOCEi fit at
  `rxControl(atol = 1e-11, rtol = 1e-11)` reported no covariance (“R not
  PD; S failed”) and an `impmap` fit no standard errors. The floor is
  now 1e-12, also for the analytic covariance’s solves.

- `saemControl(nBurn = 0)` and `nEm = 0` no longer add two spurious
  iterations’ gains to the step-size schedule, which shifted every later
  gain.

- The table step of a fit (“Calculating residuals/tables”) now protects
  the state, `lhs` and covariate columns it adds to the table from R’s
  garbage collector. A collection that landed in a window of a few
  allocations dropped those columns from the table, or corrupted R’s
  heap so that R could crash later (for example with
  `malloc(): unsorted double linked list corrupted`). The window is
  small, so this was rare and intermittent.

- `est = "imp"`, `"impmap"` and `"qrpem"` fits of a mixture model with
  `auto = TRUE` (the default) now reallocate the importance samples by
  each mixture component’s own effective sample size. The reallocation
  read the per-subject effective sample sizes with the index of the
  expanded (subject x component) list, past the end of them, so the
  sample counts of every component after the first came from unrelated
  memory.

- An `mtime()` variable with a `.` in its name (such as nonmem2rx’s
  `rx.mtime.1.`) no longer fails with `SymEngine exception: Parse error`
  ([\#1189](https://github.com/nlmixr2/nlmixr2est/issues/1189)).

- The Shi (2021) finite-difference step search over a vector (the
  nlm/nlminb Hessian, the FOCEi inner eta Hessian, theta sensitivities
  and the analytic-covariance tensor) now leaves components with a ratio
  below 1 out of its harmonic mean. Such a component has no
  third-difference signal above the noise, often because it does not
  depend on the stepped parameter at all, and it pinned the ratio near
  0, so the step grew to `hMax`: on a binary `ll()` model the nlm
  Hessian was off by a factor of 58 and nlminb stopped 18 OFV points
  short. The old treatment, whose zero correction also mis-transcribed
  `lmomco::harmonic.mean()`, is available with
  `options(nlmixr2est.shi21RatioCensor = "legacy")`; `"substitute"` and
  `"lmomco"` are also accepted
  ([\#1188](https://github.com/nlmixr2/nlmixr2est/issues/1188)).

- FOCEi-family eta sensitivities (and the imp/impmap theta
  sensitivities) now chain through
  [`lag()`](https://rdrr.io/r/stats/lag.html)/[`diff()`](https://rdrr.io/r/base/diff.html)
  of a calculated variable, so a model whose random effect reaches the
  prediction only that way no longer errors with “none of the model
  predictions depend on a random effect”, and one where it also enters
  directly gets the full inner gradient. An ODE that uses such a
  variable now compiles, and [`lag()`](https://rdrr.io/r/stats/lag.html)
  of a variable inside an ODE gives a clear error. The analytic
  `fast=TRUE` gradient and analytic covariance fall back to finite
  differences for these models
  ([\#1176](https://github.com/nlmixr2/nlmixr2est/issues/1176)). This
  also holds for a lagged variable that is assigned more than once,
  which rxode2 now reads through a snapshot (rxode2#1435).

- `$etaMat` of a fit with inter-occasion variability now holds the
  occasion ETAs as the model estimated them; it held them multiplied by
  the occasion standard deviation (the scale of `$iov`).
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and fits started from `etaMat = fit` evaluated the occasion effects at
  those values: `setOfv(fit, "foce")` on an additive-error `theo_md`
  model gave 482.5 for a fit whose objective was 458.3.

- `est="nls"` fits a delay differential equation model with its `past()`
  pre-history. The nls models dropped the `past()` lines, so nls fitted
  a model with a different history: its estimates were biased, and the
  residuals it minimized did not match the fit’s own table.

- `est="nls"` started from parameters that are all zero (all-zero
  initial estimates with `nlsControl(scaleTo = 0)`) now solves the model
  for its first evaluation. It answered that evaluation from an empty
  cache, all zero residuals and Jacobian, and stopped with
  `incorrect number of dimensions`
  (`singular gradient matrix at initial parameter estimates` with
  `algorithm = "default"`).

- `est = "lbfgsb3c"` stopped early at the default `sigdig`: its `factr`
  was `10^-sigdig / eps`, which tests one step’s objective reduction, so
  a logistic Emax fit ended ~1.6 OFV short of the optimum. It is now
  `10^(-sigdig-2) / eps`, matching `foceiControl(lbfgsFactr=)`.
  `est = "optim"` with `method = "L-BFGS-B"` stopped short the same way
  and now uses the same rule.

- `lbfgsb3cControl(maxit=)` was documented but dropped, so
  `est="lbfgsb3c"` always used lbfgsb3c’s own limit of 1000 evaluations;
  it is now honored (default 10000).

- [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)
  reads an integer `covMethod` as the
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  slot it is: `1`, `2` and `3` keep `"r,s"`, `"r"` and `"s"`, where
  every non-zero integer became `"analytic"`; any other integer is an
  error.
  [`vaeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeControl.md)
  and
  [`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  now accept the same slots instead of failing.

- [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  of a
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  (and of the focei-family controls deparsed the same way) writes
  `covMethod = "sa"` or `"imp"` for a deferred covariance; it wrote
  `covMethod = ""`, so the control it rebuilt computed no covariance. A
  control whose covariance step is off is written as `covMethod = ""`
  even when its `covType` is `"analytic"`, where it was written as
  `covMethod = "analytic"`.

- [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  of an estimation control evaluates back to the identical control. A
  control with a non-default `sigdig` is written as `sigdig =` rather
  than as every tolerance derived from it (some of them rounded, such as
  `lbfgsFactr`); `print` is written for the focei family, where it was
  dropped; and saem’s integer `nBurn`/`nEm` stay integer.

- [`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md),
  [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md),
  [`npagControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npagControl.md)
  and
  [`npbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npbControl.md)
  now have an
  [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  method; a fit with one of these controls deparsed its control as
  nothing.

- `est="nls"` dropped the `past()` pre-history of a delay differential
  equation model, biasing its estimates; the history is now kept.

- `est="nls"` with `nlsControl(solveType="fun")` no longer stopped with
  “required for solving” on a model using
  [`lag()`](https://rdrr.io/r/stats/lag.html) of a calculated variable.

- A model computing `linCmt()` into a variable (`cp <- linCmt()`) rather
  than as the endpoint is now recognized as a `linCmt()` model. Under
  rxode2 5.1.8 its second-order sensitivities are incomplete, so the
  default analytic covariance, `fast=TRUE` gradients and the `ll()`
  exact-Hessian objective were wrong; these now fall back to finite
  differences, and `est="flaplace"`/`"fagq"` stop with a clear message
  ([\#1103](https://github.com/nlmixr2/nlmixr2est/issues/1103)).

- When `fast=TRUE` is turned off during setup (`linCmt()`, mixture,
  out-of-scope `ll()` and some `matExp()` models), a defaulted outer
  optimizer now also reverts to `bobyqa`; keeping `lbfgsb3c` with
  finite-difference gradients stalled well short of the optimum.

- All compiled sources, C as well as C++, are now built with
  `R_NO_REMAP` defined before any R header is included, as ‘Writing R
  Extensions’ requires, so C and C++ sources use the same remapping
  rules ([\#1154](https://github.com/nlmixr2/nlmixr2est/issues/1154)).

- The FOCEi-family objective no longer jumps where a residual variance
  crosses `sqrt(.Machine$double.eps)`: such a variance is now floored
  instead of being replaced by 1, which added about +16 per observation.
  Proportional-error fits with predictions below ~1e-3 could converge to
  a wrong optimum. The `foceiControl(fast=TRUE)` analytic outer gradient
  now applies the same floor; it had differentiated the raw variance,
  which stopped fits short. The analytic covariance
  (`covMethod="analytic"`) of an additive/proportional fit with a
  floored variance is now assembled from the floored variance too; its
  observed information was off by up to ~30%. An adaptive Gaussian
  quadrature fit whose nodes floor the variance uses the
  finite-difference covariance instead
  ([\#1132](https://github.com/nlmixr2/nlmixr2est/issues/1132)).

- A fit’s `IPRED`/`PRED` table,
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  (and so `npde`) and
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) now
  interpolate time-varying covariates with the fit’s
  `rxControl(covsInterpolation=)` and `naInterpolation=` instead of
  always using `"locf"`; a `"nocb"` fit (the default for NONMEM-imported
  models) had individual predictions that did not match its own model
  ([\#1137](https://github.com/nlmixr2/nlmixr2est/issues/1137)).

- `vpcSim(fit, events = ...)` (or any other setting the fit’s simulation
  information already holds) replaces that setting instead of failing
  with `formal argument matched by multiple actual arguments`.

- `vpcSim(fit, n = 1)` no longer fails with `object '.sim2' not found`.

- [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  (and so
  [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md))
  and [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) no longer
  fail with a syntax error for a model that uses
  [`lag()`](https://rdrr.io/r/stats/lag.html) or
  [`diff()`](https://rdrr.io/r/base/diff.html) of a calculated variable
  ([\#1173](https://github.com/nlmixr2/nlmixr2est/issues/1173)).

- The table of a fit whose `rxControl(method=)` is one of rxode2’s newer
  ODE methods (`"cvode"`, `"lsode"`, `"bdf"`, `"dop5"`, …) is calculated
  again. The post-fit solve turned the fit’s integer method code back
  into a name with a copy of only the first four methods, so any newer
  code was a `malformed factor` error; the name now comes from rxode2’s
  own table (`rxode2::odeMethodToInt(NULL)`). Fits read back from
  external programs (‘babelmixr2’ with Monolix) lost their table this
  way without an error.

- A model mixing `linCmt()` with ODEs, fitted with a method that solves
  it as ODEs (the FOCEi and nlm families), no longer renumbers its
  compartments: a numeric `cmt` in the data doses the same compartment
  as with the `linCmt()` model (depot and central first, then the ODE
  states). Every compartment shifted by one before, silently; with a
  newer rxode2 the fit instead warned that the compartments were
  renumbered when they were not.

- A `mix()` model that also uses a data covariate (for example `WT`) now
  fits with `est="saem"`, which stopped with
  `mixest is time-varying but must be constant within an individual`.
  Every other mixture-capable method fitted but silently dropped its
  table step (`$runInfo`: “error calculating tables”); that half is
  fixed in rxode2, and with an older rxode2 the table is now produced
  without the fitted component assignment, and a warning saying so.

- An `est="saem"` mixture fit whose subject IDs were not 1..N in data
  order solved its table without the fitted components (character IDs)
  or lost the table entirely (numeric IDs).

- With rxode2 after rxode2#1365, `est="vae"` again fits an omega block
  declaring a covariance of exactly `0`; it stopped with \`omega
  position list

  5.  != omegan (6)\`. That rxode2 accepts such an omega unfilled but
      still estimates the zero, so the block’s zeros are now filled
      before the call rather than only when rxode2 refused it
      ([\#1079](https://github.com/nlmixr2/nlmixr2est/issues/1079)).

- `foceiControl(fast=TRUE)` (the `foceif`/`*f` family) no longer refuses
  to fit a model whose compartment has a constant initial condition
  (`center(0) <- 0.03`), which failed with
  `The following parameter(s) are required for solving: .l`. Such an
  initial condition reaches the augmented sensitivity model as a plain
  number rather than a symbolic expression, and differentiating one
  raised an error that was then swallowed and written into the model as
  the literal symbol `.l`
  ([\#1115](https://github.com/nlmixr2/nlmixr2est/issues/1115)). A model
  whose initial condition depends on an ESTIMATED parameter is a
  separate defect and is still open on that issue.

- An omega block declaring one of its covariances at exactly `0` (for
  example `eta.ka + eta.cl + eta.v ~ c(0.1, 0.01, 0.1, 0, 0.01, 0.1)`)
  no longer aborts the fit with `theta has to have N elements`. The
  block’s cholesky factor is dense, so that `0` cannot be held; it is
  now estimated from ~0, as a `0` element of a NONMEM `$OMEGA BLOCK` is,
  and `$runInfo` names the random effects involved. The same applies to
  a correlated pair that is not adjacent in eta order (`eta.a` with
  `eta.c`, `eta.b` between them), which used to be refused as well. The
  FOCEi family, `est="vae"` and the general-likelihood inner driver all
  took the same route
  ([\#1079](https://github.com/nlmixr2/nlmixr2est/issues/1079),
  rxode2#1365). A covariance declared at `0` in a two-eta block is
  unchanged: it leaves the two etas uncorrelated, as it always has.

- `foceiControl(warm="save")` now restarts the n1qn1 inner problem from
  the curvature the subject’s previous inner solve left, as it was
  always meant to. It reconstructed that Hessian from a buffer it had
  just zeroed, so n1qn1 was handed an all-zero factorization and
  self-initialized on every inner solve – the option reused nothing
  since FOCEi was first imported
  ([\#1043](https://github.com/nlmixr2/nlmixr2est/issues/1043)). A
  single-eta model was additionally unseedable because the one-by-one
  case multiplied the factorization back out as a zero matrix. With
  `mceta` sampling the `eta=0` floor pass now gets that same seed rather
  than self-initializing, so it stays the run `mceta=0` would have made.
  The previous self-initialized behavior is available as the new
  `foceiControl(warm="none")`, and `warm="save"` reuse is reported in
  the fit’s `$nWarmSave`.

- The finite-difference Hessian of `est="nlm"` (`solveType="hessian"`),
  `est="nlminb"` and `est="trust"` no longer moves the parameters it is
  computed at. When the gradient could not be evaluated on either side
  of a parameter, that parameter was left shifted by the step in the
  vector the optimizer passed in (for `nlminb`, its current iterate),
  and the iteration history, the saved objective and `trust`’s
  quasi-Newton update recorded the shifted point in place of the one
  evaluated. The other parameters could move by rounding.

- The per-observation log-likelihoods (`$llikObs`, and `nlmixrLlikObs`
  in the merged data) of a fit with a non-normal endpoint
  ([`dnorm()`](https://rdrr.io/r/stats/Normal.html), `ll()`,
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html) and the like, with
  the default `fast=FALSE`) are now those at the reported ETAs. They
  came from the last evaluation of the finite-difference inner Hessian,
  at an ETA moved by a few steps (off by up to 0.93 per observation on
  `theo_sd`).

- Added a native analytical outer Hessian for fast Gaussian
  FOCE/FOCE+/FOCEI/AGQ fits, using the existing sensitivity pool. Fast
  `nlminb` fits used it automatically.

- The FOCEi-family outer optimizer now scales each parameter by its own
  scaling constant when a fixed theta (with `literalFix = FALSE`) or a
  regression-updated theta (`mfocei`, `ifocei` and the other
  mu-referenced variants) comes before it. Each later parameter took the
  constant of another, `foceiControl(scaleCband=)` also guarded some
  omega parameters, and `$scaleInfo` listed the constants out of place;
  it now shows `NA` for the parameters the optimizer does not move.

- The values of a `foceiControl(scaleC=)` vector longer than the
  parameters are now ignored past them (after the existing warning).
  They were written over the adaptive quadrature nodes, changing an
  `agq` objective, and a long enough vector past the end of the buffer,
  crashing the fit.

- `setOfv(fit, "laplace<n>")` and `setOfv(fit, "gauss<n>_<sd>")` on a
  saem fit whose environment holds no `adjObf` now take it from the
  fit’s control, as `setOfv(fit, "imp")` does, instead of stopping with
  `arguments imply differing number of rows`. Both now read the fit’s
  own control (`$control`); the imp objective read `$foceiControl`,
  which never holds `adjObf`.

- A failed evaluation of a subject’s inner (ETA) problem – an ODE solve
  that fails, or a prediction that is not finite – no longer leaves
  values that a later evaluation returns. The inner problem keeps its
  last evaluation and answers a repeat at the same ETAs from it; after a
  failure, a repeat at the last ETAs that succeeded returned what the
  failed evaluation had left (an objective of 0 when the failure came in
  the observations). The ETA gradient of a failed evaluation is now `NA`
  rather than the previous evaluation’s or a partly summed one, so the
  finite-difference inner Hessian of a non-normal endpoint takes its
  one-sided difference when a leg fails, and its step search rejects the
  failed probe, instead of differencing that value. The `n1qn1` inner
  optimizer is not handed a gradient at a point whose evaluation failed
  (it keeps the one it has), and every inner optimizer counts a `NaN`
  objective as a failed evaluation, as it did `NA`.

- The ETA gradient of a non-normal (log-likelihood) endpoint evaluated
  with the eta-epsilon interaction no longer adds
  `sqrt(.Machine$double.eps)` for every observation the ETA does not
  affect. `est = "vi"` and the conditional likelihood of
  [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)
  and its C interface used that gradient; a FOCEi fit of such a model
  runs without the interaction and was not affected.

- The per-observation log-likelihoods of an `agq` fit (`$llikObs`, the
  `nlmixrLlikObs` column) are now those at each subject’s ETAs. Every
  quadrature node re-evaluated the subject at another ETA, so they came
  from the last node (up to 2.5 away on `theo_sd`).

- `mfoce` and `ifoce` (and their `f` variants) now evaluate the FOCE
  objective with the residual variance of the current thetas. FOCE
  (“nonmem”) freezes the variance at each subject’s `eta = 0` prediction
  and keeps it until the thetas change, but the regression of the
  mu-referenced thetas inside an evaluation changed them without
  renewing it, so the later {re-optimize ETAs, regress} cycles used the
  variance of the thetas the evaluation started from. On `theo_sd` with
  a proportional error, a zero-iteration `mfoce` fit reported an
  objective 15.5 below the FOCE objective at its own estimates, and a
  full fit stopped at an objective 1.0 above the one it now reaches.

- `est = "vae"` with `likelihood = "foce"` and the default
  `residOptimize = "twoStage"` now estimates the residual parameters at
  the ETAs it fixed for them. That stage pins the ODE states and
  recomputes only the residual variance, but the `eta = 0` solve FOCE
  takes its variance from was written over the pinned states, so the
  population prediction stood in for every individual one: a
  proportional error came out 0.377 where FOCE+ gives 0.193 (now 0.182).

- Values the FOCEi family reads as those of the current parameters are
  now taken there, not at the last finite-difference leg that ran before
  them. The gradient of a mixture proportion (gradient-based outer
  optimizers) and the proportion’s rows of the S matrix use the
  subjects’ responsibilities, which every leg rewrites: the gradient of
  the same proportion at the same point depended on where it was
  declared in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html), and
  the S matrix entry was off by 3e-5 (relative) on a two-component
  example with overlapping components. With
  `covDerivMethod = "forward"`, each subject’s S-matrix score was
  differenced from its value at the last leg of the pooled gradient,
  which made S 100 to 1000 times too large on `theo_sd`; it now agrees
  with the central-difference S to the truncation error.

- `outerOpt = "trust"` with `outerTrustHessian = "fd"` no longer records
  its finite-difference probes in the parameter history (`$parHistData`)
  or prints them as iterations. On `theo_sd` with four parameters, 1169
  objective rows were recorded for the 167 evaluations the optimizer
  asked for. The `iter` column still counts every objective evaluation,
  so it skips the probes.

- An ETA finite-differenced through the prediction model
  (`eventSens = "fd"` or a dosing parameter) is now differenced against
  the prediction model’s own value at the ETA. The base point came from
  the sensitivity model, a solve of another ODE system, so a forward
  difference (`eventType = "forward"`) divided the difference between
  the two solves by the step: at `atol = rtol = 1e-3` a gradient of 33.8
  came out 11.6.

- `foceiControl(covMethod=)` (and the controls built on it, such as
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md)
  and
  [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md))
  is now an error for a number that is not a covariance slot (`0` to
  `3`) and for anything that is neither a method name nor a number
  (`NULL`, `NA`, `TRUE`, a vector). It was stored as given.

- `est = "foce"`, `"focep"`, `"laplace"` and `"agq"` given a
  [`foControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foControl.md)
  or
  [`foiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foiControl.md)
  now convert it; they stopped with `unused argument: 'posthoc'`. These
  four methods now convert another method’s control the way the
  mu-referenced methods do, keeping only the settings its caller
  changed, so that method’s own settings no longer replace theirs:
  `est = "agq"` given a
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md)
  ran FOCE (`nAGQ = 0`, no interaction), and `est = "laplace"` given an
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  ran a two-node quadrature.

- [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  now writes
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md),
  [`focepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/focepControl.md),
  [`foControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foControl.md),
  [`foiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foiControl.md),
  [`posthocControl()`](https://nlmixr2.github.io/nlmixr2est/reference/posthocControl.md),
  [`mfoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfoceiControl.md),
  [`ifoceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifoceiControl.md),
  [`mfoceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfoceControl.md),
  [`ifoceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifoceControl.md),
  [`mfocepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/mfocepControl.md)
  and
  [`ifocepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/ifocepControl.md)
  as the call that rebuilds them, as it already did for the other
  focei-family controls; it returned `NULL` for these.

- [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  now checks `nSaCov` as
  [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md)
  does (a whole number of at least 1) and requires a single `seed`. A
  zero, negative or missing `nSaCov` was accepted and skipped the
  covariance phase of `covMethod = "sa"`, and a vector `seed` stopped
  the fit with `'.Random.seed' has wrong length`.

- `foceiControl(gillStep=)` and `foceiControl(gillStepCovLlik=)` must
  now be at least 1, as `gillStepCov` already had to be, and all three
  must be finite (`rsControl(gillStepCov=)` too);
  `nlmixr2Gill83(gillStep=)` makes the same check. The Gill step search
  grows its step by multiplying by this factor and shrinks it by
  dividing, so a factor below 1 ran the search backwards: on
  `exp(3 * x)` at `x = 1`, `nlmixr2Gill83(gillStep = 0.1)` gave a
  derivative 1% off, against 0.01% with the default.

- The FOCEi control of a saem fit (`fit$foceiControl`, which
  `setOfv(fit, "focei")` and
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  refit with) now follows `saemControl(literalFix=)` and keeps fixed
  residual parameters in the model, as the saem fit itself did. It
  substituted fixed thetas and fixed residual parameters into the model
  even with `literalFix = FALSE`, the saem default, so those refits used
  a model the fit had not.

- [`sqrtm()`](https://nlmixr2.github.io/nlmixr2est/reference/sqrtm.md)
  of a matrix that is not finite is now an error. It returned an empty
  `0 x 0` matrix for most such matrices (a `NaN` or `Inf` off the
  diagonal), reported “imaginary” components for a `NaN` diagonal, and
  gave an infinite root for an infinite diagonal.

- `setOfv(fit, "imp")` (and `"impmap"`) on a saem fit now switches the
  fit to the importance-sampling objective. It stopped with
  `unknown error` after the objective, log-likelihood, AIC and BIC had
  already been switched, leaving the objective type and the fit header
  naming the previous one. An objective a saem fit cannot describe now
  stops before anything changes.

- The warnings of the steps that run after a fit is finalized – the
  post-fit covariance recompute of the mu-referenced (`mfocei`-style),
  imp, np and nlme families and the deferred `covMethod = "sa"`/`"imp"`
  covariance – are now kept in the fit’s `$runInfo` with the other
  warnings of the run. They were raised by
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  itself instead, and `$runInfo` did not have them.

- Refitting a fit whose fixed thetas stay in the model
  (`literalFix = FALSE`, the saem default) with `nlmixr2(fit, ...)`, and
  so `setOfv(fit, "focei")` and
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  on such a saem fit, no longer stops with
  `arguments imply differing number of rows: 0, 1`; neither does
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  or `getVarCov(force = TRUE)` after
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) or
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  on such a fit. The simulation these run first substituted the fixed
  thetas into its model and left the unsubstituted model recorded for
  the next estimation, whose parameter table then looked for fixed
  thetas that were not substituted.

- An `est="saem"` mixture fit’s Gaussian-quadrature and Laplace -2LL now
  weight each subject’s likelihood under every component by the mixture
  probabilities, integrating each component over its own random effects.
  It solved every subject under whichever component the previous solve
  left, so the value was far too high and changed between builds
  ([\#1184](https://github.com/nlmixr2/nlmixr2est/issues/1184)).

- `setOfv(fit, "foce")`, `"focei"`, `"fo"`, `"imp"` and `"impmap"` now
  calculate an objective whose row is the uncalculated (`NA`)
  placeholder a saem fit starts with, instead of switching to the `NA`
  row; `setOfv(fit, "imp")` on a saem fit no longer stops with
  `unknown error`
  ([\#1184](https://github.com/nlmixr2/nlmixr2est/issues/1184)).

- An `est="saem"` mixture fit with a separate eta in each component (for
  example `mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))`) kept its
  pooled eta in the wrong column of `$etaMat`, leaving another eta `NA`;
  its table step failed and its FOCEi objective could not be calculated
  ([\#1184](https://github.com/nlmixr2/nlmixr2est/issues/1184)).

- `shiErr` and `hessErr` must now be \> 0 in
  [`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md),
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md),
  [`nlsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlsControl.md),
  [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md)
  and
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md),
  as must `hessEps`/`hessEpsLlik` in
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  and
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md);
  0 was accepted and gave a zero finite-difference step (an all-zero
  gradient for event parameters). A hand-built nlm control with a
  non-positive value uses the default
  ([\#1174](https://github.com/nlmixr2/nlmixr2est/issues/1174)).

- `est = "nlme"` with a covariance in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) now
  reports nlme’s estimate of omega in `$omega` and in the fit’s
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html), and so
  to every step that starts from the fit
  ([`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  simulation, the `covMethod = "analytic"`, `"r,s"`, `"sa"` and `"imp"`
  recomputes, refits); it reported the initial omega. nlme now estimates
  only the covariances
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  declares (a `pdBlocked` structure): it estimated a full covariance
  matrix over every eta, with the warning
  `nlme will estimate a full omega matrix if any covariances are estimated`.
  [`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) of such a fit
  is nlme’s own, which prints no correlations for a blocked structure;
  `$omega` has them. The columns of `$eta` and `$etaMat` follow the ui’s
  eta order, not nlme’s. An omega declared as one full block is still a
  single `pdSymm`, and a diagonal one a `pdDiag`. A
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed omega element is now an
  error: nlme cannot hold it, so it estimated the element and wrote the
  estimate into a row marked fixed.

- A fit whose omega estimate is not positive definite (a variance
  collapsed to 0 or a correlation of 1, as a degenerate `saem`, `nlme`,
  `vae` or `vi` fit can end with) now reports that estimate in `$omega`
  and in its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html). Both
  held the nearest positive-definite matrix the table step needs instead
  (on a saem fit with a correlation of 1, variances of 0.21 and 0.050
  for an estimate of 0.081 and 0.019). The repair is now a warning:
  `omega not positive definite; tables use its nearest PD matrix`. A
  posthoc fit (`maxOuterIterations = 0`) whose
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) omega
  is only nearly singular, as a rounded NONMEM import can be, reports it
  corrected instead: when the modified Cholesky factorization adds no
  more than `cholAccept` to its diagonal, the fit and its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) hold
  that corrected omega, with the warning
  `omega nearly singular; corrected within cholAccept`.

- When an omega or an eta Hessian is not positive definite, the repair
  that keeps its diagonal now falls back to one that does not when it
  cannot make the matrix positive definite (a zero or negative
  diagonal). `saem` used to invert the singular omega anyway, and the
  FOCEi eta Hessian was left unrepaired. The fallback is noted in
  `$runInfo` (`omega repair changed its variances`,
  `eta Hessian repair changed its diagonal <n> times`), and the saem
  warning no longer starts with `SAEM:`.

- [`nlmixr2CreateOutputFromUi()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2CreateOutputFromUi.md)
  now keeps its contract for a method that passes its estimates in
  `$omega` and `$fullTheta` without writing them into the ui: the fit’s
  `$omega`, `$theta` and ui carry those estimates (it reported the ui’s
  initial values), and `$iniDf0` is the model passed in when it is
  called outside an
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  run (it was the original model of whichever fit ran last).

- A FOCEi-family fit with `outerOpt = "uobyqa"` or `"newuoa"` and a
  bounded theta now writes that theta’s estimate into the fit’s
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) on its
  own scale; it wrote the internal (logit or log) value, so `ini(fit)`,
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  simulation and refits used it as the estimate (a `td1` in `[0, 1]`
  held at 0.5 read 0). `$theta` was right.

- A `saem` mixture whose components use different etas
  (`mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))`) now reports them
  separately, as the other methods do, each with its own component’s
  variance. It merged them into one eta (`eta.cl`), put after the
  objective column, so `$ranef`/`$eta` showed `eta.v`‘s values as
  `eta.cl` and `NA` as `eta.v`, and the tables, the shrinkage and the
  etas handed to
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and refits used the wrong columns. A component’s own eta is now its
  posterior mean under that component (it was blended with the other
  components’ chains, which never apply it) and is 0 for subjects of the
  other components. A component without an eta of its own
  (`mix(..., p2, exp(tcl3))`) no longer stops the fit with
  `subscript out of bounds`.

- The shrinkage of an eta used by only one mixture component is now
  taken over that component’s subjects, for every estimation method. The
  other subjects’ etas are 0, and counting them reported it as heavily
  shrunk.

- A `saem` mixture whose components have etas of their own (split etas)
  no longer freezes them at 0 for most subjects. The up-front
  uninformative-eta check probed each subject under one component,
  assigned by ID in turn, so an eta used only by the other components
  was never sampled for that subject. Every subject is now probed under
  every component. Sampling them needed two changes to the default
  `mixSampleMethod = "parallel"`: a split eta’s variance is estimated
  from its own component’s chain, weighted by the responsibilities, and
  the responsibilities compare each component’s density of its own etas,
  including its normalizing constant. On the two-population test data
  (clearances 0.8 and 8, 40:20) the fit recovers 0.78 and 7.25 with
  every subject classified correctly; it reported 2.2 and 8.0 with 18 of
  the 40 high-clearance subjects in the low component once the etas were
  sampled without these changes.

- [`VarCorr()`](https://rdrr.io/pkg/nlme/man/VarCorr.html) of a fit by
  any method but `nlme` now reports the omega correlations (one column
  per eta, the lower triangle); it reported only the variances and
  standard deviations. It no longer fails for a fit with inter-occasion
  variability (`'list' object cannot be coerced to type 'double'`): the
  occasion etas get rows of their own.

- The importance-sampling (`imp`, `impmap`, `qrpem`) and nonparametric
  (`npag`, `npb`) fits now warn when an omega variance below 1e-6 is
  raised to 1e-6, the floor their omega inverse needs:
  `omega variance floored at 1e-6: eta.ka`. The floored value is what
  `$omega` and the fit’s
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) report,
  so a support dimension that collapsed, or a variance fixed below 1e-6,
  changed with no message (`npagOmega` keeps the support’s own
  covariance).

- `$eta`/`$ranef` of a mixture fit with inter-occasion variability now
  has one `mixnum` column; it had `mixnum.x` and `mixnum.y`, which
  `$etaMat` then passed on as etas.

- `$etaMat` of a `saem` fit with `saemControl(iovMethod = "twoLevel")`
  or `"collapsed"` now holds the occasion ETAs the way a FOCEi-family
  refit expands them, with unit variance; it held the occasion
  deviations themselves.
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and fits started from `etaMat = fit` evaluated the occasion effects 12
  (`"twoLevel"`) and 18 (`"collapsed"`) times too small on `theo_md`.

- `est = "nlme"` with a combined additive and proportional error now
  reports the residual parameters of nlme’s own error model. nlme’s
  residual standard deviation is `sigma` times its variance function,
  and the additive coefficient (both coefficients with
  `addProp = "combined2"`) was reported without that factor: on a
  simulated data set with additive 0.3 and proportional 0.1, the
  `combined2` parameters gave residual standard deviations near 121 for
  nlme’s 0.3 to 1. The residual parameters, and every refit that starts
  from them, now reproduce nlme’s. With `addProp = "combined2"` nlme’s
  `sigma` is now fixed at 1, as nlme recommends for `varConstProp()`
  (sigma, the additive and the proportional coefficients are not
  separately identifiable), so the additive and proportional parameters
  are nlme’s `const` and `prop` themselves.

#### Parameter scaling

- `ui$scaleCtheta` (and `ui$scaleCnls`) now give one scaling constant
  per estimated theta. For a model with random effects the values were
  followed by an `NA` for each of them, and a `foceiControl(scaleC=)`
  longer than the thetas was returned whole.

- The FOCEi family now scales each `theta` by the constant R chooses for
  it (the one `ui$scaleCtheta` shows and the nlm family uses): a
  transformed parameter’s constant inside that transform’s own band
  (21.3 for `expit(tcl, 1, 100)` at `tcl = 3`), `0.5*|est|` for a
  residual-error parameter, or the value given in
  `foceiControl(scaleC=)`. FOCEi guarded every theta’s constant to
  `scaleCband` a second time and replaced any of these outside the band
  by `|init|` (a `prop.sd` of `0.1` was scaled by `0.1`, not `0.05`),
  which also turned both zero-gradient retries with `scaleC0` into
  `|init|`. Fits with such parameters take a different path: the
  warfarin model with proportional and additive error now ends at an
  objective of 223.25 instead of 223.58.

- `foceiControl(normType = "mean")`, `"std"` and `"len"` now take the
  mean, standard deviation and length over every FOCEi parameter; they
  left out the last one (the last omega parameter), as the nlm family
  did before [\#995](https://github.com/nlmixr2/nlmixr2est/issues/995).
  FOCEi now uses the nlm family’s normalization, so initial estimates
  that are all zero run without normalization instead of with a scale of
  about `1e-8`.

- `$scaleInfo` of a FOCEi-family fit lists each parameter’s own
  first-gradient step search (“Initial Gradient” and the forward and
  central steps) when a fixed theta (`literalFix = FALSE`) or a
  regression-updated theta (`mfocei` and the other mu-referenced
  variants) comes before it. Each row showed the search of the next
  parameter the optimizer moves, and the last row none.

- `$scaleInfo` lists the covariance step’s search of each parameter
  (“Covariance Gradient” and its steps) in that parameter’s row. The
  rows were read by the index of the covariance step’s own parameters,
  so a fixed theta (`literalFix = FALSE`) before the others shifted
  every later theta’s search up one row.

- With `foceiControl(diagXform = "log")` or `"identity"` the FOCEi outer
  problem scales the first omega parameter like the other diagonals
  (`1/2`, or `1/(2|init|)`); it took the default of a linear theta,
  `1/|init|`.

- A FOCEi theta reset (`foceiControl(resetThetaP=)`,
  `resetThetaFinalP=`, and the reset after a zero gradient) now restarts
  the fit from the values it reset to, with each eta’s drift moved into
  the theta that eta belongs to. The reset took the current thetas
  through the parameter scaling a second time (with another parameter’s
  constants), moved every eta’s drift into the first theta, and a
  restart after the first evaluation went back to the initial estimates
  and the etas from before the reset, with its bounds scaled twice. A
  model whose etas drift at the initial estimates was driven to an
  objective of 4.5e231 with `resetThetaP = 0.2`; it now reaches 160.8,
  and a final reset (`resetThetaFinalP`) that stopped with “Starting
  values violate bounds” now restarts.

- A theta reset that would put a mu-referenced theta back at the bound
  an earlier reset of the same fit clamped it to is skipped, with a
  warning, and the optimization goes on. Once resets took effect, a
  theta whose optimum lies past its bound was reset there each time the
  outer optimizer probed it inward, until the fit stopped with “Maximum
  number of theta resets (10) exceeded”.

- A theta reset no longer fires when every eta whose drift triggers it
  belongs to a theta already pinned at its bound. It went ahead whenever
  another eta could take any shift, however small, so the restart’s
  first evaluation fired it again at the same point until the restart
  limit.

- When a fixed theta (`literalFix = FALSE`) or a regression-updated
  theta comes before others, each FOCEi parameter now gets its own bound
  code for the L-BFGS-B outer optimizers (`outerOpt = "lbfgsb3c"`,
  `"L-BFGS-B"`) and for the covariance step’s boundary check. A
  parameter with an upper bound took its code from the parameter after
  it, and the last one from an unrelated buffer: omega parameters lost
  their lower bound, and a theta estimated on its lower bound got a
  covariance (`"r,s (full)"`) instead of the boundary message.

- The FOCEi outer gradient searches a zero derivative again with
  `foceiControl(scaleC0=)` only for `scaleType = "nlmixr2"` (the only
  scaling that uses the constant) and only at the parameter’s starting
  value. At any other point the new constant moved the parameter under
  the outer optimizer and the search differenced about the objective of
  the old point; that happens for a repeated Gill search
  (`repeatGillMax`), on the restart after a theta reset and with a
  custom outer optimizer. When neither retry finds a slope, the
  parameter keeps its own scaling constant; it kept `1/scaleC0` (`1e-5`
  by default) for the rest of the fit, which left it all but unable to
  move.

- The covariance step of a FOCEi-family fit without outer iterations
  (`maxOuterIterations = 0`, which includes the second pass of `fo` and
  `foi`) checks the estimates against their own bounds. It took bounds
  that were never put on the optimizer’s scale back from that scale, so
  it missed an estimate on its bound (a `tcl` of 1.1 with a lower bound
  of 1.0999 was compared with 2.77) and could flag one far from it.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  (and the FOCEi-family controls built on it) now requires `scaleCmin`,
  `scaleCmax`, `scaleC` and `scaleC0` to be finite and above 0, with
  `scaleCmin < scaleCmax`. `scaleCmin = 0` let a `scaleC` of 0 through,
  which stopped the fit with `missing value where TRUE/FALSE needed`,
  and `scaleCmax = Inf` let an infinite one through.

#### Covariance

- The FOCEi covariance step no longer accepts an R or S matrix with a
  non-finite entry as positive definite (the modified Cholesky
  factorization reported one so); it is not usable, as in the nlm
  family.

- A fit’s covariance (`covMethod = "r,s"`, `"r"` and `"s"`, either
  shape) is now the one
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  computes for it. The covariance step starts every subject’s inner
  problem as a fresh setup leaves it (estimation’s warm Hessian, ETA
  nudge state and quasi-Newton memory are not carried over), draws its
  inner restart points from the estimated Omega rather than the starting
  one, and scales the S step (`smatNorm = TRUE`) by its own centre
  objective rather than the fit’s initial one;
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  installs the fit’s parameters to the last bit (`env$covHandoff`).

- The covariance step’s progress bar now always reaches 100% and ends
  its line
  ([\#1171](https://github.com/nlmixr2/nlmixr2est/issues/1171)). After
  an earlier bar had finished it stopped at a few percent, the next
  message could print on the bar’s line, and an `imp` fit’s bar was
  sometimes not shown at all.

- The analytic covariance (`covMethod = "analytic"`,
  `setCov(fit, "analytic")`) of a model with additive plus proportional
  error reported the two residual SEs under each other’s names when
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  declared the proportional one first. They are now named by parameter.

- The analytic outer gradient (`foceiControl(fast = TRUE)`) of the same
  models used each residual parameter’s derivative for the other, so the
  optimizer stepped along a wrong gradient and the fit depended on the
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) order.

- The post-fit covariance of a model with inter-occasion variability is
  now computed: the recompute of the `mfocei`-style families (and of
  imp/np with a requested covariance) and `setCov(fit, "imp")` (or a
  deferred `covMethod = "imp"`) refit without the occasion ETAs, the
  refit stopped, and no covariance was installed.

- A covariance computed after the fit is now installed only when it is
  finite, symmetric and positive definite; otherwise the fit keeps the
  covariance it had and a warning names the method and the reason. This
  covers the post-fit recompute of the `mfocei`/`ifocei`-style, imp, np
  and nlme families (whose failures were silent, and whose nested
  warnings are suppressed), the deferred `covMethod = "sa"`/`"imp"`
  (silent when it failed, silent when it fell back to another
  covariance),
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  (a covariance cached under the requested name was reinstalled even
  when not positive definite) and `getVarCov(force = TRUE)`.

- `setCov(fit, "r,s")` (and `"r"`, `"s"`, `" (full)"`) keeps the label
  its refit computed, so a corrected result reads `"|r|,s"` rather than
  `"r,s"`. A refit that falls back to another covariance (`"r"` for
  `"r,s"`, the theta-only shape for a full one, or none at all, as on a
  mu-referenced fit) is an error and leaves the covariance unchanged; it
  used to install the fallback (or no covariance) under the requested
  name. `setCov(fit, "sa")` whose nested SAEM falls back to `"linFim"`
  no longer replaces the covariance before reporting the error.

- The full finite-difference covariance (`foceiControl(covFull = TRUE)`,
  the default) is no longer installed when the full R matrix is not
  positive definite: the `"r,s (full)"` sandwich built from it still
  looked positive definite. A requested `"r,s"` uses `"s (full)"`
  instead, with a warning, as the theta-only step does
  ([\#1152](https://github.com/nlmixr2/nlmixr2est/issues/1152));
  otherwise the fit keeps the native theta-only covariance, with a
  warning. Either way the indefinite R is no longer stored as `$covR` or
  cached as `"r (full)"`. A default `focei` fit of the ODE
  one-compartment model of `theo_sd` was such a case.

- When the analytic covariance (`covMethod = "analytic"`) is not
  positive definite, the theta block the native step installed from it
  is labelled `"r (analytic)"` (it was `"r"`), and the warning no longer
  calls it a finite-difference covariance.

- The condition numbers, `$eigenCov` and `$fullCor` now describe the
  full covariance once it is installed (`covFull = TRUE`, the analytic
  covariance); `foceiCovAnalytic()` also refreshes the parameter-table
  SEs and keeps the covariance it replaced in `$covList`.

- A SAEM full covariance (theta + residual + Omega) corrected by
  [`sqrtm()`](https://nlmixr2.github.io/nlmixr2est/reference/sqrtm.md)
  keeps its `"|linFim|"` label (it was relabelled `"linFim"`), and the
  condition numbers are refreshed when it is installed.
  `saemControl(covMethod = "linFim")` now warns when the linearization
  cannot be used and the SAEM information matrix is inverted instead,
  and when no covariance can be computed at all; both were silent. That
  inverted information matrix is now labelled `"Ha"`; it had no
  `covMethod`. `covMethod = "analytic"` falling back to `"linFim"` is
  now a warning, kept in `$runInfo`, rather than a message.

- `saemControl(covMethod = "r,s")` (and `"r"`, `"s"`) computes no R or S
  matrix: it inverts the theta block of SAEM’s estimation-phase
  information `$saem$Ha`. That covariance is now installed as `"Ha"`
  (`"|Ha|"` when
  [`sqrtm()`](https://nlmixr2.github.io/nlmixr2est/reference/sqrtm.md)
  repaired the block) instead of with no label, and its rows follow the
  order the SAEM kernel lays them out in. With a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed theta, or with a theta
  without a random effect ahead of one with a random effect, the
  standard errors went to the wrong parameters
  ([\#906](https://github.com/nlmixr2/nlmixr2est/issues/906)): on
  `theo_sd` with `tcl` fixed, `tv` got the standard error of `tcl`. A
  theta without a random effect has no information of its own in that
  block, so it now gets no standard error, with a warning, instead of a
  near-zero one. The same matrix is what an unusable
  `covMethod = "linFim"` falls back to; it carries the same label there
  and no longer borrows the linearized FIM’s variance block. Every SAEM
  covariance is now checked (finite, symmetric, positive definite on its
  identified rows) before it is installed, and an integer `covMethod` is
  read as a
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  slot, so `covMethod = 0L` computes no covariance (it inverted `Ha`).

- The Omega rows of the SAEM covariances (`"sa"`, `"fim"`, `"linFim"`,
  and the linearized variance block spliced into `"sa"`/`"fim"`) now
  belong to the random effects they are named after. They were named in
  the order the etas are declared in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html), but
  SAEM orders its variance parameters by the thetas the etas belong to,
  so declaring `eta.v` before `eta.ka` reported the standard error of
  the variance of `eta.ka` as that of `eta.v`. A model with a random
  effect that is not mu-referenced (`cl <- exp(tcl) * (1 + eta.cl)`) is
  such a model whatever the declaration order, and with it a theta
  without a random effect made `"sa"`/`"fim"` fall back to `"linFim"`;
  they are now computed. When the random effects cannot be matched one
  to one to SAEM’s variance parameters, the Omega rows are left out with
  a warning; they were left out silently.

- When a SAEM `"sa"` or `"fim"` covariance falls back to `"linFim"`, the
  message says why (for example
  `the covariance is not positive definite` or
  `the information matrix is singular`).

- The per-observation log-likelihoods of an `imp`, `impmap` or `qrpem`
  fit (`$llikObs`, the `nlmixrLlikObs` column) with the default
  `covMethod = "imp"` are those at the estimates. They were those of the
  last importance sample of the last finite-difference evaluation of the
  covariance step: on `theo_sd` they differed from the same fit without
  a covariance step by up to 7.6 (`impmap`) and 8.1 (`imp`)
  log-likelihood units.

- The `imp`/`impmap`/`qrpem` covariance (`covMethod = "imp"`, the
  default) reports its Omega rows as the variances and covariances they
  are named after (`om.<eta>`, `cov.<eta>.<eta>`). They held the
  parameters the fit estimates Omega in (the entries of
  `chol(Omega^-1)`, a square-root diagonal by default) and are now
  mapped by the delta method: on `theo_sd` the `impmap` standard errors
  of the Omega variances go from 0.153, 0.240, 0.393 (`eta.ka`,
  `eta.cl`, `eta.v`) to 0.196, 0.036, 0.010, in line with the other
  methods. `$impCov`/`$impSe` hold the mapped matrix, `$impCovInternal`
  the one in the estimation parameterization and `$impCovJacobian` the
  map. The matrix is installed as `"imp"` only when it is positive
  definite: `est = "imp"` on `theo_sd` installed one with a negative
  variance for the `tka` estimate (standard error `NaN`). An information
  matrix that is not positive definite is now repaired as the FOCEi
  `"|r|"` covariance is, by `sqrtm(info %*% info)`, and installed as
  `"|imp|"` with a warning; when even that fails, a warning says why and
  no covariance is installed.

- `setCov(fit, "sa")`, `setCov(fit, "imp")`, a deferred
  `covMethod = "sa"` or `"imp"` and the default `npag`/`npb` covariance
  now compute the covariance at the fit’s estimates, as
  [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md)/[`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md)
  say. The SAEM run re-estimated every parameter during its
  `nBurn`/`nEm` warm-up and the importance-sampling run took a full EM
  step (`impCovControl(nIter = 1)`), so the covariance was that of
  nearby estimates: on `theo_sd`, `tka` 0.466 became 0.463 (SAEM, 40
  warm-up iterations) and 0.455 (three EM steps). The SAEM warm-up now
  holds every population parameter (mixture proportions excepted) and
  only equilibrates the chains; the importance-sampling iterations are
  E-steps only.

- The printed parameter table of a full-Bayes `fbvi`/`emvi` fit now
  shows the standard errors of the variational covariance (only
  `$parFixedDf` had them), its confidence interval uses the fit’s `ci`,
  and the condition numbers describe that covariance.

- The nlm-family covariance (`bobyqa`, `uobyqa`, `newuoa`, `optim`,
  `nlminb`, `nlm`, `n1qn1`, `lbfgsb3c`, `trust`, `nls` with `"LM"`) now
  repairs a Hessian that is not positive definite as the FOCEi
  covariance step repairs its R matrix, under the same labels: `"r+"`
  (the Schnabel-Eskow modified Cholesky factor, when every diagonal it
  adds is within
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)’s
  default `cholAccept`; this includes a positive-definite but nearly
  singular Hessian) or, failing that, `"|r|"` (`sqrtm(R %*% R)`), with a
  warning in `$runInfo`. `"r"` means the Hessian was factored as it is.
  It used to invert every Hessian after an unreported Schnabel-Eskow
  perturbation and label it `"r"`, which gave several parameters of the
  derivative-free fits of `theo_sd` the same standard error. A
  non-finite Hessian, or one the repairs cannot fix (including the zero
  one of a failed `trust` solve), gives `covMethod = "failed"` with a
  warning instead of a covariance. A numerically singular Hessian is
  `"r+"` when the correction is within `cholAccept`, as FOCEi’s R is,
  and never `"|r|"`.

- The Gill (1983) step-size search no longer leaves a parameter at its
  last probe when it ends without an accepted interval (`$scaleInfo`
  reports “Constant Grad”, “Odd/Linear Grad” or “Grad changes quickly”).
  That moved the outer optimizer’s own iterate on the first gradient
  (`outerOpt="nlminb"`, `"L-BFGS-B"`, `"lbfgsb3c"`), the base point of
  the covariance step, and the base point of the parameters
  [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  searched after it.

- [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  and
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  no longer modify the caller’s parameter vector in place: an error
  part-way through left it at a probe, and
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  handed the objective that same vector on every call, so a value the
  objective kept changed under it.

- The step search of
  [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md),
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  and the first
  [`nlmixr2GradFun()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2GradFun.md)
  gradient now hands the objective the caller’s names and other
  attributes; an objective that indexed by name (`x["a"]`) got `NA`.

- [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  (and so `nlmixr2Hess(...)`) now uses its `gillRtol`, `gillK`,
  `gillStep` and `gillFtol` arguments; the defaults were always used. As
  documented, `gillK = 0` now determines no step size: the search is
  skipped and the interval it would start from is reported as “Not
  Assessed”;
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  and the first
  [`nlmixr2GradFun()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2GradFun.md)
  gradient difference with that interval. `gillK = 0` used to lift the
  search’s iteration limit instead, which could leave it running
  indefinitely; with `foceiControl(gillK = 0)` the full (`covFull`)
  covariance now takes its step-doubling steps.

- `nlmixr2Gill83(which=)` that leaves out the last parameter no longer
  searches the others about an objective value that was never computed.

- `foceiControl(shi21maxOuter=)` no longer runs an unused Shi21 step
  search in the covariance step: the covariance steps come from the Gill
  search (or the fixed `hessEps` step with `gillKcov = 0`), as they
  always did, because they overwrote the Shi21 result. The search only
  cost time, and with `gillKcov = 0` its last probe became the centre of
  the R matrix. For a non-normal endpoint `gillKcovLlik = 0`, not
  `gillKcov = 0`, now selects the fixed step.

- Every stage of the FOCEi-family covariance step is now taken about the
  estimates. The last leg of the R matrix left the parameters at
  `theta0 - 2*eps` (`theta0` the first estimated parameter), the S
  matrix was centred there, its own last leg moved them again, and the
  full covariance (`covFull = TRUE`) took that as its centre. This
  changes the default (`"r,s"`) standard errors, most for the first
  estimated parameter; the sandwich SE of `tka` for `theo_sd` with a
  one-compartment model went from 0.43 to 0.15.

- A FOCEi-family fit’s per-observation log-likelihoods (`$llikObs`, the
  `nlmixrLlikObs` column) are now those of the final objective at the
  estimates. The covariance step rewrote them on every finite-difference
  leg, so with any covariance method they came from its last leg, away
  from the estimates. This affected `focei`, `laplace`, `agq` and
  population-only fits.

- The covariance of a FOCEi-family fit with a single estimated parameter
  no longer installs `1/(cholSEtol*|R|)` labelled `"r"` when the R
  matrix is not positive (`R <= 0`): it is now repaired, or not used,
  like a larger R. A requested `"s"` covariance whose S matrix cannot be
  repaired is reported as `"failed"` instead of `"s"` with no
  covariance. A numerically singular R or S (such as S from a single
  subject) is no longer “repaired” into `"|r|"` or `"|s|"`, which
  installed a covariance of rounding noise.

- The `grad()` function from
  [`nlmixr2GradFun()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2GradFun.md)
  no longer leaves the point at `x - h` when a forward difference is not
  finite and it falls back to a backward one. That point was the
  caller’s own vector, which was also the key of the cached objective
  value, so the next gradient reused the objective of the original point
  at the moved one.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  and
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)
  now check the finite-difference covariance options the same way.
  `gillStepCov` must be at least 1 in both: the Gill search grows its
  step by this factor and shrinks it by dividing, so
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)’s
  smaller values reversed the search (and 0 gave a zero step).
  `covSmall` must be one finite number in both
  ([`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)
  accepted `Inf`,
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  a vector).
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)
  takes the 0/1 flags `covGillF`, `rmatNorm` and `smatNorm` as integers
  too, like
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md).

- `getVarCov(fit, force = TRUE, ...)` given a log-likelihood option
  (`hessEpsLlik`, `gillKcovLlik`, `gillStepCovLlik`, `gillFtolCovLlik`,
  `rmatNormLlik`, `smatNormLlik`) no longer sets the option of the same
  name without `Llik` to its value as well.

- `foceiControl(covDerivMethod = "forward")` no longer fails the `"r"`
  and `"r,s"` covariances: it chooses the differences of the S matrix’s
  per-subject scores, and the R matrix keeps its central stencil. The
  documentation said it applied to the Hessian as well.

- A requested `"r,s"` (or `"s"`) full covariance (`covFull = TRUE`) is
  now computed when the theta-only step falls back to the R matrix. The
  full S was computed only for the theta-only step’s final choice, so
  the requested shape found no S and the fit kept the theta-only
  covariance without saying why; it is now checked like any full shape,
  and installed or reported.

- A FOCEi-family fit’s per-subject ODE tolerance factors (`$tolFactor`,
  which its tables solve with) are now those the estimation left. The
  covariance step changed them: `covSolveTol` and the analytic
  covariance set every subject’s factor to 1, and its finite-difference
  legs loosened them on hard solves (to 316 for every subject of a
  `theo_sd` fit with a flat parameter, whose estimation loosened none).

- Warnings about difficult ODE solves in the covariance step now say so:
  loosened tolerances and approximated sensitivities were reported as
  happening “during the optimization”. A zero in the covariance step’s
  pooled gradient (the S matrix’s fallback score) no longer reports
  “zero gradient replaced with small number”: nothing is replaced there.

- An R matrix that is zero (an objective flat in every estimated
  parameter) is no longer “corrected” as `"r+"`: the modified Cholesky
  factor has no scale to correct such a matrix within, and a
  one-parameter fit installed `1/cholSEtol` (165140) as its variance. It
  is now not usable, like any R the repairs cannot fix.

- The covariance of an `est = "nlme"` fit
  (`nlmeControl(covMethod = "nlme")`, the default) now holds nlme’s
  correlations of the fixed effects (`vcov(fit$nlme)`, nlme’s `varFix`
  as is); it was diagonal. Its standard errors are now
  [`vcov()`](https://rdrr.io/r/stats/vcov.html)’s; for an ML fit they
  are slightly smaller than the ones `summary(fit$nlme)` prints, which
  adjust the residual sd.

- The condition numbers, `$eigenCov` and `$fullCor` of a mixture fit now
  describe its covariance with the mixture proportions on the
  probability scale, the one installed as `$cov`; they were taken before
  those rows were rotated from the mlogit scale (23088 instead of 1332
  on a two-component model), or, for `saem`, before the proportions’
  block was appended (86 instead of 544 on a split-eta model).

- When a covariance replaces another after the parameter table is built
  (the full covariance with `covFull = TRUE`,
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  `foceiCovAnalytic()`, the deferred and post-fit recomputes), the
  confidence interval of a parameter with a `backTransform()` function
  is now recomputed with that function; it kept the interval of the
  previous covariance beside the new standard error. A `backTransform()`
  that names no function keeps the default back-transformation, as it
  does when the fit is built.

- The finite-difference covariance of the FOCEi family
  (`covMethod = "r,s"`, `"r"`, `"s"` and their `covFull` shapes) now
  differentiates the marginal objective the same way in every leg: each
  leg optimizes the ETAs again, starting from the ETAs the fit converged
  to. The legs used to start from wherever the previous leg had left
  them, and the full (`covFull = TRUE`) stage restarted every probe at
  ETA = 0, so the result depended on the order the legs ran in. The
  centre of the R matrix’s stencil is now evaluated the same way as the
  legs. It was the final objective, whose ETAs another procedure had
  optimized (with `covSolveTol`, at another ODE tolerance too), and that
  offset pulled every diagonal of R down: on `theo_sd` at the initial
  estimates all of them were negative. With tight covariance solves and
  inner problem (`covSolveTol = 1e-9`, `trustFterm = trustMterm = 1e-8`)
  the finite-difference R now matches the analytic observed information
  within 1% on `theo_sd`; the theta-only `"r"` standard error of `tka`
  was 0.11 there, against 0.19. At the default tolerances (ODE
  `rtol = 1e-3`) the finite-difference covariance of an ODE model like
  this one is dominated by numerical noise, before and after this
  change, so its default standard errors move by about as much as that
  noise.

- `setCov(fit, "r,s")`, `"r"`, `"s"` (and their `" (full)"` shapes) and
  `getVarCov(fit, force = TRUE)` now compute the covariance of the fit’s
  marginal likelihood, as the estimation-time covariance of the same
  name does: every finite-difference leg optimizes the ETAs again,
  starting from the fit’s, with the fit’s own `interaction`. The result
  is the covariance of a FOCEi fit with no outer iterations started from
  the fit’s ETAs; on a saem or nlme fit that likelihood is FOCEI. They
  held the ETAs fixed and used `interaction = 0` (FOCE), and on
  `theo_sd` the structural standard errors came out 2 to 25 times too
  small (`setCov(fit, "r,s")` gave `tka` 0.0076 where the analytic
  covariance gives 0.19).

- The post-fit covariance of the `mfocei`/`ifocei`-style families, and
  of nlme, imp/impmap/qrpem and np fits that request
  `covMethod = "r,s"`, `"r"` or `"s"`, now optimizes the ETAs again in
  every finite-difference leg. It held them at the fit’s ETAs, and on
  `theo_sd` the structural standard errors came out 4 to 12 times too
  small. A requested `"analytic"` covariance that is out of its scope (a
  `linCmt()` model, for example) falls back to this finite-difference
  `"r,s"`, so the fallback is the marginal covariance too; a warning
  names the covariance installed instead.

- vae, emvi and fbvi now compute their FOCEi covariance
  (`covMethod = "r,s"`, `"r"`, `"s"` or `"analytic"`, and emvi’s default
  `"vi"`) after their output step, at their estimates: the covariance of
  the marginal likelihood of their `likelihood` (FOCEI by default), with
  the ETAs optimized again, from the method’s own, in every
  finite-difference leg. It was computed in the output step with the
  encoder or variational means held fixed and `interaction = 0`, and on
  `theo_sd` the structural standard errors came out 3 to 9 times too
  small. The reported objective is unchanged (the output step’s FOCE
  objective at the method’s ETAs). `fit$foceiControl` of a vae, emvi or
  fbvi fit now carries its likelihood.

- `covMethod = "analytic"` on a saem fit, and `setCov(fit, "analytic")`
  on saem, nlme, vae, emvi and fbvi fits, now assemble the observed
  information with the `interaction` of the method’s likelihood (FOCEI
  unless its `likelihood` says otherwise). They took `interaction = 0`
  from the control of the output step that finalizes those fits, so the
  FOCE formulas were used; with a proportional residual error the
  standard errors differ (the `add.sd` standard error of a
  combined-error `theo_sd` saem fit was 46% larger).

- A FOCEi-family fit with `maxInnerIterations = 0` (for example
  `posthocControl(maxInnerIterations = 0, etaMat = ...)`, or `fo`/`foi`
  with `posthoc = FALSE`) still holds its ETAs fixed in its
  finite-difference covariance, as asked, and now warns that this
  covariance is conditional on those ETAs and that
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  computes the covariance of the marginal likelihood.

- The finite-difference covariance of the FOCEi family (and
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  `getVarCov(force = TRUE)`, the post-fit recomputes and the
  vae/emvi/fbvi covariance) now solves its probes, and the centre they
  are compared with, at tolerances derived from the fit’s: each ODE
  tolerance times 1e-3, capped at 1e-7, and the inner optimizer’s
  tolerances (`trustFterm`/`trustMterm`, n1qn1’s `epsilon`, lbfgsb3c’s
  `innerLbfgs*`) times 1e-3, capped at 1e-9 (at the default
  `sigdig = 3`: `rtol = 1e-7`, `atol = 1e-9`, inner 1e-9).
  `covSolveTol = NULL` used to leave them at the estimation’s tolerances
  (`rtol = 1e-3`, inner 1e-5), where the probes differenced numerical
  noise: on `theo_sd` the theta-only `"r"` standard error of `tka` was
  0.47 against an analytic 0.19 and is now 0.190; every structural
  standard error of the theta-only `"r"` covariance (native,
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and the `mfocei` recompute) is within 4% of the analytic one. A number
  for `covSolveTol` still sets the ODE tolerance. Estimation is
  unchanged (the objective, estimates, ETAs and tables are identical);
  the covariance step takes 2 to 3 times longer on `theo_sd` and 5 to 8
  times longer on the warfarin example model.

#### nlm family

- The gradient of the nlm-family methods (`nlm`, `nlminb`, `optim`,
  `n1qn1`, `lbfgsb3c`, `trust`, `nls`) finite-differences each subject
  with that subject’s own step where it needs one (censored
  observations, or the dosing parameters under `eventSens = "fd"`).
  Every subject used the first subject’s step, which is 0 when the first
  subject needs none: with M3/M4-censored data in which only later
  subjects are censored every gradient was NaN, `nlminb` stopped with
  `NA/NaN gradient evaluation` and `nlm` returned its initial estimates.
  The steps are also searched again once the parameter scaling is set,
  instead of being kept from the trial gradient that sets it.

- The Shi (2021) finite-difference step search no longer returns a wrong
  derivative or step after a probe whose objective is not finite. When
  the outer central probe (`x + 3h`) failed, the central difference at
  `h` was divided by the shrunken step and came out 1.5 times too large;
  when the outer forward probe (`x + 4h`) failed, the step grew 3.5
  times (into the region that failed) and the forward difference at `h`
  was divided by it; and a forward difference taken after a failed
  backward probe was returned with an earlier step. This search gives
  the finite-difference gradient columns of the nlm family and the FOCEi
  family’s finite-difference gradients and Hessians.

- The finite-difference gradient columns of the nlm family now
  difference the prediction model against its own value at the estimate.
  The base point came from the sensitivity model, a solve of a different
  ODE system, so a forward difference (the default of `n1qn1`,
  `lbfgsb3c` and `trust`) also divided the difference between the two
  solves by the step: 0.3% of the gradient on `theo_sd`.

- [`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md),
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md),
  [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md)
  and
  [`nlsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlsControl.md)
  now reject an integer `eventType`, `optimHessType` or `solveType` that
  is not one of their codes (`eventType`/`optimHessType`: 1 forward, 2
  central; `solveType`: 1 `"fun"`, 2 `"grad"`, 3 `"hessian"`, and no
  `"hessian"` for `optim`). The codes 3-6 were accepted: they left a
  finite-difference gradient column uninitialized (`eventType`), a
  Hessian at zero (`optimHessType`), or the objective undefined
  (`solveType`). A hand-built control with such a code now stops the nlm
  problem setup.

- `nlminbControl(covMethod = "nlminb")` and
  `n1qn1Control(covMethod = "n1qn1")` now use the optimizer’s own
  Hessian, as documented, instead of recomputing
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  under another label: for `nlminb` the finite-difference Hessian of the
  analytic gradient its Hessian function computes, at the final
  estimates (on `theo_sd` it matches a central difference of the
  gradient to 5e-5); for `n1qn1` the quasi-Newton matrix `H` it built
  along its path, a secant approximation (its standard errors were
  0.83-0.99 of the finite-difference ones on the test models). The label
  stays `"r (nlminb)"`/`"r (n1qn1)"`, and a matrix that is not positive
  definite is repaired with a warning as for `"r"`.
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md)’s
  default is now `"r"`, as documented; it was `"nlminb"` with
  `solveType = "hessian"` or `"grad"`, which computed the same
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)
  covariance as `"r"`, so default fits are unchanged except for the
  label (`"r"` instead of `"r (nlminb)"`).

- A covariance labelled `"r+"` (or `"|r|"`) now comes from the same
  repair of the R matrix whichever method computed it, nlm family or
  FOCEi family (see the nlm-family covariance entry under Covariance).
  The nlm family used `"r+"` for the nearest positive-definite matrix
  ([`nmNearPD()`](https://nlmixr2.github.io/nlmixr2est/reference/nmNearPD.md)),
  a repair the FOCEi family does not make; it now fails where the FOCEi
  R matrix repairs do.

- Every nlm-family control
  ([`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md),
  [`nlminbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlminbControl.md),
  [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md),
  [`bobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/bobyqaControl.md),
  [`newuoaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/newuoaControl.md),
  [`uobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/uobyqaControl.md),
  [`n1qn1Control()`](https://nlmixr2.github.io/nlmixr2est/reference/n1qn1Control.md),
  [`lbfgsb3cControl()`](https://nlmixr2.github.io/nlmixr2est/reference/lbfgsb3cControl.md),
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md))
  now accepts its documented `covMethod = ""`, which skips the
  covariance step. It stopped with `'arg' should be one of ...`, because
  [`match.arg()`](https://rdrr.io/r/base/match.arg.html) cannot match
  `""`.

- `nlmixr2Hess(par, fn, which = )` now returns the whole Hessian: a
  parameter that `which` leaves out of the step search is differenced
  with the interval the search would start from (what `gillK = 0`
  gives). Its row and column were `NA`, and when the first parameter was
  left out every diagonal was taken about `f = 0` instead of `fn(par)`
  (2.5e8 instead of 6 for a quadratic).
  [`nlmixr2Gill83()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Gill83.md)
  now reports the objective at `args` in the `f` column of every row; it
  was 0 on the rows `which` left out.

- The fit table of a model that uses
  [`lag()`](https://rdrr.io/r/stats/lag.html) (or `lead()`,
  [`diff()`](https://rdrr.io/r/base/diff.html), …) of a calculated
  variable now has the right `PRED`, `IPRED` and residuals (checked for
  `nlm` and a zero-iteration `focei` fit). The table read the prediction
  from the column after `time`, which for such a model is the lagged
  variable (it is output ahead of the prediction), and the residual
  variance from the column after that: `IPRED` was the variable itself
  (for `cp <- 0.5 * c0 + 0.5 * lag(c0)`, `IPRED` was `c0`). The table
  step now finds the prediction and its variance by name, and stops
  naming a column it cannot find.

- The nlm-family gradient (`nlm`, `nlminb`, `optim`, `n1qn1`,
  `lbfgsb3c`, `trust`, `nls`) of a model that uses
  [`lag()`](https://rdrr.io/r/stats/lag.html) or
  [`diff()`](https://rdrr.io/r/base/diff.html) of a calculated variable
  now carries the variable’s sensitivities through
  (`d(lag(v))/d(theta) = lag(d(v)/d(theta))`), including into an ODE
  that uses the variable; only an ODE with
  [`lag()`](https://rdrr.io/r/stats/lag.html) itself, or a lagged
  variable defined more than once, is finite-differenced. Such a
  variable is a bare symbol to symengine, so its analytic gradient was 0
  for every structural parameter: `nlm`, `nlminb`, `n1qn1`, `lbfgsb3c`
  and `optim` returned the initial structural estimates, and `nls` (with
  its default `solveType = "grad"`) stopped with
  `none of the predictions depend on 'THETA'`.

- The covariance of an `est = "nls"` fit is now the least-squares one,
  `sigma^2 (J'J)^-1` (what [`vcov()`](https://rdrr.io/r/stats/vcov.html)
  of the underlying `nls` or `nls.lm` fit gives). It left out the
  residual variance `sigma^2`, so every standard error was divided by
  the residual standard deviation: 0.635 instead of 6.95 for `Vm` of the
  `Puromycin` Michaelis-Menten model. The covariance is checked like the
  other nlm-family ones, and a fit with no residual degrees of freedom
  (no more observations than parameters) gets `covMethod = "failed"`
  with a warning.

- The objective of an `est = "nls"` fit with the default
  `algorithm = "LM"` is now the -2 log-likelihood at the
  maximum-likelihood residual variance, as with the other algorithms
  ([`logLik()`](https://rdrr.io/r/stats/logLik.html) of the `nls` fit).
  It took the residuals as standard normal: 249.71 instead of 216.15 for
  the one-compartment additive model of `theo_sd`.

- The warnings of an `nlminb`, `optim`, `bobyqa`, `newuoa`, `uobyqa`,
  `n1qn1`, `lbfgsb3c`, `trust` or `nls` run now reach the fit’s
  `$runInfo`, as those of `nlm` did: the optimizer’s own, `trust`’s
  unverified stationary point, and the solver reports (NaN gradients
  resolved by finite differences, NaN solves replaced by 0, loosened ODE
  tolerances). They were dropped. For packages that call
  [`.nlmFamilyFitGeneric()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmFamilyFitGeneric.md):
  `emitFitWarnings` now defaults to `TRUE` (`FALSE` drops them as
  before), and
  [`.nlmFinalizeList()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmFinalizeList.md)
  raises the covariance step’s report as a warning instead of returning
  it as `$covWarning`.

- `trustControl(covMethod = "r")`, the default, now inverts a
  finite-difference Hessian:
  [`nlmixr2Hess()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Hess.md)’s,
  or the last outer iteration’s with `hessianMethod = "fd"`. It inverted
  the last outer iteration’s Hessian, which with the default
  `hessianMethod = "sr1"` is a quasi-Newton approximation; that
  covariance is now `covMethod = "trust"` (labelled `"r (trust)"`).

- An `nlm` fit of a `matExp()` model with `indLin()` forcing now warns
  that its sensitivities use the ODE form, a work-around until the
  native matrix-exponential sensitivities of such a model match.

- `est = "nls"` declares the model covariates in its `params()`, as
  `nlm` does, so the solve’s parameter layout is fixed.

- The residual standard deviation an `est = "nls"` fit reports
  (`add.sd`, `prop.sd`, …) is now
  [`sigma()`](https://rdrr.io/r/stats/sigma.html) of the `nls` fit,
  `sqrt(RSS / (n - p))`, the residual variance its covariance uses. It
  was [`sd()`](https://rdrr.io/r/stats/sd.html) of the residuals, which
  also subtracted their mean and divided by `n - 1`. The objective stays
  [`logLik()`](https://rdrr.io/r/stats/logLik.html) of the fit, the -2
  log-likelihood at `RSS / n`.

- The internal, exported `.nlmixrNlsFun()` is removed: it solved a model
  that nothing set up any more. `est = "nls"` calls
  [`.nlmixrNlsFunValGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixrNlsFunValGrad.md),
  [`.nlmixrNlsFunVal()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixrNlsFunVal.md)
  and
  [`.nlmixrNlsFunGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixrNlsFunVal.md).

## nlmixr2est 7.1.0

CRAN release: 2026-09-20

### Breaking changes

- `saemControl(lbfgsLmm=, lbfgsFactr=, lbfgsPgtol=, lbfgsMaxIter=)` have
  been removed and now error as unused arguments. They were announced in
  7.0.2 as controlling a bounded L-BFGS-B refinement of the
  fixed-effect-only (`phi0`) parameters of a general log-likelihood
  model, but no such refinement was ever implemented: the options were
  validated and stored and then read by nothing. That `phi0` step is
  optimized by the bounded derivative-free routine (`bobyqa`, or
  [`stats::optimize`](https://rdrr.io/r/stats/optimize.html) for a
  single parameter), which honors the `ini`-block bounds and takes no
  L-BFGS-B settings. Passing any of the four never changed a fit, so
  removing them changes no result.

### Changed defaults

- `est="saem"` now uses `nu=c(4,4,4)` when `nu` is not set and a
  residual error component depends on an eta (for example
  `a <- add.sd * exp(eta.sd)` with `cp ~ add(a)` or
  `cp ~ add(a) + dnorm()`). At the default `c(2,2,2)` those chains mixed
  too slowly and the fit stopped short of the optimum; an explicit
  `saemControl(nu=)` is used as given.

- `est="saem"` now refines a population theta that carries no random
  effect with `newuoa` over all such thetas at once, under a budget of
  25 objective evaluations per iteration
  (`saemControl(nonMuThetaOpt="newuoa", nonMuThetaMaxEval=25)`), rather
  than with sweeps of golden-section coordinate descent. That refinement
  is where such a model spends most of its time – each of its
  evaluations re-solves every subject and chain – and the sweeps solved
  it far more precisely than a stochastic-approximation step that then
  moves a fraction of the way there can use. Fits of models that have a
  non-mu theta will report slightly different estimates. Measured by the
  FOCEi conditional objective at each run’s converged estimates: on the
  nimotuzumab target-mediated model 1.6x faster at an indistinguishable
  objective (143.53 vs 143.48), and on the mavoglurant PBPK model 1.9x
  faster at a clearly better one (1977.0 vs 2055.8), where the cheaper
  refinement escapes a poor additive-error basin the old default settles
  into. Pass `saemControl(nonMuThetaOpt="optimize")` for the previous
  behavior.

### New features

- `est="saem"` now records its MCMC mixing diagnostics on the fit
  instead of discarding them. saem computed an acceptance rate, used it
  for nothing and threw it away, so a chain that had stopped moving
  looked exactly like one exploring properly. One row per iteration:

  - `$mcmcAccept`, pooled acceptance per kernel (`prior`, `rw`,
    `coord`);
  - `$mcmcAcceptCol`, kernel 3’s acceptance PER SAMPLED PARAMETER.
    Kernel 3 is Metropolis-within-Gibbs – it proposes one coordinate at
    a time – so its acceptance is already a per-column quantity, and
    pooling it hides one parameter behaving differently from the rest. A
    column near 1 while the others sit near their target is a coordinate
    whose proposals the likelihood is not rejecting, whose chain is then
    exploring the prior rather than the posterior, and whose `omega`
    therefore measures the wandering;
  - `$mcmcStuck`, the fraction of SUBJECTS that accepted nothing that
    iteration. A healthy-looking pooled 0.3 is equally consistent with
    everyone at 0.3 and with half the population never moving at all;
  - `$mcmcPhiSd` and `$mcmcPhiAcf`, the pooled SD and the lag-1
    autocorrelation of each sampled parameter. An autocorrelation of 1.0
    means the chain did not move.

  Diagnostics only: they accumulate counters and read the sampled
  parameters, and change no fitted value. Asserted against pinned
  estimates.

- [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  is now an S3 generic dispatched on the covariance method, so other
  packages (for example SIR or bootstrap) can add a method with
  `setCov.<method>()`;
  [`setCovAllMethods()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovAllMethods.md)
  lists them. A method’s own options are changed with `control=`,
  holding only covariance options:
  [`rsControl()`](https://nlmixr2.github.io/nlmixr2est/reference/rsControl.md)
  for `"r,s"`/`"r"`/`"s"`,
  [`saControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saControl.md)
  for `"sa"` and
  [`impCovControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impCovControl.md)
  for `"imp"`. Each covariance records the options it was computed with
  (`fit$env$covOptions`), and
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  reuses a cached covariance only when the requested options match,
  recomputing otherwise.

- The cache key of a covariance method’s options is the new generic
  [`setCovOptions()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovOptions.md),
  so a method whose covariance depends on more than its control (for
  example SIR, seeded from another covariance on the fit) can put that
  state in the key.

- `setCov(fit) <- value` installs an already-computed covariance: a
  matrix (as `"user"`, or `setCov(fit, "name") <- matrix`), or any
  result with a
  [`setCovValue()`](https://nlmixr2.github.io/nlmixr2est/reference/setCovValue.md)
  method, which also records the options that produced it and can keep
  the result itself on the fit.

- The fit print separates the other calculated covariances with `;`,
  since `"r,s"` contains a comma.

- `est="imp"`, `"impmap"` and `"qrpem"` with `nIter=0` evaluate the fit
  at the supplied parameters: one E-step and no M-step (like NONMEM
  `EONLY=1`), with the importance-sampling objective in `$impObj`.
  `$runInfo` notes the E-step-only run and where the starting etas came
  from ([\#1091](https://github.com/nlmixr2/nlmixr2est/issues/1091),
  [\#1092](https://github.com/nlmixr2/nlmixr2est/issues/1092)).

- `setOfv(fit, "imp")` and `setOfv(fit, "impmap")` add an
  importance-sampling objective to any fit through that E-step-only run
  at the fit’s estimates.

- `est="vae"` groups near-interchangeable covariates into colinearity
  clusters, controlled by the new `vaeControl(covSelectColinearCut=)`
  (default `0.9`). A cluster never restricts what may be selected. It
  does two things: the covariate M-step keeps the previous iteration’s
  choice unless a cluster mate beats it by a full covariate’s L0 cost,
  so the selection stops chattering between columns the design cannot
  tell apart; and the mates that came within that margin are reported in
  the fit’s `$covNearTie`. Clusters are a coarsening of the
  mutual-exclusion groups, so two shapes of one covariate never cluster
  together.

- [`vaeCovariates()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeCovariates.md)
  reports the same clustering in a new `cluster` column and takes the
  threshold as `colinearCut`.

- `est="vae"` now refines covariate attribution across correlated latent
  dimensions. Each dim’s covariate search only sees the other dims
  through a frozen Gauss-Seidel offset, so it cannot notice that a
  covariate on one dim would be better explained on a correlated one. A
  new pass groups the dims by the empirical correlation of the posterior
  means, scores joint moves through an exact group-restricted GLS, and
  only writes back a move that strictly improves the group. It is gated
  on a correlated omega: with a diagonal omega the objective is
  separable and each per-dim search is already exact, so the pass
  reports the correlated dims in `$runInfo` (advising you to declare the
  omega block) instead of running. Controlled by
  `vaeControl(covSelectPhiCor=, covSelectPhiJoin=, covSelectPhiLeave=, covSelectPhiMaxDim=)`;
  the counters and the sticky pair adjacency are reported in the fit’s
  `$vae`.

- `est="saem"` now fits residual error components that are modeled
  rather than estimated directly, such as
  `a <- add.sd*exp(eta.sd); cp ~ add(a)` or
  `a <- add.sd + WT*cov.sd; cp ~ add(a)`. These endpoints are fit as the
  equivalent `cp ~ add(a) + dnorm()` log-likelihood, and `$runInfo`
  notes the promotion.

- `est="saem"` estimates every theta without an eta that informs a
  general likelihood ([`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html), `cauchy()`, the discrete and
  continuous densities, and `ll()`), including a
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda, through a temporary mu-referenced eta on the scale of its
  range: [`exp()`](https://rdrr.io/r/base/Log.html) for a positive
  parameter such as a standard deviation or degrees of freedom,
  [`expit()`](https://nlmixr2.github.io/rxode2/reference/logit.html) for
  a probability, additive when unbounded. The theta is reported as its
  back-transformed `theta + mean(eta)`, the temporary eta is removed
  from the fit, and `$runInfo` lists the thetas that received one. These
  parameters were previously left near their initial values.

- Added optional full conditional inner curvature for fast Gaussian
  FOCEI via `innerHessian="conditional"`, used by inner trust and
  n1qn1’s `warm="calc"` seed. The FOCEI marginal objective was
  unchanged.

- Added `foceiControl(detHessian="conditional")`: the objective’s
  Laplace log-determinant uses the full conditional Hessian (the
  observed information at the conditional mode) instead of FOCEI’s
  Gauss-Newton expected information. The analytic outer gradient carries
  the matching third-order term, probed the way the analytic outer
  Hessian already does (2 solves per eta); the analytic covariance and
  outer Hessian fall back to finite differences under it. On `theo_sd`
  this objective sits 0.4 above the exact (AGQ) marginal -2
  log-likelihood where FOCEI sits 1.3 below, at about 1.75x the FOCEI
  fit time
  ([\#1068](https://github.com/nlmixr2/nlmixr2est/issues/1068)).

- Evaluated the conditional inner value, gradient and full curvature
  jointly in one pooled sensitivity solve, including M2/M3/M4 censoring.

- Added `foceiControl(outerOpt="trust")`, a trust-region Newton outer
  optimizer (`RcppTrust`) driven by the analytical outer Hessian.
  `outerTrustHessian=` selects the curvature – the analytical Hessian
  under `fast=TRUE`, a damped BFGS update, or a finite difference of the
  outer gradient – with `outerTrustRinit`/`outerTrustRmax`,
  `outerTrustFterm`/`outerTrustMterm`, `outerTrustRelStep` and
  `outerTrustRestarts` controlling the region, its tolerances and the
  step handed to the Hessian. Because the solver’s own convergence test
  is satisfied by a collapsing trust region, the reported point is
  checked with its Newton decrement and the region re-entered when it is
  not stationary. Measured on one model only (`theo_sd`, a fast FOCEi
  fit of the one-compartment ODE): 116.807191 against
  `outerOpt="nlminb"`’s 116.808709, at comparable cost once the model
  cache is warm.

- Added `est="flaplace"`, `"mflaplace"`, `"iflaplace"`, `"fagq"`,
  `"mfagq"` and `"ifagq"` – the Laplace and adaptive-quadrature methods
  (plus their mu-referenced `"lin"`/`"irls"` variants) run with the full
  conditional curvature (`fast=TRUE`, `innerHessian="conditional"`,
  `detHessian="conditional"`): both the inner optimizer’s curvature and
  the objective’s Laplace log-determinant, which is what `Full` names.
  AGQ places its nodes with that same curvature, so the quadrature and
  the determinant cannot disagree. They report as
  `Full Laplace`/`Full AGQ`, and require Gaussian endpoints. The
  analytic outer gradient carries the determinant’s third-order term for
  Laplace; under AGQ it declines to the finite-difference gradient,
  which still needs the node spread’s derivative.

- Both shapes of a focei covariance are named and cached, so
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  can swap between them. `foceiControl(covFull=)` decides whether
  `fit$cov` is the structural-theta block or the full theta + residual
  sigma + Omega matrix; the full shape is now reported as
  `"r,s (full)"`, `"r (full)"`, `"s (full)"` or `"analytic (full)"`, and
  the theta-only shape keeps the unqualified name. A fit computes both,
  so the shape it does not install is kept in `fit$covList` and
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  reinstalls it directly rather than recomputing it. On the
  finite-difference path the two are different estimators – `"s"`
  inverts the theta block of the cross-product while `"s (full)"` takes
  the theta block of the full inverse, which also carries the `Omega`
  estimation uncertainty – so their standard errors differ; on the
  analytic path the assembly is always full and the theta standard
  errors agree. A default focei fit now reports `"r,s (full)"` where it
  reported `"r,s"`.

- `impmapControl(proposal=)` selects the importance-sampling proposal
  family for `est="imp"`, `"impmap"` and `"qrpem"`: `"normal"` and `"t"`
  as `df` already reached, plus `"laplace"` (a spherical multivariate
  Laplace, whose exponential tail dominates the joint target’s so the
  importance weights are bounded by construction) and `"mixture"` (a
  defensive scale mixture about the same mode, set by
  `propMixScale`/`propMixWeight`). The default `"auto"` resolves to the
  historical `df` behaviour, so existing fits are unchanged. The
  resolved family is reported in `fit$env$impProposal` and per subject
  in `fit$env$impPropInd`.

- `impmapControl(qrScramble = "owen" | "lms")` scrambles the QRPEM Sobol
  point set (`qr = TRUE`). The Cranley-Patterson shift randomizes the
  set but leaves the correlation structure between the sequence’s
  high-order dimensions intact, so it helps least on the
  many-random-effect models that need it most; a nested uniform (Owen)
  or linear matrix scramble permutes the digits and breaks it.
  Scrambling replaces the shift rather than composing with it, and its
  key is derived arithmetically from `impSeed` and the (iteration,
  subject, dimension) indices, so it draws nothing from the RNG and the
  fit stays reproducible and independent of the thread count. Defaults
  to `"none"`.

- `impmapControl(nBurn=, burnFreezeOmega=)` add burn-in EM iterations to
  the importance-sampling family (`est="imp"`, `"impmap"`, `"qrpem"`).
  They run before the `nIter` budget rather than out of it, let the
  `gamma` and `auto` controllers settle, and can hold `Omega` at its
  starting value while the structural and residual-error thetas update.
  Convergence is not tested until the whole trailing `nConvWindow` lies
  past the burn-in, so a frozen `Omega` cannot be mistaken for a settled
  one. Both default off.

- `saemControl(iovMethod = "twoLevel")` estimates inter-occasion
  variability the way the rest of `saem` estimates a variance. The
  shared pre-processing rewrite that every estimation method uses
  carries the occasion magnitude as a population parameter multiplying
  per-occasion unit-variance etas, which makes it non-mu-referenced – so
  `saem` had to estimate a *variance* through its fixed-effect-only
  path, a stochastic sampled mean over draws whose pseudo-variance is
  deliberately annealed followed by a bounded direct optimization, while
  every other variance component gets a closed-form M-step. In practice
  the estimate collapsed toward zero. `"twoLevel"` writes the occasion
  term out as a second variance component instead, following Panhard and
  Samson (2009): one zero-mean eta per occasion level entering
  additively, with the per-occasion variances constrained equal so they
  estimate the single inter-occasion variance the model declares. A
  model the newer handling does not cover (more than one occasion
  variable, a correlated occasion term, an occasion parameter that is
  not mu-referenced) falls back to the shared rewrite and says so in the
  fit’s `$runInfo`. Either way the fit presents the same: `$omega` split
  into `$id` and `$occ`, the `iov.x ~ v | occ` row restored in `$ui`,
  and an `$iov` table of the per-occasion deviations. `$cov` carries one
  row for the occasion variance, `om.iov.x`, rather than one per
  occasion level under an internal name – the per-occasion columns
  estimate a single variance, so they are contracted by averaging (the
  delta method for `Psi = mean(v_1, ..., v_K)`).

  `iovMethod = "collapsed"` is a third, opt-in setting that additionally
  uses the paper’s own sampler: one parameter per occasion carrying
  `mu + b_i + c_ik` together under a compound-symmetric prior, rather
  than sampling `b_i` and `c_ik` separately. It targets the same
  estimates – the shared mean and the compound-symmetric block are both
  imposed exactly, not by projection – and differs only in how the chain
  mixes. Note the Gaussian-quadrature objective is unreliable for it
  when the inter-occasion variance is much smaller than the
  between-subject one, because the prior is then nearly degenerate along
  `b` and an axis-aligned grid covers that badly; compare fits on the
  estimates rather than on `objf`.

  On the paper’s own design (n = 24, 1000 replicates) `"collapsed"`
  recovers the inter-occasion variances less accurately than the default
  – mean absolute relative bias 7.5% against 4.2%, and -16.1% on one
  component where the default gets -6.8% – which is why it is opt-in. It
  does run somewhat faster.

  **`"twoLevel"` is now the default, so `saem` IOV estimates change.**
  They were biased toward zero, badly. On the paper’s own simulation
  design (n = 24, inter-occasion variances of 0.0025/0.01/0.01, 1000
  replicates each) the shared rewrite recovers them with
  -94.7%/-89.0%/-43.6% relative bias – it collapses them toward zero,
  and the variance it does not capture instead inflates the residual
  error by 25%. The two-level handling gets -2.2%/-6.8%/-3.6%, less
  biased than the figures Panhard and Samson report for their own
  implementation (-8.7%/-10.9%/-5.4%), and leaves the residual error
  2.9% high. `iovMethod = "theta"` restores the old behavior.

- Inter-occasion variability can now be **correlated**.
  `iov.cl + iov.v ~ c(0.1, 0.03, 0.2) | occ` estimates the occasion
  covariance instead of erroring with “correlated inter-occasion random
  effects are not supported”.

  This adds `foceiControl(iovMethod=)`, one of `"auto"` (default),
  `"theta"` or `"omega"`:

  - `"theta"` is the long-standing expansion – one magnitude theta per
    occasion parameter, with unit-variance per-occasion etas fixed to
    it. That shape provably cannot carry a correlation between two
    occasion parameters, so it still refuses one.
  - `"omega"` fixes the magnitude theta at one and estimates the
    per-occasion eta blocks instead: occasion one *is* the block, and
    each later occasion repeats it. That is NONMEM’s
    `$OMEGA BLOCK(n) SAME`, and the correlation lives in the estimated
    block.
  - `"auto"` picks `"omega"` when the occasion block has any
    off-diagonal element and `"theta"` otherwise, per LEVEL of
    variability – a correlation on `occ` does not change how an
    unrelated diagonal `occ2` is expanded.
  - `"auto"` only reaches for `"omega"` on an estimation method that
    honours the repeated block – the FOCEi family. `saem`, the
    variational (`vae`, `fbvi`, `emvi`), nonparametric (`npag`, …) and
    importance-sampling (`imp`, `impmap`, `qrpem`) methods estimate
    omega elsewhere and still refuse a correlated occasion block, since
    they would otherwise estimate each occasion independently and report
    only the first.

  The two expansions are the same statistical model, verified exactly:
  with the occasion variance at 1 (where the two parameterizations
  coincide) they agree on the objective to machine precision, and
  evaluated at matched random effects they agree to ~2e-8 at any
  variance. They are *not* interchangeable in practice, though –
  `"theta"` presents unit-scale etas to FOCEi’s inner optimizer, which
  converges the inner problem better when the occasion variance is far
  from 1 (on `theo_sd` with a variance of 0.1, `"theta"` reaches an
  inner optimum 0.059 lower and `"omega"` stops short of it). That is
  why `"auto"` keeps `"theta"` for a diagonal block and reaches for
  `"omega"` only when a correlation makes it necessary.

  `iovXform` parameterizes the `"theta"` magnitude and is inert under
  `"omega"`, where the magnitude is fixed at one; asking for a
  non-`"sd"` value under `"omega"` now says so once.

  Analytic covariance falls back to finite differences for a repeated
  (`SAME`) omega block: its IOV special case reads the magnitude theta
  as the occasion standard deviation, which is 1 in this mode, and would
  have overwritten the estimated per-occasion variances rather than
  merely being conservative.

- `foceiControl(innerOpt=)` adds a trust-region Newton inner
  (per-subject eta) optimizer backed by the `RcppTrust` package,
  `"trust"`. Unlike `n1qn1`, which gets an approximate Hessian only once
  as a warm-start seed, the trust-region step is supplied a fresh exact
  Gauss-Newton+Omega^-1 Hessian every iteration. Each eta is scaled by
  `sqrt(diag(Omega))`, with the trust-region radius derived from the eta
  confidence region (`foceiControl(trustConf=)`, default 0.975);
  `trustRinit`/`trustRmax` override the derived radius directly.
  `est="vae"` does not use
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)’s
  inner loop and is unaffected.

- `foceiControl(innerOpt=)` gains `"auto"`, and **it is now the
  default** for every FOCEi-family method (`focei`/`foce`/`foi`/`fo`,
  and `impmap`’s MAP inner problem). It picks `"n1qn1"` for a
  generalized log-likelihood endpoint
  ([`dnorm()`](https://rdrr.io/r/stats/Normal.html), `ll()`,
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html), …) and `"trust"`
  for everything else, which is where each is faster: such an endpoint
  has no Gauss-Newton inner Hessian, so `"trust"` must finite-difference
  one (2\*neta inner solves) at every trial point where `"n1qn1"` builds
  it once as a warm-start seed. On a 1-compartment oral model (120
  subjects) as a [`dnorm()`](https://rdrr.io/r/stats/Normal.html)
  endpoint `"trust"` took 26.5s against `n1qn1`’s 16.3s, while on the
  same model with a normal endpoint it took 1.1s against 4.6s. `"trust"`
  and `"n1qn1"` remain selectable explicitly.

  This changes the exact numeric result of every FOCEi-family fit that
  does not pin `innerOpt=` explicitly (typically by a few objf units at
  most; see `inst/benchmarks/results/` for a broad benchmark against
  `n1qn1`), though usually faster and comparably accurate. Pin
  `foceiControl(innerOpt="n1qn1")` to keep exact bit-for-bit
  reproducibility with prior releases.

- New nlm-family estimation method, `est="trust"`
  ([`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)),
  a trust-region Newton optimizer for the population theta vector backed
  by the `RcppTrust` package – unrelated to
  `foceiControl(innerOpt="trust")` above, which optimizes per-subject
  eta instead. Unlike every other nlm-family method
  (`nlm`/`nlminb`/`bobyqa`/`newuoa`/`uobyqa`/`n1qn1`/
  `lbfgsb3c`/`optim`), whose optimization loop lives in R and calls back
  into C++ once per iteration, `trust`‘s entire loop runs inside a
  single C++ call – `RcppTrust` needs no R API, so there is no
  per-iteration R round-trip. It optimizes in the same scaled-parameter
  space every nlm-family method (`bobyqa` included) already uses, and
  supplies a full gradient and a full Hessian every iteration. By
  default (`trustControl(hessianMethod="fd")`) this Hessian is a fresh
  finite-difference-of-the-gradient every outer iteration (there is no
  analytic outer-theta Hessian in this package, so this costs roughly
  `ntheta` extra full population-gradient solves per outer iteration –
  the price of true Newton-trust behavior). `hessianMethod` can instead
  build the Hessian as a quasi-Newton update from consecutive outer
  iterations’ gradients (already computed regardless of `hessianMethod`,
  so these add no extra evaluations): `"bfgs"` (damped BFGS, always
  positive definite), `"sr1"` (Symmetric Rank-1, not forced positive
  definite), or `"bofill"` (Bofill’s SR1/Powell-Symmetric-Broyden blend,
  the standard Berny/transition-state-search Hessian update) – see
  [`?trustControl`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)
  for full references. `trust` is unbounded, like `n1qn1`/`nlm`.
  `trustControl(fterm=, mterm=)`, the Newton loop’s own function-value
  and predicted-decrease convergence tolerances, default to
  `10^(-sigdig-2)` – two orders tighter than every other nlm-family
  tolerance here uses, matching `foceiControl(trustFterm=, trustMterm=)`
  (the analogous tolerance for the OTHER `RcppTrust`-backed solve in
  this package, the per-subject eta problem inside FOCEi) rather than
  the plain `10^(-sigdig)`
  [`bobyqaControl()`](https://nlmixr2.github.io/nlmixr2est/reference/bobyqaControl.md)
  and
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)’s
  own `epsilon` use.

- `foceiControl(hessianMethod=)` extends the same idea to FOCEi’s INNER
  (per-subject eta) problem: for a non-normal-endpoint model (any
  distribution other than `norm`), the per-subject inner Hessian has no
  Gaussian Gauss-Newton shortcut and falls back to a finite difference
  of the gradient every `innerOpt="trust"` Newton step
  (`calcEtaHessian()`). `"fd"` (default) keeps this original finite
  difference; `"bfgs"`/`"sr1"`/ `"bofill"` build the Hessian instead as
  a quasi-Newton update from consecutive Newton steps’ already-computed
  gradients (no extra evaluations) – the same three update formulas
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)
  above uses. Since this loop runs per subject, per Newton step, per
  outer iteration, avoiding a fresh finite difference at every one
  compounds into a much larger speedup than the outer-theta case:
  `bfgs`/`sr1`/`bofill` ran roughly 2.7-19x faster than `"fd"` on this
  package’s own small benchmark (a Poisson and a general `ll()` model,
  `inst/benchmarks/benchmark-focei-hessian-method.R`). `"fd"` stays the
  default: unlike the outer-theta case, this inner Hessian’s
  log-determinant is added directly into the reported objective
  (`LikInner2()`), and on a real one-compartment PK model fit as a
  general `ll()` endpoint every quasi-Newton option converged to the
  same wrong parameter estimate with a *worse* reported objective than
  `"fd"`’s correct answer – see the Bug fixes section below. Has no
  effect on normal-endpoint models. Only meaningful with
  `innerOpt="trust"`: asking for `"bfgs"`/`"sr1"`/`"bofill"` under any
  other inner optimizer is now an error rather than a silent no-op, so a
  request that could not be honored is not lost. Since `innerOpt="auto"`
  (the default) sends exactly the non-normal-endpoint models this
  applies to to `"n1qn1"`, using it means pinning `innerOpt="trust"` as
  well.

- [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md)/[`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md)
  gain `combSens` (default `TRUE`): when
  `est="impmap"`/`"imp"`/`"qrpem"` has non-mu (structural or
  residual-error) thetas to estimate, `combSens=TRUE` carries their
  sensitivity columns on the INNER model itself instead of a second,
  dedicated model, and the E-step’s own per-sample inner solve now
  supplies the M-step’s Newton step directly (no second solve) whenever
  `sir=FALSE` (the default) – roughly halving the ODE solving the
  M-step’s theta gradient costs. Pass `combSens=FALSE` for the previous
  two-model behavior.

- A pure-linear `matExp()` model now solves natively through rxode2’s
  matrix-exponential driver (`rxControl(method="indLin")`) under SAEM
  instead of being flattened to an equivalent `d/dt()` ODE first. SAEM
  has no analytic-sensitivity consumer of the state derivatives, so
  native solving is all that changes; `focei`/`nlm`/`nls` are
  unaffected, and a model with an `indLin()` forcing term
  (e.g. Michaelis-Menten) still flattens (issue
  [\#859](https://github.com/nlmixr2/nlmixr2est/issues/859)).

- A `linCmt()` parameter driven by both an eta and a time-varying
  covariate (for example `cl <- tcl*(wt/70)^0.75*exp(eta.cl)` with `wt`
  changing over a subject’s records) now gets an exact FOCEi-family eta
  gradient. The analytic `linCmt()` sensitivity reconstructs each row’s
  carried state as if the parameter had been constant over the subject,
  so a covariate that changes it between rows silently conflated the
  interval sensitivities (objective-function and converged-eta
  differences against the equivalent ODE model). The generated inner
  model now carries the exact sensitivity across rows through rxode2’s
  `linCmtB()` carry sentinels for every eligible (parameter, eta) pair;
  models without such a pair generate identical code.
  `foceiControl(linCmtSensCarry=)` opts out (`"none"`). Data with
  steady-state (`ss > 0`) or `evid = 2` records fall back to the
  previous gradient with a note in `$runInfo`, and `"linear"` covariate
  interpolation on such a covariate is an error (a `linCmt()` model
  evaluates each interval at its row-end covariate value, so only a
  piecewise-constant interpolation is representable). The carry also
  covers the two ways an eta reaches the state through an event: a
  modeled `f()` whose `d(ln F)/d(eta)` depends on a covariate and a
  modeled `alag()` on a time-varying kernel each get a per-row jump
  contribution (`#920`‘s row-local terms are exact only while the
  parameters are constant), and every `linCmt()` parameterization
  (`trans`) is handled, with the observation-scaling term taken from
  rxode2’s own micro-constant translation. Data whose doses enter
  another compartment than the modified one, or an infusion with an
  `alag()` / covariate `f()` channel, fall back like `ss` records do. A
  generalized `ll()` endpoint (or any prediction that wraps the
  `linCmt()` value in a larger expression) is carried too: the
  concentration is read back once as `rx_lcConc_`, the carry supplies
  its eta sensitivity and symengine the outer chain rule, including any
  eta dependence the likelihood has with the concentration held fixed
  ([\#1004](https://github.com/nlmixr2/nlmixr2est/issues/1004)). The
  same carry also serves the population methods’ theta gradients
  ([\#1003](https://github.com/nlmixr2/nlmixr2est/issues/1003)): a theta
  on a covariate-driven `linCmt()` parameter gets the carried score in
  the `nlm` family and `nls` (`nlmControl(linCmtSensCarry=)` /
  `nlsControl(linCmtSensCarry=)`), with the concentration factored out
  of the wrapped log-likelihood; SAEM’s linearized FIM needs no change
  (it perturbs `phi` and re-solves values, which is exact under a
  time-varying covariate). Requires an rxode2 with the carry sentinels
  (the event channels need its `which1 = -8` pin); older versions keep
  the previous behavior. The candidate detection itself is memoized by
  the focei model digest and persisted as a sidecar in rxode2’s cache
  directory (`rxCreateCache()`), so repeated fits – and, with a
  persistent cache, fresh sessions – skip the symbolic pass. The focei
  model-cache bundle itself now stores each generated model as its
  [`rxode2::rxNorm()`](https://nlmixr2.github.io/rxode2/reference/rxNorm.html)
  text instead of a serialized model object (about 1 kb instead of 1 Mb;
  rebuilding from the text hits rxode2’s compiled-model cache); bundles
  written by an earlier version still load.

- `focei`/`foce`/`agq`/`laplace`/`nlm` now compute a `matExp()` model’s
  eta/ theta sensitivities natively via
  [`rxode2::rxSensMatExp()`](https://nlmixr2.github.io/rxode2/reference/rxSensMatExp.html),
  instead of flattening the model to an equivalent `d/dt()` ODE first
  and differentiating that. A pure-linear `matExp()` model always takes
  this path; a model with an `indLin()` forcing term
  (e.g. Michaelis-Menten) takes it under `focei` and `focep`, and falls
  back to the ODE flatten (unchanged prior behavior) under `foce`
  (non-interaction), the mu-referenced/IRLS family (`mfocei`/
  `ifocei`/`mfoce`/`ifoce`), and `nlm` – those combinations’ gradient/
  covariance machinery is not yet compatible with the native forcing
  sensitivities and is tracked separately (issue
  [\#860](https://github.com/nlmixr2/nlmixr2est/issues/860); follow-up
  work in
  [\#861](https://github.com/nlmixr2/nlmixr2est/issues/861)/#862).
  `foceiControl(fast=TRUE)` is automatically downgraded to `fast=FALSE`
  for a `matExp()` model taking the native path, since the analytic
  outer-gradient/covariance model (`foceiCovAnalytic.R`) is still
  ODE-flattened.

- A modeled `alag()` or `f()` on a `linCmt()` compartment now gets an
  exact FOCEi/FOCE eta gradient instead of a silently incomplete one.
  The structural `linCmt()` Jacobian only covers `p1`/`v1`/`ka`/…; the
  moving-boundary (dose-time) contribution of a modeled `alag()` is now
  added via rxode2’s `linCmtB(which1=-3)` (nlmixr2/rxode2#1235), and the
  bioavailability contribution via the exact `d(pred)/dF = pred/F`
  identity (issue
  [\#920](https://github.com/nlmixr2/nlmixr2est/issues/920)).

  Both corrections require every dose reaching the linear system to
  share the same `alag()`/`f()` (rxode2/rxode2#1237); a model declaring
  more than one is left as before. This cannot be checked for a regimen
  that doses an *unlagged/unscaled* compartment alongside the
  lagged/scaled one (a common design for estimating `f()` from paired
  IV+oral data) – that combination returns a biased, not obviously
  wrong, gradient. An infused dose into the lagged/scaled compartment
  also cannot be checked, and returns `NA` (rxode2/rxode2#1236).
  `foceiControl(eventSens="fd")` opts out of both.

- A prior distribution given in the `ini({})` block is no longer
  silently ignored.
  [`nlmixr2Est()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)
  now refuses any prior the estimation method cannot use before
  dispatching, so a model carrying one fails with an explanation naming
  the parameter and the `est=` instead of being fit to something other
  than what it says.

  A method declares what it supports with an attribute on itself, so it
  can opt in as it gains support:

  ``` r

  attr(nlmixr2Est.myMethod, "nlmixr2Priors") <- "general"
  ```

  The levels are `"none"` (the default when the attribute is absent),
  `"theta"` (population parameters only), `"general"` (everything the
  shared kernel supports, including a prior on an omega element under
  any convention), `"nwpri"` (NONMEM’s own `$PRIOR NWPRI` omega
  convention) and `"tnpri"` (Monolix’s/NONMEM’s own-estimation
  joint-normal convention, including a normal prior directly on an omega
  element) – see
  [`?nlmixr2Est`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)
  for what each accepts – and `"all"`. Because the check happens in the
  generic, methods registered by other packages – `babelmixr2`’s
  `nonmem`, `monolix`, `saemix` and the rest – are covered without any
  change of their own.

- `est="focei"` and every method in its family (`foce`, `focep`, `fo`,
  `foi`, the mu-referenced `mfoce*`/IRLS `ifoce*` variants, `laplace`,
  `agq` and their quadrature/`*f` fast-path siblings) now honours a
  prior on a population parameter AND on an omega element – under any of
  the kernel’s three conventions (`"general"`, NONMEM’s `"nwpri"`,
  Monolix’s/NONMEM’s-own-estimation `"tnpri"`), auto-detected from what
  the model’s own `ini({})` actually wrote – added to the objective as
  `-2*log p(theta, omega)` (nlmixr2/rxode2#1270, issue
  [\#929](https://github.com/nlmixr2/nlmixr2est/issues/929), issue
  [\#931](https://github.com/nlmixr2/nlmixr2est/issues/931)) – declared
  `nlmixr2Priors = "general"`.

  The convention is auto-detected by default
  (`foceiControl(priorMethod= "auto")`), but can be forced with
  `foceiControl(priorMethod="general"/ "nwpri"/"tnpri")`. Forcing a
  convention the model’s priors are not representable under
  (e.g. `priorMethod="tnpri"` on an `invWishart()` prior) errors before
  any estimation starts, naming the parameter and which method it needs
  instead.

  `foceiControl(fast=TRUE)`’s analytic outer gradient has a real
  `d/dtheta log p(theta)` term (a straight fold into the same
  natural-scale accumulator the outer FD substitution already uses) and
  a real `d/d(chol(Omega^-1)) log p(omega)` term (chain-ruled through
  the SAME estimation-scale derivative data – `d.omegaInv`/`tr.28` from
  the model’s `rxSymInvCholEnv` handle – FOCEi’s own, non-prior omega
  gradient already relies on), so a prior no longer downgrades it: this
  package uses symbolic/analytic derivatives throughout, not finite
  differences, wherever one is available. (A prior referencing a theta a
  mu-referenced family profiles out of the outer problem entirely is the
  one case that first term cannot attribute; that specific fit declines
  to finite differences instead of silently under-counting, detected
  once at setup, not per evaluation.) `covMethod="analytic"` is still
  downgraded to a finite-difference covariance, since the analytic
  Hessian has no prior term yet – a finite difference of the (now
  prior-inclusive) objective picks the prior term up automatically.

  Fixed along the way:
  [`.nlmixr2FitUpdateParams()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixr2FitUpdateParams.md)
  rebuilt a fit’s omega rows of `iniDf` from the raw Omega matrix
  whenever an mixed-effects model estimate was pinned back onto the
  model (piping, `.setOfvFo()`’s post-fit re-entry for
  [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md)/[`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)),
  and that rebuild had no way to carry the `prior` column lotri itself
  does not know about – a prior on an omega element silently vanished
  the first time a prior-carrying fit was re-entered, which is every
  fit’s own finalize step. `rxUiPriors(fit$ui)` now still reports it
  afterward.

- `est="imp"`, `est="impmap"` and `est="qrpem"` now honour a prior on a
  population parameter AND on an omega element, declared
  `nlmixr2Priors = "general"` individually on each of the three (issue
  [\#932](https://github.com/nlmixr2/nlmixr2est/issues/932)). Their
  shared M-step is an importance-sampling EM, not FOCEi’s outer
  optimizer, so the objective already picking up the prior (via
  [\#931](https://github.com/nlmixr2/nlmixr2est/issues/931)’s plumbing)
  was not enough on its own – the estimates it reported would otherwise
  still be the maximum-likelihood ones. Each M-step update now folds in
  the prior’s own score/curvature before taking its step:

  - the non-mu structural/residual-error Newton step, the mu-referenced
    covariate regression (`updateMuGroups()`), and the plain
    mu-intercept mean-shift each fold in an FD-Hessian one-step Newton
    correction – exact for a Gaussian prior (a quadratic log-density has
    no Taylor truncation error), a reasonable one-step approximation
    otherwise (Cauchy, `multiNormal()`).
  - the Omega EM moment-average update gets the EXACT joint posterior
    mode for a conjugate `invWishart()` term (NONMEM’s own `"nwpri"`
    convention or the textbook `"general"` one), and a one-step
    Fisher-scoring (One-Step-Late) correction, reusing the same `Abar`
    construction FOCEi’s own omega-prior gradient already computes, for
    a normal prior directly on an omega element (`"tnpri"`) or a
    `multiNormal()` block mixing omega with theta.

- A prior may now be placed directly on a single omega COVARIANCE
  (off-diagonal) element – `prior(eta.cl, eta.v) ~ dnorm(0, 0.1)` on a
  model with a correlated BSV block – a marginal, independent prior on
  that one cell, distinct from a whole-block `invWishart()`/
  `multiNormal()` prior. NONMEM has no direct mechanism for this
  specific marginal form; it fills the same ergonomic gap this package’s
  `om.<eta>` shorthand already fills for one individual variance. This
  is entirely a new capability in the shared upstream kernel
  (rxode2/lotri, see their own NEWS) – FOCEi’s
  `foceiPriorOmegaGradAdd()` and imp/impmap/qrpem’s
  `impPriorOmegaCorrect()` already operated on the full
  `gradOmega`/`Omega` matrices generically, so both pick this up with no
  nlmixr2est source changes at all, confirmed by new tests in
  `test-focei-prior.R` and `test-imp-prior.R` that pass unmodified
  against the upgraded dependencies.

- `est="saem"` gained controls for the cost of the
  `nonMuTheta="regress"` refinement, which estimates population thetas
  that carry no random effect:
  `saemControl(nonMuThetaOpt=, nonMuThetaSweeps=, nonMuThetaMaxEval=, nonMuThetaTol=, nonMuThetaEvery=)`.
  That refinement runs every iteration of the second half of the fit,
  and when the non-mu thetas are structural (they drive the ODE) each of
  its objective evaluations is a full re-solve of every subject and
  chain, so it can cost more than the rest of the algorithm put together
  – on the nimotuzumab target-mediated example and the mavoglurant PBPK
  example (both with five non-mu thetas) it is around 60% of the run
  time. `nonMuThetaOpt="newuoa"` (the new default, see **Changed
  defaults**) and `nonMuThetaOpt="nelderMead"` run one clamped
  multivariate optimization over all free `phi0` coordinates under a
  fixed evaluation budget (`nonMuThetaMaxEval`); both see the coupling
  between those coordinates, which the previous coordinate descent
  (`nonMuThetaOpt="optimize"`, still available) cannot.
  `nonMuThetaEvery` additionally runs the refinement only every k-th
  iteration.

- An estimated transform-both-sides `lambda`
  ([`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md))
  now carries a real theta-sensitivity column instead of a silent zero
  ([\#949](https://github.com/nlmixr2/nlmixr2est/issues/949)). The
  conditional depends on `lambda` through both sides of the residual
  `h(y; lambda) - h(f; lambda)`: the prediction side now comes from the
  sensitivity model (the direct partial is taken for residual-error
  thetas too, not hard-coded to zero, so `rx_pred_`’s `rxTBS()` is
  differentiated), and the DV side from a new `d(lambda)/d(theta)`
  output multiplied by the analytic `d(h(y; lambda))/d(lambda)` where
  the DV transform is applied. The censored (M2/M3/M4) score picks up
  the matching DV and `LIMIT` partials. The column agrees with central
  differences to ~1e-9 relative on Box-Cox and Yeo-Johnson fixtures
  where it was previously identically zero – the failure mode that made
  an estimated `lambda` an imp/advi M-step no-op and gave gradient-based
  callers a wrong direction.

- Dose-handling (`alag()`/`f()`/`dur()`/`rate()`) theta sensitivities
  are no longer silently zero
  ([\#946](https://github.com/nlmixr2/nlmixr2est/issues/946)). The
  theta-sensitivity model is now compiled with rxode2’s analytic event
  (“jump”) sensitivities (following the control’s `eventSens`, the same
  source the inner model uses), and its solves run under its own event
  shape (`OdeSwapEsBatch(odeSlotThetaSens)` brackets the batch; the
  shape is a process global whose installer calls into R, so it cannot
  be swapped inside the parallel region). The inner batch in the
  conditional-likelihood C API likewise installs the inner model’s
  shape, so an eta entering dose handling gets its jump too. An
  estimated `alag` theta’s derivative now agrees with central
  differences (~1e-5 relative, ODE-tolerance-limited) where it
  previously came back identically zero – the failure mode that made an
  `alag`-estimating imp/advi theta update a no-op and broke
  gradient-based samplers.

- New FOCEi conditional-likelihood C API
  ([\#937](https://github.com/nlmixr2/nlmixr2est/issues/937)): a
  plain-C, non-throwing, gradient-returning entry-point table over the
  [`foceiLikLoad()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikLoad.md)-ed
  problem, exposed to downstream packages through
  `_nlmixr2est_foceiPtrs()` /
  [`.nlmixr2estFoceiPtrs()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixr2estFoceiPtrs.md)
  with the caller side in `inst/include/nlmixr2estFoceiPtr.h` – the same
  external-pointer idiom as the likelihood-contribution registry. Seven
  entries: an ABI version, dimensions plus capability/hazard flags (so
  `focep`/`fo`/finite-difference etas/mixtures are refused at load
  rather than sampled wrongly), a return-code `setTheta`, the batched
  per-subject conditional `log p(y_i | eta_i)` with its `d/d(eta)`
  (subject-parallel, deterministic: the sticky solve-tolerance
  relaxation is reset every call so the value is a pure function of
  `(theta, eta)`), a global `Omega^-1` conditioning knob, and the
  theta-sensitivity index/score pair for `d/d(theta)` of the conditional
  at fixed eta. The eta gradient is assembled inside nlmixr2est as
  `Omega^-1 eta - fInd->lp` – the same identity the ADVI outer gradient
  uses – so no caller ever reconstructs the sign convention. Built for
  the Stan linkage in `nlmixr2/nlmixr2stan`.

- [`foceiLikLoad()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikLoad.md)
  gains three arguments for external callers
  ([\#939](https://github.com/nlmixr2/nlmixr2est/issues/939)):
  `scale="natural"` pins the parameter scaling to the identity so
  [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)’s
  `theta` is directly comparable with `ui$iniDf$est` (no more
  re-implementing
  [`nlmUnscalePar()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmUnscalePar.md)
  downstream); `thetaSens=TRUE` builds and wires the theta-sensitivity
  model (the `d(f)/d(theta)` / `d(V)/d(theta)` forward sensitivities the
  imp/advi engines use), reported on the handle as
  `thetaSens`/`thetaSensIdx`; and `est=` names the estimation method
  whose capability attributes the pre-process hooks consult, turning
  “the bounds survive preprocessing” from an accident of focei’s
  attributes into a guarantee the caller can request.

- [`nlmUnscalePar()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmUnscalePar.md)
  is now exported
  ([\#940](https://github.com/nlmixr2/nlmixr2est/issues/940)). External
  engines that drive the nlm-family objective (e.g. `babelmixr2`’s
  FME-based methods) previously had to reach it with
  `get("nlmUnscalePar", envir = asNamespace("nlmixr2est"))`.

- Requires `rxode2` (\>= 5.1.7). The compatibility layer that also let
  this package build and run against 5.1.5 has been removed, so the
  event-sensitivity shape swap and the CMT re-basing of the shared solve
  pool always go through rxode2’s C API instead of writing its
  structures by field.

- `est="npag"` / `est="npb"` now support a hand-written general
  likelihood (`ll()`) properly. A model whose `ll()` is written as the
  exact normal log-density now agrees with the equivalent `add()` model
  to the known `0.5*log(2*pi)` per observation, at every grid size.
  Requires rxode2 5.1.7 for the `safeLog=2` log-domain mode.

- `foceiControl(fast = TRUE)` now keeps the analytic outer gradient when
  a subject’s augmented sensitivity solve fails, instead of sending the
  whole gradient evaluation to finite differences. Such a subject is
  finite-differenced on its own and folded into the otherwise-analytic
  sum, covering the omega directions as well as theta and sigma. The
  per-subject machinery was present but could never apply: a failed
  solve left the subject with no observation count, and the assembly
  declined the whole evaluation before reaching the substitution.
  `fit$env$nOuterFdInd` counts the substitutions applied, so “one
  subject was finite-differenced and the rest stayed analytic” is now
  distinguishable from “the gradient declined” – the two previously
  looked identical.

- `foceiControl(fast = TRUE)` now uses the analytic outer gradient for
  general-likelihood models with **more than one endpoint**, which
  previously fell back to finite differences. It was gated off as
  unverifiable, but what did not verify was the objective below rather
  than the gradient; against central differences of the corrected
  objective it agrees to 8e-3 relative.

- `saemControl(revisitUninformativeEtas=)` (default `FALSE`) re-runs the
  uninformative-eta test at the end of burn-in and replaces the verdict
  reached at the initial estimates. The test asks whether perturbing an
  eta moves that subject’s prediction, and is otherwise only run once,
  before the fit – so the initial estimates decide, for the whole fit,
  which etas `saem` may sample. The second test reuses the fit’s own
  model evaluation, so it adds a few solves at one iteration and leaves
  the random number stream alone: where it changes no verdict the fit is
  identical. It is off by default because the two verdicts only disagree
  when `theta` moved a long way during burn-in, which usually means it
  has not settled, and the second verdict can freeze an eta for the rest
  of the fit.

- `est="saem"` now recognizes
  [`t()`](https://rdrr.io/r/base/t.html)/`cauchy()` residual-error
  endpoints as general-likelihood models, the same way a literal `ll()`
  endpoint already was, instead of erroring (`"t isn't supported yet"` /
  `"Distribution not supported"`). rxode2’s own FOCEi line generator
  already reduces these to the same shape (`rx_pred_` an explicit
  log-density, `rx_r_ ~ 0`), so `saem` now dispatches through the same
  path.

- `est="saem"` now recognizes a general-likelihood model with **any
  number of endpoints**, including a genuine **mix of `norm` and
  general-likelihood endpoints in the same fit** (e.g. one `add()`
  condition alongside a [`t()`](https://rdrr.io/r/base/t.html),
  `cauchy()`, or literal `ll()` condition), instead of silently scoring
  the whole fit as if every endpoint were normally distributed. A `norm`
  condition mixed with a general-likelihood one is transparently
  expressed as the equivalent `llikNorm()` general likelihood (the same
  normal log-density, sharing the same variance-formula machinery),
  mirroring how FOCEi already handles this mix – no
  `distribution()`-family limitation remains.

### Bug fixes

- FOCEi’s Gill gradient left the internal “this is a gradient leg” flag
  set, so every objective-only evaluation between the first gradient
  (always Gill) and the second ran as a gradient leg: the inner (eta)
  solve skipped its standardized-eta reset and mceta start search, and
  the objective skipped its ODE-tolerance retry and its `lastOfv`
  bookkeeping. An outer trial step that blew the etas up then had no way
  back, and when the optimizer never reached a second gradient the final
  re-evaluation inherited the flag too. Issue 1114 is that path:
  `scaleType = "norm"` with a between-study variance starting at
  `2.5e-6` normalizes every parameter by the range of the internal
  vector, which the omega’s `omega^(-1/4)` value of 25 dominates, so
  nlminb’s first trial step moved `slope` from 0.0035 to 12.6 (objective
  ~4e283), the etas of that step were carried into every later
  evaluation, nlminb reported “false convergence (8)”, and the fit
  returned ~2e244 with every parameter at its initial estimate and no
  diagnostic. The flag is now cleared like the other gradient branches
  do, and the final re-evaluation clears it explicitly.
  `innerOpt = "trust"` (the default since 7.1.0) recovers from such a
  start on its own, which masked the fault on the development branch;
  `innerOpt = "n1qn1"` reproduced it until this fix. The covariance step
  had the same shape: its R-matrix Hessian legs only ran as gradient
  legs when the step-size search (`gillKcov`, `shi21maxOuter`) happened
  to set the flag, and a `covMethod` without an S matrix left it set
  after the fit. The covariance step now owns the flag for its whole
  duration and restores it on every exit.

- A FOCEi fit now warns when the objective function it reports at the
  final estimates is worse than the one at the initial estimates (by
  more than 1%, or not finite): the outer optimizer failed to improve on
  the starting point, or the inner (eta) problem did not converge when
  the final estimates were re-evaluated, and the estimates are not
  reliable. Like the other FOCEi run notes the warning is collected on
  the fit’s `$runInfo`. This is the gate against a result like issue
  1114’s being returned silently again; the reprex (its data and model)
  is pinned as a regression test under both inner optimizers, next to
  the default-scaling fit.

- `est = "npag"` / `est = "npb"`: the per-observation endpoint map
  behind the residual step’s per-endpoint moments never worked. It was
  built while parsing the control list, before the first solve, when
  rxode2’s sorted event index is still empty, so every row read as a
  dose and the map came back empty without a warning; and its endpoint
  compartments were the ui’s `predDf$cmt` numbers, while the CMT
  covariate is numbered in the inner model’s basis (the user’s states
  plus the eta sensitivities, then the endpoint pseudo-compartments), so
  even a populated map matched nothing. The per-endpoint moment warm
  start, its closed-form fast path for a lone additive/proportional
  scale, and the endpoint bucketing
  ([\#856](https://github.com/nlmixr2/nlmixr2est/issues/856)) were
  therefore silently disabled for every fit. The map is now built after
  the first solve, in the inner model’s basis, and an empty map warns.
  With the residual search warm-started at the moments each cycle, two
  endpoints that are exact scaled copies of each other keep their fixed
  ratio to the optimizer’s stopping radius (they came out 2.6% apart
  before, issue 1118), and theophylline’s `add.sd` lands at the FOCEi
  value (0.784 vs 0.784).

#### Estimation

- The standalone analytic-covariance entry point no longer installs a
  covariance that is not positive definite. An outer optimizer that
  stops short of a local minimum leaves an observed information with a
  negative eigenvalue, which inverts to negative variances and `NaN`
  standard errors – and once installed as the fit’s `$cov` that is what
  every later
  [`getVarCov()`](https://rdrr.io/pkg/nlme/man/getVarCov.html) returns.
  The fit’s existing covariance is now kept and a warning says why. The
  live `covMethod="analytic"` seam,
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and the `saem` installer already guarded this; the standalone entry
  was the one that did not.

- Corrected objective scaling of the fast outer gradient.

- Corrected FOCE curvature’s row stride when solves included bookkeeping
  rows.

- Aligned FOCE+ objectives and derivatives with the live-variance ETA
  score root.

- Included M2/M3/M4 censoring in the analytical AGQ gradient and the
  FOCE/FOCE+/FOCEI/AGQ outer Hessian with `censOption="gauss"`.

- A `focei`-family fit now reports whether its inner solves actually
  converged. `fit$env$nTrustInner` breaks the `innerOpt="trust"`
  per-subject Newton solves down by outcome (`calls`, `error`,
  `notConverged`, `solverFail`, `newtonGate`, `warmRetry`,
  `radiusRetry`, `nudge`, `failed`) and `fit$env$nInnerRerank` gains
  `noGood` and `dropped`. Only the call count existed before, and only
  through an internal accessor, so a fit whose inner solves were all
  failing was indistinguishable from one where they all converged.

- The inner restart candidates are no longer chosen from without regard
  to whether the attempt that produced them succeeded. A failed
  attempt’s eta could win the marginal re-rank over a converged one –
  its Laplace `log|H|` term is measured at a point the inner objective
  never descended to – which `mceta >= 1` makes more likely, since the
  extra starting points are what produce a mixed candidate set. A failed
  attempt is now used only when no succeeded one is available.

- `mceta >= 1` no longer fails a subject whose eta=0 floor pass produced
  nothing. The “did this pass find anything” check is per-pass, but the
  trust arm and the n1qn1 restart cascade both treated it as “did this
  subject find anything” and returned a failed inner solve, discarding a
  converged candidate an earlier starting point had already produced.

- `innerOpt="trust"` re-solves in place before falling back to its
  eta-nudge restarts. When the inner Newton step still fits inside the
  current trust radius, the solve stopped on its own step-size criterion
  rather than on the model’s remaining decrease, and the cascade threw
  that point away to restart from a nudge fill. On a 300-subject fit
  swept away from the true parameters, subjects whose whole cascade is
  exhausted drop by up to half and the total number of inner solves
  drops with them; a fit where nothing trips the check is unchanged.

- A fit no longer reports the PREVIOUS fit’s censoring.
  `$censInformation` is built from a process-global flag recording which
  censoring methods (M2/M3/M4) a fit used, and that flag was cleared
  only after being read at the end of a fit – so a fit that set it
  without reaching there left it set, and the next fit in the session
  reported the leftover. An uncensored model fit right after a censored
  one said “M2, M3 and M4 censoring”. It is now also cleared when a fit
  starts.

- `est="agq"`/`"laplace"`/`"focei"` with the default `innerOpt="trust"`
  and a finite-difference outer gradient no longer stop early at a much
  worse objective. `trustFterm`/`trustMterm`, the inner per-subject
  Newton solve’s convergence tolerances, defaulted to the plain
  `10^(-sigdig)` used by the other tolerances here, but the inner solve
  is the function the outer problem differentiates: its stopping
  tolerance is the objective’s noise floor, and a finite-difference
  outer gradient cannot resolve a step below it. On an `nAGQ=2`
  `theo_sd` fit the outer search was misled to an objective of 134.46
  against 118.52, taking 6.8s against 1.5s – a noisy gradient both
  lengthens the search and ends it worse. They now default to
  `10^(-sigdig-2)`, two orders tighter, the same relationship
  `lbfgsFactr` already uses. Every fit with `innerOpt="trust"` and no
  explicit `trustFterm`/`trustMterm` changes numerically as a result;
  generalized-likelihood models are unaffected, since `innerOpt="auto"`
  sends those to `"n1qn1"`. Isolated on this package’s own 100+ model
  benchmark corpus (`inst/benchmarks/results/trust-inner-benchmark.md`),
  the tighter tolerance is a real median accuracy improvement
  (`|objf diff|` 0.0115 -\> 0.004) at a small median speed cost (1.10x
  -\> 1.07x faster than `"n1qn1"`) – not a free win on every model.

- A generalized log-likelihood model
  ([`dnorm()`](https://rdrr.io/r/stats/Normal.html), `ll()`,
  [`dpois()`](https://rdrr.io/r/stats/Poisson.html), …) fit with
  `foceiControl(innerOpt="trust")` no longer converges to badly biased
  population parameters on oral or two-compartment models. Such an
  endpoint has no Gauss-Newton inner Hessian, so the per-subject eta
  Hessian is a finite difference of the analytic eta gradient; the
  Shi (2021) step search is told that gradient’s noise floor is
  `rxControl(atolSens=)`, but the gradient comes out of a sensitivity
  solve `rtolSens` governs as well. Understating the noise inflates the
  search’s ratio test, which then shrinks the step until the difference
  is taken inside the noise, with only the absolute `shi21hMin` (1e-4)
  to stop it. `n1qn1` absorbed that – it uses this Hessian only as a
  warm-start seed and then corrects it by its own quasi-Newton updates
  as it iterates, so a noisy seed is transient – but `trust` re-derives
  it as its trust-region model Hessian at every trial point, with
  nothing to correct it, and adds its log-determinant to the reported
  objective, so the noise steered both the step and the number being
  minimized: on a 1-compartment oral model (120 subjects) fit as a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) endpoint, Vc came out
  90.6 against a plain `focei` 66.4, with eta variance shrinkage
  56/52/34% against 8/10/13% and the omegas left at their starting
  values. The step is now floored at a fraction of each eta’s own SD
  (`foceiControl(hessEtaStepMin=)`, default `0.05`), recovering Vc 65.5
  at unchanged solve tolerances; tightening `atolSens` or `rtolSens`
  instead also fixed it, at 2-4x the runtime. The floor applies to every
  inner optimizer – the step a finite difference needs is a property of
  the problem, not of who consumes the Hessian – though only `trust` was
  visibly broken without it. Normal endpoints, which use the
  Gauss-Newton inner Hessian, never reach this code.

- `foceiControl(mceta = )` is no longer discarded for a model whose etas
  are all mu-referenced. Any non-default setting was reset to `-2` on
  the grounds that “the initial etas are all exactly zero, so the search
  has nothing to explore” – true only of the first inner solve, since
  every later one starts from the previous iteration’s mode, and the
  `mceta > 0` candidates are draws from omega, which are not zero. This
  is what made `mceta = 10` return an objective bit-identical to
  `mceta = -2` on such a model. On `theo_sd`’s one-compartment model
  (every eta mu-referenced), `mceta = 5` now starts 420 of its 1008
  inner solves from a draw and reaches a different objective than
  `mceta = -2`.

- `foceiControl(mceta = n)` (`n > 0`) now actually uses the extra
  starting etas, and at fixed parameters can no longer give a worse
  objective than `mceta = 0`. The candidate set included the carried
  “last eta” – the previous outer iteration’s converged conditional mode
  – whose inner objective is essentially always the lowest, so it won
  for every subject and `mceta = n` returned an objective bit-identical
  to the keep-last behavior of `mceta = -1`/`-2`. The candidates are now
  eta=0 plus the `n-1` draws from omega.

  Because a candidate is ranked by the objective at its starting point,
  which does not order the points the inner optimization converges to, a
  subject that starts from a draw now also solves from eta=0 and keeps
  whichever converged lower – without that, a draw that merely looked
  better could converge worse (measured on a fixed-omega inverse-CDF
  model at fixed parameters: `mceta = 2` gave -2251.0 against
  `mceta = 0`’s -2302.5, and now gives -2338.8). That floor solve wraps
  the whole inner-optimizer dispatch rather than living inside one arm
  of it, so it holds for whichever inner optimizer is configured.

  The comparison is made on the objective the fit REPORTS – the marginal
  one, which carries the Laplace `log|H|` term – and not on the inner
  joint density the optimizer minimizes. The two order candidates
  differently often enough (on the model above, 23 of the 44 subjects
  that had a choice) that ranking on the inner objective alone handed
  the fit the worse candidate. Restarts are ranked only when there is
  more than one candidate, so an inner solve that never restarts pays
  nothing for it.

  Finally, `mceta = 1` means eta=0 rather than being a silent no-op, a
  non-finite eta=0 no longer pins the search, and the draws are made
  once per fit instead of at every objective evaluation, so the
  objective is the same function at every evaluation. The fit records
  which candidate each inner solve started from in `$env$nMcetaStart`,
  and how often the two orderings disagreed in `$env$nInnerRerank`.

- `focei` now checks rxode2’s per-subject event counts before it sizes
  the per-subject blocks it strides with them (`gVid`, `ga`/`gc`, `gB`,
  `gcH*`, `llikObsFull`). When rxode2 and nlmixr2est are built against
  different solve layouts those counts are read from the wrong bytes,
  and the setup sized megabytes of storage from garbage – reported as
  “dataset too large”, as an `R_Calloc` failure, or as a segfault,
  depending on what the mis-read bytes held. A negative count, or a dose
  or `evid=2` count larger than the subject’s own record count, now
  stops the fit with that as the reason instead
  ([\#1039](https://github.com/nlmixr2/nlmixr2est/issues/1039)).

- Re-fitting a completed importance-sampling fit from the fit object –
  `nlmixr2(fit, est = "imp" | "impmap" | "qrpem")` – failed outright
  with `unused argument: 'impMuThetaIdx', ...`. The control is
  re-validated by `do.call(impmapControl, ctl)`, which forwards anything
  it does not recognise to
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md),
  and the four per-model M-step index maps stamped on a fit’s runtime
  control are arguments of neither. They are now carried through the
  round-trip.

  With that fixed, `est` also now wins over any field another method’s
  `est` stamped on its control. `est="imp"` stamps `mapIter = 0` (never
  re-center) and `est="qrpem"` stamps `qr = TRUE, sir = TRUE`, so a
  re-fit would otherwise have run a different algorithm than the one
  asked for – re-fitting an `imp` fit as `"qrpem"` drew plain
  Monte-Carlo samples and still reported QRPEM, and a `qrpem` fit re-fit
  as `"imp"` kept quasi-random sampling on. Values the user wrote
  themselves are untouched: the rule is keyed on the `est` field a
  completed fit carries, not on the value.

- `impmapControl(mapIter=)` was accepted and then ignored: the kernel
  re-centered the importance-sampling proposal at each subject’s MAP
  mode on every EM iteration regardless of the value. It now sets the
  MAP-assist period – `1` (the default, and the previous behavior)
  re-centers every iteration, `k > 1` every `k`th, and `0` not at all
  after the startup MAP pass. Affects `est="impmap"` and `est="qrpem"`;
  `est="imp"` never re-centers and is unchanged.

- With two or more occasion parameters on one level, `fit$iov$<level>`
  had `NA` for every occasion (and the fit warned “NAs introduced by
  coercion”). The occasion number was parsed out of the eta names by
  stripping the *last* occasion parameter’s `rx.<name>.` prefix from a
  column built out of the *first* one’s names, so nothing matched. This
  affected the existing IOV expansion too, not just the new one.

- Two occasion parameters whose names share a prefix (`iov.v` and
  `iov.v2`) had their per-occasion columns mixed together in
  `fit$iov$<level>` and `fit$shrink`, again leaving every occasion `NA`.
  The columns are named `rx.<param>.<occ>` and were selected by
  substring, so `iov.v` also matched `rx.iov.v2.1`. Also present on the
  existing IOV expansion.

- `saem`’s Gaussian-quadrature objective no longer silently attempts a
  grid it cannot finish. The grid is `nnodesGq^nphi1` whole-population
  solves and `nphi1` grows by one per occasion level for every IOV
  parameter, so three occasion parameters over two occasions already
  asks for `3^9 = 19683` solves and four over three asks for `3^16`,
  which is 43 million. The node count is now stepped down until the grid
  fits a budget (`getOption("nlmixr2.saemGqMaxNodes", 50000)`), and the
  fit says which count it used in `$runInfo`; one node is the Laplace
  approximation, which the progress message already names.

- `saem` now gives the same answer every time for a model whose residual
  error needs the internal optimizer – anything richer than a pure
  `add()` or pure `prop()` endpoint, so `combined1()`/`combined2()`,
  `pow()`, and the transform-both-sides variants. Repeating one fit in a
  session, same data and same `seed`, could return a different residual
  estimate each time (measured: `add.sd` 0.0859, 0.0877, then 0.1807 for
  three identical calls). The residual step caches the transformed
  predictions and observations it scores, and the cache was keyed on the
  ADDRESS of the buffers holding them. Those buffers are rebuilt every
  M-step, so the allocator routinely handed back the same address with
  different contents and the cache reported itself still valid – the
  optimizer then scored later iterations against the FIRST iteration’s
  predictions, which still carry all of the between-subject variability
  as error. The residual therefore stayed near its starting value and
  the variance components shrank to compensate. The cache is now
  invalidated whenever the data behind it is rewritten.

- `saem` with IOV and a general log-likelihood (`ll()`) endpoint no
  longer returns an astronomically large objective function
  ([\#1000](https://github.com/nlmixr2/nlmixr2est/issues/1000)). Past
  half the iterations, `saem` refines its non-mu-referenced (`phi0`)
  parameters with a bounded optimizer while holding the ODE states
  fixed, on the grounds that a general-likelihood `phi0` parameter is a
  likelihood standard deviation the solve never sees. The IOV magnitude
  is a `phi0` parameter that does drive the structural model, so with
  the states held fixed the objective was exactly constant in it and the
  optimizer ran to its upper bound: the IOV magnitude grew geometrically
  (past `1e17`), and the reported objective followed. Whether the states
  can be held fixed is now measured rather than assumed, and a `phi0`
  parameter that drives the solve is refined inside a local trust
  region. A failed solve reaching the Gaussian-quadrature objective is
  also scored as a bad solve rather than as an extremely good
  log-density.

- A second `focei` fit of a model whose dosing depends on an eta
  (`f(depot) <- exp(eta.f)`, `alag()`, `dur()`, `rate()`) no longer
  silently returns the wrong answer. The compiled model bundle is cached
  as model TEXT and rehydrated with
  [`rxode2()`](https://nlmixr2.github.io/rxode2/reference/rxode2.html),
  but the event-sensitivity mode was not stored with it – so the FIRST
  fit of a model in a session built its sensitivity models with
  `eventSens = "jump"` (rxode2’s analytic dosing-parameter
  sensitivities) while every LATER fit rebuilt them without it. Nothing
  errored: the dose-parameter sensitivity was simply zero, so those etas
  never left their initial values and the objective, the etas and the
  analytic gradient were all wrong (`etaF` pinned at 0; the analytic
  outer gradient exactly 0 in the `f`/`alag` directions). The mode is
  now recorded when the model is built and replayed when the bundle is
  rehydrated, and the cache key carries a format marker so entries
  written before it are not reused.

- Fitting the same data twice in one session gives the same answer again
  ([\#1020](https://github.com/nlmixr2/nlmixr2est/issues/1020)). On a
  machine with at least twice as many threads as the problem has
  subjects, the objective function and the estimates differed between
  two identical `nlmixr2(..., est = "focei")` calls, and the optimizer
  frequently stopped at (or beside) the initial estimates. The cause is
  in rxode2, where two bugs met on the path FOCEi takes: `sortIds()`
  ordered subjects by their *measured* solve time, so the order was a
  function of wall-clock timing, and several per-individual drivers read
  `ind_solve()`’s subject id as a position in the reordered `rx->ordId`
  – so once the order stopped being the identity the wrong individual
  was integrated. The fixes are in rxode2; this package gains the
  regression test.

- IOV (`iov.x ~ v | OCC`) no longer copies an unrelated parameter’s
  `prior` onto the parameters the expansion creates, and now carries the
  prior the user declared. `.uiApplyIov()` builds the IOV magnitude
  theta and the per-occasion etas by copying an existing `iniDf` row as
  a template, and did not clear the template’s `prior`. So the magnitude
  theta silently inherited the FIRST theta’s prior (an estimation method
  with prior support sampled it against a distribution belonging to
  another parameter), a `prior(iov.x)` written on the occasion eta was
  dropped with the row the rewrite deletes, a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed IOV parameter was
  refused outright (“a prior given for fixed parameter(s)”), and so was
  any model whose first eta carried a prior – every per-occasion
  `rx.<iov>.<occ>` eta inherited it. The magnitude theta now carries
  `prior(iov.x)` (on the `iovXform` scale, `"sd"` by default); the
  copied rows carry no prior otherwise.

- Several IOV parameters on ONE occasion variable
  (`iov.cl ~ 0.1 | occ; iov.v ~ 0.04 | occ`) work. The occasion variable
  was visited once per parameter riding it, duplicating every magnitude
  theta, and `fix` was read from a vector over the whole occasion rather
  than from each parameter’s own row, so the model errored with
  “replacement has 2 rows, data has 1”.

- The IOV parameter restored onto a finished fit keeps its own prior.
  `.uiFinalizeIov()` rebuilds the user’s `iov.x ~ v | occ` row from a
  template copied from the first remaining eta and restored eight fields
  from the original but not `prior`, so `fit$ui$iniDf` reported the
  FIRST eta’s prior on every IOV parameter – the same template-copy
  mistake as above, on the way back out.

- An occasion parameter with two variance declarations
  (`iov.cl ~ 0.1 | occ; iov.cl ~ 0.15 | occ`) is named in the error.
  rxode2 does build that ui, so every per-parameter field the rewrite
  read was a vector and it died on “replacement has 2 rows, data has 1”
  without saying which parameter was at fault.

- Correlated inter-occasion random effects
  (`iov.cl + iov.v ~ c(...) | occ`) are refused with an explanatory
  error. The expansion gives each occasion parameter its own magnitude
  theta and unit-variance etas, which cannot represent a correlation
  between two of them; the off-diagonal row was treated as one more
  occasion parameter named `(iov.cl,iov.v)`, and the model died in
  `rxRename()` with `unexpected '='`.

- Fixed a heap overflow in the FOCEi theta-reset path. The buffers it
  saves and copies back on a restart each had their length re-derived
  from a second copy of the allocation’s formula, and every copy had
  fallen behind the layout it described – most damagingly the eta block,
  which claimed `nall^2` where `sum(nobs_i^2)` had been allocated, so a
  reset read past the end of the block and wrote the overshoot back.
  Depending on what followed it in the heap, a fit that reset its thetas
  could return truncated state, corrupt an unrelated allocation, or
  abort the R process outright (`test-matexp.R` did the last of these).
  Each length now comes from the allocation itself, and a restore whose
  saved length does not match the current one errors instead of copying.

- `est="saem"` no longer prints
  `solve(): system is singular; attempting approx solution` **on every
  iteration of the second half of the fit** when the model has more than
  one population theta without a random effect. The
  `nonMuTheta="regress"` refinement (the default) wrote its result back
  with one least-squares against the whole `phi0` design, but that
  design is block structured – each coefficient belongs to exactly one
  `phi0` theta – and with no `phi0` covariate every one of its columns
  is the same intercept column, so the normal equations are exactly rank
  deficient. The back-solve is now done per `phi0` theta against its own
  columns. The rank-deficient solution also filled the coefficient
  matrix off-structure, which is why a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed non-mu theta of a
  general log-likelihood model did not reproduce its fixed value; that
  is fixed with it. Estimates are otherwise unchanged.

- Fixed the analytic-gradient methods (`est="foceif"` and the rest of
  the `*f` family, or `foceiControl(fast=TRUE)`) **stopping short of the
  optimum**, after roughly as many outer evaluations as the model has
  parameters regardless of the data. Their outer optimizer is
  `lbfgsb3c`, whose `lbfgsFactr` rule tests the objective reduction of a
  *single* step rather than stationarity, so at the previous default of
  `10^-sigdig` the fit stopped as soon as one step was small.
  `foceiControl(lbfgsFactr=)` now defaults two orders tighter,
  `10^(-sigdig-2)/.Machine$double.eps`. On a 2-compartment oral fit this
  moves the objective from 8.63 above the derivative-free reference to
  0.10 below it, at 13 outer evaluations instead of 6 (the reference
  needs 96); a 1-compartment fit and a sparse `pheno_sd` fit improve
  similarly. Fits that were stopping early now run further and report a
  lower objective, which can change model ranking. The other
  `sigdig`-derived optimizer tolerances are unchanged – tightening
  `nlminb`’s `rel.tol`/`x.tol` measured no benefit.

  Note that this does not make the analytic-gradient methods
  interchangeable with the derivative-free default on every surface. On
  models where the two optimizer classes converge to different points –
  measured on a correlated-eta (block omega) model and a
  Michaelis-Menten model – the gap is unaffected by any tolerance, so
  compare candidate models within one estimation method rather than
  across `focei` and `foceif`.

- Fixed `est="saem"` scoring a **general log-likelihood endpoint
  (`ll()`) as a Gaussian observation** in both its objective function
  and its standard errors. Such an endpoint estimates no residual error,
  so the residual step never runs and the placeholder values it starts
  from survive: every log-density was scored as a normal mean with
  standard deviation `10 + |ll|`. The reported
  `objf`/`logLik`/`AIC`/`BIC` and every standard error were meaningless,
  on the default path – `covMethod="sa"` cannot be computed for these
  models and already fell back to the linearized Fisher information,
  which is where the defect lives. An `ll()` row now contributes its own
  log-density to the objective, with the `log(2*pi)` normalizer applied
  only to normally-distributed rows, and contributes the observed
  information of that log-density to the covariance. On an exponential
  time-to-event model with a closed-form marginal likelihood the
  reported -2LL goes from 1124 to within 1e-3 of the exact 1392; against
  the Gaussian twin of a one-compartment model (an `ll()` written as the
  exact normal log-density versus the equivalent `add()` model) the
  standard error ratios go from 4.0-80.5 to 0.99-1.02, and the two
  objective function values now agree outright rather than up to a
  constant.

- `est="saem"`’s mu-referenced (population, eta-carrying) theta update
  for a general-likelihood (`ll()`) endpoint is no longer a plain
  stochastic-approximation recursion over the MCMC-sampled phi, which
  carried no curvature information and could converge to the wrong
  basin. A direct `bobyqa` optimization of the exact joint
  log-likelihood (mirroring the existing `nonMuTheta="regress"`
  mechanism) now drives these thetas, sharing FOCEi’s own inner
  (eta-sensitivity) model through the shared ODE solve pool.
  `saemControl(phi1Hessian=)` (default `FALSE`) optionally adds a
  Laplace `log|H|` correction on top; measured to not be what fixes
  convergence for a Gaussian or exponential-TTE `ll()` model, so it
  stays opt-in. A near-Gaussian
  [`t()`](https://rdrr.io/r/base/t.html)/`cauchy()` endpoint can still
  diverge under this step (nlmixr2/nlmixr2est#999); tracked separately.

- Fixed `est="saem"` applying the **transform-both-sides log-Jacobian
  with the wrong sign** in its Gaussian-quadrature likelihood, so the
  reported `objf`/`logLik`/`AIC`/`BIC` for an `lnorm()`,
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md),
  `logitNorm()` or `probitNorm()` endpoint was off by
  `4*sum(log|dt/dy|)`. The quadrature builds the likelihood of the
  transformed observations, so the Jacobian has to be added to reach the
  likelihood of the original data – the convention FOCEi already uses.
  On a one-compartment `lnorm()` fit whose exact marginal likelihood is
  a one-dimensional integral, the reported -2LL goes from -214.37 to
  113.86 against an exact 113.86. `add()`, `prop()` and `ll()` endpoints
  have a zero Jacobian and are unaffected.

- The `saem` quadrature likelihood now accumulates in the log domain. A
  transformed endpoint with many observations per subject makes the
  per-subject log-density large enough that the old
  [`exp()`](https://rdrr.io/r/base/Log.html) accumulation overflowed,
  and the whole fit reported an infinite objective function.

- `saemControl(nsdGq=)` is now honored when the likelihood is calculated
  with the fit; it was read under a name the control never stored, so
  any value other than the default was silently ignored.

- `saemControl(covMethod=)` `"sa"` and `"fim"` now say plainly that they
  do not apply to a general log-likelihood endpoint and use the
  linearized Fisher information, instead of reporting that the
  covariance “could not be computed”. The stochastic-approximation
  covariance phase is also skipped for such a model rather than run and
  discarded.

- `saem`’s uninformative-eta detection
  (`saemControl(handleUninformativeEtas=TRUE)`, the default) could
  freeze an eta that the data does inform. The test asks whether
  perturbing an eta moves the prediction, and it is run once, at the
  **initial** estimates; when those are poor enough that the prediction
  underflows at the observed times, nothing moves and the eta is frozen
  at its mu for the whole fit. The verdict is now only taken when the
  subject’s largest prediction is finite and itself above the tolerance.
  On a warfarin fit started from `k=1/h` (true value near `0.02/h`) this
  froze the volume eta for 19 of 32 subjects, biasing the population
  estimates and shrinking that eta’s variance about fourfold.

- Fixed `est="saem"` erroring with
  `missing value where TRUE/FALSE needed` while finalizing a fit with an
  unfixed `logitNorm()`, `probitNorm()`, `propF()`, `powF()` or
  `powF2()` residual sd
  ([\#915](https://github.com/nlmixr2/nlmixr2est/issues/915)).
  `.getSaemTheta()` copied the saem-estimated residual sd back into
  `ui$iniDf$est` for the
  `add()`/`lnorm()`/`prop()`/`pow()`/`pow2()`-family endpoints but not
  for these, so the value stayed `NA` and the FOCEi scaleC setup that
  reenters to build the fit table hit it during an `if()` test.

  A second, independent gap in the same error types was found alongside
  it: `rxUiGet.saemAres`/`saemBres`/`saemCres` also never matched
  `logitNorm()`/`probitNorm()`/`propF()`/`powF()`/`powF2()`, so the SAEM
  kernel silently *started* every such fit from the hardcoded fallback
  (`10`/`1`) instead of the residual sd given in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html).

- Fixed `foceiControl(fast=TRUE)` FOCE fits (`est="foce"`, `"mfoce"`,
  `"ifoce"`) discarding a usable analytic outer gradient and paying for
  a full finite-difference gradient instead. FOCE freezes the residual
  variance, so its mode is not the inner problem’s and an inner Newton
  has to find it; that Newton demanded a score below
  `foceiControl(foceEbeTol=)` (`1e-9`) even though the score is computed
  from the ODE solve and cannot be driven below the solve’s own noise.
  On the reported model it reached `|S| = 1.5e-9` and then threw the
  whole gradient away over a Newton decrement – the objective the point
  still had left to give – of `2e-15`. A stalled subject is now accepted
  at its best iterate when that decrement is negligible, and the iterate
  itself is kept rather than wherever the exhausted line search stopped.
  `mfoce` reaches a pure analytic gradient on the reported model, and
  the 3-ETA theophylline fit’s finite-difference fallbacks drop from 16
  to 1 while `mfoce` and `ifoce` – which solve the same problem – now
  agree with each other instead of landing 6.7 objective-function units
  apart. A genuinely unconverged mode still declines.

- Fixed `foceiControl(gradTrim=)` lower gradient clamp testing
  `g < gradTrim` instead of `g < -gradTrim`. Since the branch above it
  had already caught everything over `+gradTrim`, every remaining
  component was replaced by `-gradTrim`, so a small positive gradient
  could reach the optimizer as a large negative one. Only reachable with
  a finite `gradTrim`; the default `Inf` skips these branches.

- Fixed the outer finite-difference gradient corrupting any component
  whose forward difference falls below
  `foceiControl(gradCalcCentralSmall=)`. The confirming central
  difference overwrote the objective at `theta+delta` with the forward
  gradient before using it, so it returned roughly `-objective/(2*h)`
  rather than a derivative, and that value was left unclamped by
  `gradTrim`. The confirmation now also keeps the gradient it started
  from when its own solve fails, rather than replacing it with a
  non-finite value that resets the fit – the same rescue the two
  `gradTrim` recomputations were missing.

- Fixed the outer finite-difference gradient returning a sign-reversed
  or stale derivative when a central-difference term came back
  non-finite. The one-sided rescue used an objective that is never
  filled in on the central path, and on the path switched to central by
  `foceiControl(gradCalcCentralLarge=)` it read the previous parameter’s
  perturbed objective.

- Fixed `covMethod="analytic"` ignoring its own solve tolerance whenever
  the shared ODE solve pool was available, solving at the fit’s much
  looser tolerance instead of `foceiControl(covSolveTol=)` (or, unset, a
  value tightened from `sigdig`). The augmented solves are differenced
  twice to recover a 3rd-order tensor, so their error is the standard
  errors’ error: they carried the fit’s instead, and because the pool
  needs `fast = TRUE`, **`foceiControl(fast=)` changed the standard
  errors** (1.7e-2 relative on a 5-ETA 2-compartment model at the
  default `sigdig`). Both routes now agree exactly. Set `covSolveTol` to
  trade accuracy back for the slightly larger covariance step.

- Fixed `foceiControl(covSolveTol=)` being dropped part-way through the
  covariance step. Once the analytic route had restored the fit’s ODE
  solve – which it does whether it succeeded or declined – the
  finite-difference covariance work after that point ran at the fit’s
  tolerance again, because rebuilding the solve resets the tolerances
  along with it.

- Fixed a subject whose pooled augmented solve failed being scored into
  `covMethod="analytic"` as zeros – no prediction and no sensitivity –
  instead of sending the covariance to its fallback. The zero fill was
  written for the R outer gradient, which replaced such a subject’s
  column by a finite difference; that gradient is gone, and zeros are
  finite, so nothing downstream noticed. Such a population now falls
  back to the unpooled solve.

- Fixed the pooled `covMethod="analytic"` solve running single-threaded.
  It coerced `rxControl(cores = 0)` – the default, meaning “use rxode2’s
  thread setting” – to a literal 1, so its loop over subjects never went
  parallel, while the `rxSolve` route it replaced passed the 0 through
  and did. A 5-ETA 2-compartment covariance goes from 1.04s to 0.71s.

- Fixed `est="npag"` / `est="npb"` reporting a log-likelihood **above
  its analytic maximum** for a model with a hand-written general
  likelihood, with the residual parameters driven out of domain –
  including to a **negative standard deviation**. On a 2-endpoint PK/PD
  fit the log-likelihood read +2364 to +2831 where the data bounds it at
  -155. Three causes: the residual step scored every row with a Gaussian
  extended-least-squares form even where `rx_pred_` is a log-density
  (the same defect class as
  [\#838](https://github.com/nlmixr2/nlmixr2est/issues/838), in a
  function that fix did not touch); the moment warm start took a moment
  of a log-density; and rxode2’s `safeLog` turned `log(negative)` into a
  large finite value, so an invalid negative SD was *rewarded* by about
  +36 per observation rather than rejected.

- Fixed npag’s reported objective being inflated whenever a **residual
  variance collapsed**, general likelihood or not. `likInner0` floored
  the variance `r` to 1 for the `err^2/r` term but took
  [`log()`](https://rdrr.io/r/base/Log.html) of the *unfloored* value,
  so the two terms disagreed – and the disagreement paid +18.02 per
  affected observation.

- The nonparametric engines no longer accept an evaluation the inner
  problem refused. `npEvalCondLik` discarded `likInner0`’s `NA` return,
  and because the per-observation likelihoods are initialized only once,
  a rejected evaluation summed a finite blend of two different parameter
  vectors.

- The per-subject finite differences are taken at the **fit’s** ODE
  tolerance. A subject only reaches this path after its tolerance was
  loosened to try to rescue the failed solve, so it would otherwise be
  differenced on a looser function than the analytic terms it is summed
  with – and a retry part-way through could leave the two legs of one
  central difference at different tolerances.

- Fixed the outer finite-difference step store being allocated per
  optimizer parameter but indexed by full-theta position, so a fit with
  any `fix`ed parameter wrote past the end of it.

- Fixed the objective function for a model that has a
  **general-likelihood endpoint (`ll()`, `pois()`, `binom()`, …)
  alongside any other endpoint**. Each observation’s distribution was
  read one row before the model had been evaluated for that row, so a
  subject’s FIRST observation was scored as normal: its log-density was
  treated as a prediction of `DV` against a variance forced to 1. On a
  two-endpoint warfarin model the objective read 11,463,666 where the
  correct value is 53,697, and the conditional estimates were shifted
  with it. This affected such fits at **any** `foceiControl(fast=)`
  setting. Models with a single endpoint, and models whose endpoints are
  all Gaussian, are unchanged.

- Fixed the `est="imp"`/`"impmap"`/`"qrpem"` theta score for **endpoints
  with different `DV` transforms**, e.g. an `lnorm()` PK endpoint
  alongside an `add()` PD one. The M-step read each observation’s
  transform and distribution without evaluating the model for that row,
  and the theta-sensitivity model did not emit `rx_yj_`/`rx_lambda_` at
  all, so every observation was scored with one arbitrary endpoint’s
  transform – on a 2-endpoint PK/PD fit that put `tka` at -47.6 and the
  residual sigma at 2.8e4 where FOCEI gives 0.53 and 0.11. The two now
  agree to 1e-3. Models with a single endpoint, or whose endpoints share
  a transform, are unchanged.

- `foceiControl(fo=TRUE)` now rejects a general-likelihood endpoint or a
  censored observation wherever it appears in a subject, not only on
  that subject’s last observation. Both guards tested the last row’s
  value, so a subject whose final observation was Gaussian and
  uncensored slipped past them and was fit with an objective FO does not
  support.

- `optExpression=FALSE` (and `sumProd=TRUE`) are now honored for the
  last model each fit builds: the EBE / Llik EBE models of the
  nlm-family estimators (`bobyqa`, `newuoa`, `n1qn1`, `nlm`, `nlminb`,
  `optim`, `uobyqa`, `lbfgsb3c`, `nls`) and `nlme`, plus the `saem`
  `predOnly` model. The control was removed from the model while
  finalizing the fit, before those models were built, so the build read
  the defaults instead (issue
  [\#864](https://github.com/nlmixr2/nlmixr2est/issues/864)). This
  matters because `optExpression=FALSE` is the workaround for a
  delay-differential model whose `past()` duration is an expression.

- Every nlm-family method’s default `scaleType="nlmixr2"` scale constant
  no longer explodes to its `scaleCmax` ceiling for a parameter whose
  starting gradient happens to be genuinely near zero – for example a
  bounded/ `upper_exp`-transformed theta whose sensitivity is tiny at
  the model’s default initial estimate (issue
  [\#994](https://github.com/nlmixr2/nlmixr2est/issues/994)). The
  derivative-based formula `scaleC[i] = |gradTo/gradient_i|` had no
  guard analogous to FOCEi’s own `scaleCtheta`/`.guardScaleC()`
  safeguard, so a near-zero denominator was clamped to a scale constant
  up to 100000x too large, permanently distorting every later scaled
  gradient/Hessian entry for that dimension and derailing
  `est="trust"`’s Newton-based step decisions in particular. Each
  element is now guarded with the same `.guardScaleC()` band FOCEi
  already uses, falling back to the transform-aware `ui$scaleCtheta`
  value when out of band.

- `est="trust"` on a model mixing `linCmt()` with an ODE (e.g. an effect
  compartment) no longer converges to a badly wrong objective (issue
  [\#996](https://github.com/nlmixr2/nlmixr2est/issues/996)). `trust`
  was left out of `.linCmtOdeEstFamily` (`R/preProcessLinCmtOde.R`) when
  it was added, so the `linCmt()`-to-ODE translation this list exists to
  trigger – needed because the extra theta-sensitivity states this
  family adds push `linCmt()`’s compartments past the numbers the data
  was translated against, the same problem
  [\#286](https://github.com/nlmixr2/nlmixr2est/issues/286) fixed for
  FOCEi – never ran for it. 5 of 7 population thetas had an exactly-zero
  starting gradient as a result. `"trust"` is now included in that list.

- `nlmControl(normType=)`/`trustControl(normType=)`/etc.’s `"mean"`,
  `"std"`, and `"len"` normalizations (with the default
  `scaleType="nlmixr2"`) now compute their
  mean/standard-deviation/length constants from *every* estimated
  parameter instead of silently dropping the last one (issue
  [\#995](https://github.com/nlmixr2/nlmixr2est/issues/995)).
  `scaleSetup()`’s (`src/scale.h`) per-normType setup loop used
  `for (unsigned int k = scale->npars-1; k--;)`, which tests the
  pre-decrement `k` for truthiness before the body runs, so the body
  itself never executed with `k=npars-1` – the top-indexed parameter’s
  value was excluded from the running mean/variance/sum-of-squares, and
  its scale constant was never reset for recomputation.
  `"rescale"`/`"rescale2"` (the default) were unaffected (their min/max
  accumulator is separately seeded with the top parameter before the
  loop runs).

- `foceiControl(hessianMethod=)`’s default is `"fd"` again (reverting a
  mid-development flip to `"sr1"` made for consistency with
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)’s
  own outer-theta default). A quasi-Newton inner Hessian feeds its
  log-determinant directly into the reported per-subject Laplace
  objective (`LikInner2()`), unlike the outer-theta case where the
  Hessian only affects the step; on a real one-compartment IV bolus PK
  model fit as a general
  `ll()`/[`dnorm()`](https://rdrr.io/r/stats/Normal.html) endpoint,
  `"bfgs"`/`"sr1"`/`"bofill"` all converged to the same wrong `Vc`
  (about 90 against a simulated 70 and a plain `focei` fit’s ~67-68)
  with a *worse* reported objective than `"fd"`’s correct answer – the
  inaccurate Hessian misled the outer search into a worse point it
  reported as better.

  `trustControl(hessianMethod=)`‘s own outer-theta default was briefly
  reverted to `"fd"` too pending confirmation, since that option’s
  earlier benchmark (showing `"sr1"` about as accurate and faster)
  predates the fixes for issues
  [\#994](https://github.com/nlmixr2/nlmixr2est/issues/994) and
  [\#996](https://github.com/nlmixr2/nlmixr2est/issues/996) above, both
  of which distorted several of its benchmark models’ results
  identically regardless of `hessianMethod` (a wrong raw gradient
  upstream of Hessian construction, in both cases). Re-run after both
  fixes, `"sr1"`/`"bofill"` track `"fd"` closely (median \|objective
  diff\| vs `bobyqa`, across the same 23-model corpus: 1.53/1.55 vs
  `"fd"`’s 1.55) and `"bfgs"` if anything tracks it slightly better
  (0.43) – confirming the earlier small accuracy gap was at least partly
  noise from those bugs, not a genuine Hessian-construction difference
  for this outer problem, which does not have the inner problem’s
  specific failure mode (`nlmTrustObjfun()`’s reported value is the
  plain log-likelihood, set before the Hessian is touched, so a
  less-accurate `hessianMethod` here can only cost step quality, not
  bias the reported number).
  [`trustControl()`](https://nlmixr2.github.io/nlmixr2est/reference/trustControl.md)’s
  default is therefore `"sr1"` again – faster, with no demonstrated
  accuracy cost for this problem.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  gains `trustFterm`/`trustMterm`: `innerOpt="trust"`’s own
  function-value and predicted-decrease convergence tolerances,
  independent of `epsilon` (which is also `"n1qn1"`’s unrelated
  “precision of estimate” tolerance – tightening `epsilon` to tune one
  inner optimizer used to tighten the other too, even on a fit that
  never uses it). Default `10^(-sigdig)`, the same formula every other
  tolerance in this control uses.

- `est="focei"` with the default `innerOpt="trust"` no longer silently
  returns a fit whose outer `bobyqa` search never actually explored. On
  a real 2-compartment IV infusion steady-state model, the default outer
  `rhobeg=0.2` made `bobyqa`’s initial quadratic model collapse:
  `bobyqa` reported normal convergence, but 4 of 5 population parameters
  never moved from their starting values at all. `rhobeg=0.25` or larger
  escaped it and matched a SAEM reference fit closely (root cause not
  understood – `n1qn1`, FOCEi’s other inner optimizer, was never stuck
  at the same `rhobeg` on the same model). `.bobyqa()` now detects this
  directly (the final point never left its own starting exploration
  radius) and retries with a wider `rhobeg`, capped at `0.3`, with a
  `$runInfo` warning when it engages – a pragmatic safeguard against the
  specific symptom rather than a fix for whatever makes `bobyqa`’s model
  collapse at that one radius.

#### Mixture models

- A mixture proportion now binds to the `mix()` component it was written
  for, whatever order
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  declares the proportions in. `mix(a, p1, b, p2, c)` means `p1` is
  component 1’s share, but the theta slots were collected with
  `which(names(theta) %in% mixProbs)`, which returns ascending theta
  positions –
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) order.
  Every consumer reads that index as “component m’s slot”
  (`op_focei.mixProb[m]`, `.getMixFromLog()`, the back-transform that
  writes the estimates back), so declaring the proportions in a
  different order than `mix()` uses them ran component 1 on `p2`’s value
  and reported each component’s proportion under the other’s name.
  Measured at zero iterations with `ini({p2 <- 0.20; p1 <- 0.70})`:
  `$mixProbabilities` came back `0.2 0.7 0.1` instead of `0.7 0.2 0.1`.
  A model whose
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) order
  already matched its `mix()` order – which is the usual way to write
  one – was never affected.

- Mixture proportions now get standard errors, under every covariance
  method that supports them: `covMethod="r"`, `"s"`, `"r,s"` and
  `"imp"`. They were forced out of the covariance entirely (`skipCov`),
  so `p1` reported `SE = NA` no matter what was asked for. This is the
  NONMEM 7 Technical Guide’s own construction, eq. (7.51)-(7.54): the
  mixture parameters’ information is the outer product of the same
  per-subject scores `g_ia` that give the gradient, and `nlmixr2est`’s S
  matrix already IS that outer product, so the block drops in once the
  per-subject score exists. The per-subject mixture score is taken
  analytically rather than by finite difference, so it costs no extra
  solves.

  The reported covariance is rotated onto the probability scale with the
  FULL mexpit Jacobian `J = diag(p) - p p'` – so `$cov`, the SE, the
  %RSE and the CI for `p1` all sit on the same scale as the estimate,
  and the proportions’ cross-covariances (with each other and with the
  structural thetas) are carried across rather than dropped. Same
  principle as `covFull` reporting Omega on the natural variance scale
  instead of `chol(solve(omega))`.

  The confidence interval is taken on the logit scale,
  `expit(logit(p) +/- z*SE/(p(1-p)))`, from the SE actually reported.
  The generic symmetric `est +/- z*SE` interval walks out of `(0, 1)`
  for a proportion (a fit reported `p1 = 0.648 (-0.045, 1.34)`) and was
  built from the covariance before the rotation, so it did not agree
  with the SE beside it.

  That rotation carries a factor of `p(1-p)`, so a proportion sitting
  near 0 or 1 gets an SE that shrinks toward zero. It is the right
  delta-method answer but it reads as certainty, when in fact the
  symmetric Wald interval has stopped being meaningful there, so the
  fit’s `$runInfo` now says when a proportion is at a boundary.

- The S matrix is no longer singular for mixture models, so
  `covMethod="r,s"` stops silently degrading to `"r"`. `foceiS()` built
  each subject’s score by finite-differencing component 0’s likelihood
  instead of the marginal `log(sum_m p_m L_im)`, so a parameter entering
  only another component got an exactly-zero score. Measured on a
  3-component fit, two of six diagonal entries came out at 1.9e-18 and
  6.6e-10, the S matrix was reported non-positive-definite, and the
  sandwich was dropped. Each perturbation now re-optimizes every
  component before combining, in the components-serial /
  subjects-parallel order the rest of the mixture code uses.

- `covMethod="imp"` builds its Monte-Carlo proposals for every mixture
  component rather than component 0 alone, so the importance-sampling
  objective it differences is the mixture marginal. Without this the
  proportions’ directions were exactly flat and their SEs came back as
  0.

- `covMethod="analytic"` now declines a mixture model and falls back,
  instead of reporting a single-component observed information as if it
  were the mixture’s. The augmented sensitivity model differentiates one
  component’s conditional likelihood and has no mixture-proportion block
  at all.

- `est="saem"` mixture fits can report a mixture-proportion SE as well.
  `saem` leaves the proportions out of the parameter vector its kernel
  converges (they are updated by a separate EM step), so its
  `linFim`/`fim`/`sa` covariance has no mixture rows to extend; the
  (7.51) block is appended from the fit’s own posterior
  responsibilities. The cross terms (7.52)-(7.54) are NOT formed – they
  need per-subject scores for the other parameters on the same footing,
  which that covariance does not expose – so the block is uncorrelated
  with the structural parameters and its SEs are mildly optimistic.

  The block is only reported when the fit is actually at the mixture’s
  fixed point, judged by the score statistic `s' I^-1 s` (which is on a
  chi-square scale, so unlike a tolerance on `mean(r) - p` it does not
  loosen as the number of subjects grows). An information matrix
  describes the precision of a maximum-likelihood estimate, and away
  from that point it is a confident-looking number attached to something
  that is not one; instead the fit’s `$runInfo` says the SE was skipped.
  `est="saem"` currently lands far from it (nlmixr2/nlmixr2est#1058), so
  in practice this declines today and will start reporting once that is
  fixed.

- `est="focei"` estimates the mixture proportions under a gradient-based
  `outerOpt`. `mixGrad()` supplies an analytic value that short-circuits
  the finite difference in `numericGrad()`, and it chained the
  per-subject responsibility sum through the *diagonal* of the `mexpit`
  Jacobian (`dmexpit()` returns only the diagonal) while dropping the
  `-2` of the objective scale. That flipped the sign at every number of
  components, so the line search rejected the first step and the
  proportions never moved off their initial values; from three
  components up the magnitude was wrong too. The full Jacobian collapses
  to `-2 * sum_i (r_il - pi_l)`, which is what it now uses – checked
  against a central difference of the objective to eight significant
  digits at three components, and equal to a literal evaluation of the
  NONMEM 7 Technical Guide’s own equations (1.194) and (1.197) for the
  mixture-proportion gradient. Fits left on the default derivative-free
  `outerOpt="bobyqa"` never reached this code and are unchanged, as are
  the reported standard errors (a mixture proportion is `skipCov`).

- `fit$etaMat` no longer carries the `mixnum` column that `$eta` gains
  for a mixture fit. Every consumer that hands it back as
  `foceiControl(etaMat=)` compared `neta + 1` columns against the
  model’s `neta` and stopped with “The etaMat must have the same number
  of ETAs (cols) as the model” – so `$cov`,
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md),
  the FO objective and re-fitting a fit were all failing for every
  mixture fit, in most cases inside a
  [`try()`](https://rdrr.io/r/base/try.html) that swallowed it.

- A mixture fit’s `$ui` now carries the mixture probability on the
  probability scale rather than the mlogit scale it is estimated on.
  `fullTheta` is left on the estimation scale and only `$theta` was
  back-transformed, so `$ui` reported `p1 = -0.847` where
  [`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html) reported
  `0.3`, and re-fitting the fit failed its own
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  validation (“the probabilities in a mixture must sum to a number
  between 0 and 1”).

- `est="vae"` can fit a mixture (`mix()`) model. It could not before:
  the two defects above stopped every such fit during assembly, so only
  the training loop had ever run with a mixture.

- `est="vae"` estimates the mixture proportions. They were read once
  from [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  and never updated, so the reported proportion was whatever the model
  started at. They are now estimated on the mlogit scale through their
  own analytic gradient – the same closed form `focei`’s corrected
  `mixGrad()` uses, each component’s summed responsibility against its
  expected count – consumed by the same Adam loop that trains the
  encoder. The gradient agrees with finite differences to 1e-4 at two
  components and at three. On simulated data with a 3:1 split started
  from 0.5, the fitted proportion comes back at 0.74.

- `est="vae"` no longer treats a mixture proportion as an ordinary
  structural theta. `p1` appears inside `mix(a, p1, b)`, so it passed
  the “does this theta appear in a model expression” filter and became a
  `nonMuTheta` regression parameter, moved by `bobyqa` against the
  `(-Inf, Inf)` bounds it carries in `iniDf` – writing values like
  `p1 <- 10.6` back into
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html).
  `est="npag"` already excluded them for the same reason.

- `est="vae"`’s mixture objective is the marginal -2LL. It exponentiated
  `-obj/2` and negated the result twice, so it marginalized a *square
  root* likelihood and carried a spurious `-log` of the winning
  component’s proportion. Both errors cancel exactly when there is one
  component, and again when the components are identical under a uniform
  proportion, so no existing test could see it. The prediction-model
  M-step scored candidate thetas the same wrong way, and the two must
  agree or the M-step optimizes a different function than the reported
  ELBO.

- `est="vae"`’s encoder now characterizes every subject-component pair,
  each at its own random effect, the way the other mixture methods do.
  It produced a single posterior per subject which was then reused for
  every component, so the components were compared at a random effect
  that had been fitted to none of them. The component enters the encoder
  at its head, alongside the covariates, so a mixture model’s encoder
  head is `nMix` inputs wider. Everything reported per subject – the
  random effect, the predictions, the residual variance – comes from the
  selected component.

- `est="vae"`’s encoder is trained on the gradient of the objective it
  optimizes. The objective was the marginal over components but the
  gradient handed to the encoder was the single best component’s; it is
  now the responsibility-weighted mean. Predictions and the residual
  variance stay on the best component, since the closed-form residual
  step is a moment estimator.

- A subject whose components all fail to solve no longer *improves*
  `est="vae"`’s objective. It contributed nothing at all; it is now
  charged the same bad-solve penalty the `focei` mixture likelihood
  charges.

- `est="vae"` reads the mixture proportion on the scale the inner
  problem reads it on. The prepared theta vector held the raw
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  probability while the inner problem passes that slot through
  `mexpit()`, so `p1 = 0.3` was used as `mexpit(0.3) = 0.574`.

- A mixture fit’s table reported `mixest`, `mixnum` and the result of
  `mix()` itself as 0 for every row, and `PRED`/`IPRED` were computed
  from those zeros – silently wrong predictions rather than an error
  ([\#1041](https://github.com/nlmixr2/nlmixr2est/issues/1041)). The
  prediction model is built through symengine, which expands the `mix()`
  call away, and rxode2 then no longer read the model as a mixture at
  all, so the per-individual component never reached the solve. Fixed in
  rxode2 (nlmixr2/rxode2#1358); this release stops working around it.

- A theta that `saem` does not estimate as a parameter of its own,
  declared before a mu-referenced population parameter, shifted every
  eta after it onto the wrong parameter in the model `saem` solves for
  its table. The eta to theta map is an index into the SAEM estimation
  parameter vector, and it was used to subscript the model text built in
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) order;
  the two differ by exactly those thetas. This is not mixture-specific –
  a mu-referenced COVARIATE parameter is dropped from that vector as
  well, so an ordinary covariate model that declares `tcl.wt` before
  `tv` had the volume’s eta land on `tcl.wt` and the volume get none,
  and its table lost the volume’s between-subject variability entirely
  (`v` came back constant, and `IPRED` with it). Now paired by name.

- The `mixest`/`mixnum` iCov handed to the table step is rejected by
  rxode2 when its `ID` is a factor, which it always was: it is built as
  an integer and output creation re-levels every `ID` in the fit
  environment afterwards. The whole table step was then dropped and the
  fit came back without a table.

- A rejected iCov no longer takes the table step down with it – the
  retry without it now covers the rxode2 messages that can actually be
  raised, and the retry says so in the fit’s `$runInfo` rather than
  quietly handing back a table whose mixture columns are all 0 (which is
  what happens on an rxode2 without nlmixr2/rxode2#1358).

- The post-hoc correction of the `mixest`/`mixnum`/`mixunif` output
  columns is removed. It only ever fired for columns literally named
  `me`, `mn` and `mu`, so a model that named them anything else kept the
  zeros; and now that the solve is right it was corrupting correct
  values – it wrote the per-subject component into the column holding
  `mixnum`, which is the component *count*. A model that reads `mixunif`
  in an expanded prediction model gets the supplied component back
  rather than a fabricated `1/nMix`; use `mixest`.

- `est="saem"` now reports a mixture proportion that agrees with the
  fit’s own posterior responsibilities (`sum_i (r_i - p) == 0`) and with
  what the data identifies. Three things were wrong: the shared
  parameter-table hook mlogit back-transformed `saem`’s proportions,
  which are already on the natural scale, so the reported value was
  `expit(p)` and could not equal the responsibilities it was averaged
  from; `mixProbMethod="regress"` classified each subject at that
  subject’s `phiM` draw, whose fixed-effect-only columns carry a search
  variance of 1 rather than a real BSV, so the draw swamped the
  between-component signal and misclassified a fifth of the subjects
  even with 8-fold separated components; and an eta shared by every
  mixture component was marked as owned by whichever component mentioned
  it last, sending shared-eta mixtures down the split-ETA code paths.
  Every `mixProbMethod` now reports the proportion at the score-zero
  point: one exact M-step at the final responsibilities, rather than a
  value still carrying the annealing or Dirichlet-style shrinkage that
  stabilizes the trajectory.

#### Crashes and stability

- An over-parameterized `est="saem"` fit no longer dies with “nearest PD
  calculation failed” after the last iteration
  ([\#923](https://github.com/nlmixr2/nlmixr2est/issues/923)). A
  singular final Omega was already projected to the nearest
  positive-definite matrix before the residual/table step, but that
  projection itself errors on the fully degenerate cases – an all-zero,
  non-finite, or negative-definite Omega – which is exactly what an
  over-parameterized model produces. Those now fall back to a floored
  diagonal so the completed run is returned as a fit, with a `$runInfo`
  note saying the Omega was singular; the reported Omega is left as
  estimated. A collapsed or non-finite `saem` Omega is also reported in
  `$runInfo` on its own, and a failure while assembling the fit object
  retries once without the table step rather than throwing the finished
  run away. When
  [`nmNearPD()`](https://nlmixr2.github.io/nlmixr2est/reference/nmNearPD.md)
  does error it now says which degenerate case it hit.
- The shared solve pool’s lhs-width probe could **segfault** instead of
  declining. It verifies a model by calling that model’s `calc_lhs`, and
  generated `calc_lhs` dereferences per-subject pointers that are bound
  by a solve, not by building the pool – so an inner problem that had
  been set up but had not solved yet crashed inside the check written to
  make a mismatched model fall back safely. The probe now binds the
  subject itself, and additionally verifies that the pool holds the
  model’s states and that its parameter layout matches the one the
  pool’s parameter vector was filled with (`calc_lhs` reads it by index,
  so a same-width model in a different order mis-reads). Fits are
  unchanged; `.odeSwapInfo()` reports the new `npars`/`parLayoutOk`
  columns and the `probeIniN`/`probeDenyN` counters. The lhs column map,
  which is installed separately from the model it describes, is now
  checked against that model’s width at the pooled entries as well.
- `est="npag"` / `est="npb"` now **exclude** an observation or a
  residual parameter whose endpoint cannot be determined from the
  residual moment warm start, instead of attributing it to the first
  endpoint. Both the observation `CMT` lookup and the residual
  parameter’s `condition` lookup resolved “no match” to endpoint 0,
  which is indistinguishable from the correct answer for a
  single-endpoint model; on a multi-endpoint model that warm-started
  (and, where there is a lone scale per endpoint, estimated) one
  endpoint’s residual SD from another endpoint’s residuals. Anything
  dropped this way is now reported in `$runInfo` rather than being
  silent.

#### Other

- An omega block declaring one of its covariances at exactly `0` (for
  example `eta.ka + eta.cl + eta.v ~ c(0.1, 0.01, 0.1, 0, 0.01, 0.1)`)
  no longer aborts the fit with `theta has to have N elements`. The
  block’s cholesky factor is dense, so that `0` cannot be held; it is
  now estimated from ~0, as a `0` element of a NONMEM `$OMEGA BLOCK` is,
  and `$runInfo` names the random effects involved. The same applies to
  a correlated pair that is not adjacent in eta order (`eta.a` with
  `eta.c`, `eta.b` between them), which used to be refused as well. The
  FOCEi family, `est="vae"` and the general-likelihood inner driver all
  took the same route
  ([\#1079](https://github.com/nlmixr2/nlmixr2est/issues/1079),
  rxode2#1365). A covariance declared at `0` in a two-eta block is
  unchanged: it leaves the two etas uncorrelated, as it always has.

- `foceiControl(warm="save")` now restarts the n1qn1 inner problem from
  the curvature the subject’s previous inner solve left, as it was
  always meant to. It reconstructed that Hessian from a buffer it had
  just zeroed, so n1qn1 was handed an all-zero factorization and
  self-initialized on every inner solve – the option reused nothing
  since FOCEi was first imported
  ([\#1043](https://github.com/nlmixr2/nlmixr2est/issues/1043)). A
  single-eta model was additionally unseedable because the one-by-one
  case multiplied the factorization back out as a zero matrix. With
  `mceta` sampling the `eta=0` floor pass now gets that same seed rather
  than self-initializing, so it stays the run `mceta=0` would have made.
  The previous self-initialized behavior is available as the new
  `foceiControl(warm="none")`, and `warm="save"` reuse is reported in
  the fit’s `$nWarmSave`.

- [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  names a model the way
  [`rxode2()`](https://nlmixr2.github.io/rxode2/reference/rxode2.html)
  does, through
  [`rxode2::rxModelNameFromExpr()`](https://nlmixr2.github.io/rxode2/reference/rxModelNameFromExpr.html):
  a symbol keeps its name, a call becomes its text or the name its
  `rxModelName()` method gives, and an anonymous model function is
  unnamed (`NULL`). It used to name the model with
  `as.character(substitute(object))`, one element per part of the call,
  so `$modelName` was `"function"` for an anonymous model function and
  `"readModelDb"` for `nlmixr2(readModelDb("PK_1cmt"))`. The internal
  `.nlmixr2objectNameAssign()` that carried that name is removed.

- `saemControl(nu=)` was silently ignored. saem rebuilds its control
  from a plain list, and that path copied `nBurn`, `nEm` and `nmc` out
  of `mcmc` but only validated `nu`, so every fit ran the default
  `c(2, 2, 2)` kernel iterations whatever was asked for. Measured,
  `saemControl(nu = c(10, 11, 12))` reached the estimator as
  `c(2, 2, 2)` and fitted identically to the default.

- `nIter=0` in
  [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md),
  [`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md)
  and
  [`qrpemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/qrpemControl.md)
  crashed R at fit time; it now runs an E-step-only evaluation
  ([\#1091](https://github.com/nlmixr2/nlmixr2est/issues/1091)).

- `est="saem"` and `est="npb"` seed their random draws sequentially, one
  seed per individual per step, computed from the iteration so any
  draw’s seed is known from its position. The phi1 and phi0 SAEM MCMC
  blocks used to draw from the same seed, as could neighboring mixture
  components. Seeded fits give different, still reproducible, results.

- `predict(fit, newdata)` solves with the fit’s own `rxControl`, the
  same options `nlmixr2(fit, data, "predict")` uses; options passed to
  [`predict()`](https://rdrr.io/r/stats/predict.html) still override it.
  The two gave different predictions for an ODE model.

- [`addNpde()`](https://nlmixr2.github.io/nlmixr2est/reference/addNpde.md)
  and
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  give the same result on every call and at any thread count, even when
  an earlier `rxSetSeed()` left rxode2’s own seed sequence in force.

- The SAEM Gaussian-quadrature objective caps its grid at 25 nodes per
  dimension instead of crashing R, and `saemControl(nnodesGq=)` rejects
  a value above 25.

- `est="saem"` estimated a
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda without the transform’s log-Jacobian, both in the closed-form
  residual step and with a general likelihood
  ([`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html), `cauchy()`, also covering
  `lnorm()`, `logitNorm()` and `probitNorm()`), so lambda and the
  residual SD were fit to the wrong density; the reported objective of a
  general-likelihood fit also used the starting lambda.

- `est="ifocei"` and `est="mfocei"` fit models with inter-occasion
  variability. They were the only two FOCEi family methods that did not
  declare IOV support, so the occasion parameters were never expanded
  and the fit errored with
  `default method not implemented for type 'list'`
  ([\#1083](https://github.com/nlmixr2/nlmixr2est/issues/1083)).

- `est="flaplace"`, `"mflaplace"`, `"iflaplace"`, `"fagq"`, `"mfagq"`
  and `"ifagq"` fit a correlated inter-occasion block. These are thin
  delegates to the base Laplace/AGQ methods, but were missing from the
  list of methods that honour a repeated (`SAME`) omega block, so they
  refused a model their own base method fits
  ([\#1083](https://github.com/nlmixr2/nlmixr2est/issues/1083)).

- `est="saem"` fits with a
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
  [`t()`](https://rdrr.io/r/base/t.html) or `cauchy()` endpoint reported
  the log-density instead of the prediction as `PRED`/`IPRED` (and the
  residuals derived from them) in the fit table
  ([\#1084](https://github.com/nlmixr2/nlmixr2est/issues/1084)).

- A focei inner ETA solve that has spent every `etaNudge`/`etaNudge2`
  restart and still failed now falls back on draws from Omega
  (`foceiControl(etaRestart=)`, 4 by default, 0 to disable). Every nudge
  sets every ETA to the same constant, which explores poorly once the
  inner problem has more than one basin; the draws are starting points
  from the distribution the ETAs come from. Measured on
  [\#1044](https://github.com/nlmixr2/nlmixr2est/issues/1044)’s model at
  a displaced parameter set, subjects that ended with every attempt
  spent fell from 45 to 25 of 300 and the objective from 687874
  to 139103. The draws are taken once per fit from rxode2’s seeded
  engine, so the objective stays a function of theta alone, and they are
  read only after a solve has already failed – a fit whose inner solves
  converge is bit-identical with the fallback on and off. This applies
  to `innerOpt="trust"`, which reports a convergence verdict per solve;
  `n1qn1` reports none, so its own restart cascade is unchanged
  ([\#1044](https://github.com/nlmixr2/nlmixr2est/issues/1044)).

- `saem` reports a [`fix()`](https://rdrr.io/r/utils/fix.html)ed eta
  variance as the value it was fixed at. The reported omega was
  snapshotted before the fixed values were restored, so it carried the
  M-step’s unconstrained estimate instead – `fix(0.3)` came back as
  0.318 while the fit itself correctly sampled with 0.3
  ([\#1073](https://github.com/nlmixr2/nlmixr2est/issues/1073)).

- `covMethod="analytic"` for FOCE and `foce="foce+"` no longer carries
  the inner solver’s residual score into the observed information. The
  FOCE kernel uses the general total-derivative form, whose last term is
  `Phi_eta . eta_ab`; it evaluated `Phi_eta` in full, but the FOCE inner
  problem zeroes `S_FOCE = Omega^-1 eta + sum(q0 a)` by construction, so
  only the interaction remainder `Phi_f - q0` belongs there. The rest
  was the inner tolerance multiplied by a term that is not small. The
  FOCE assemblers also re-solved each subject’s EBE before building R,
  where the FOCEI assembler uses the fit’s own; they now agree. On an
  additive model, where the two methods must coincide, the `foce+` and
  FOCEI observed informations agreed to 1.2e-2 at the same EBEs and now
  agree to 1.1e-13
  ([\#1056](https://github.com/nlmixr2/nlmixr2est/issues/1056)).

- `est="focep"` (`foce="foce+"`) converges at the default `sigdig`.
  FOCE+ polishes the inner optimizer’s eta onto the truncated-score root
  it defines its EBE by, and that polish stops once the score reaches
  the noise floor the solve tolerance buys – near `1e-3` at the default
  `sigdig=3`, well above the `1e-9` it asked for. A subject that stalled
  there reported its likelihood as `NA`, which the outer search read as
  a cliff: on `theo_sd` it stopped 4.8 objective units high (121.560
  against 116.804) with the omegas barely off their starting values, and
  the observed information at that point had a negative eigenvalue so
  `covMethod="analytic"` refused to install it. The polish is now
  best-effort – the eta it was handed is the inner optimizer’s own
  answer and is always usable, so every exit path keeps the best point
  found and evaluates the likelihood there
  ([\#1069](https://github.com/nlmixr2/nlmixr2est/issues/1069)).

- `saem` refuses a model whose random effect has no population parameter
  of its own – added to none, or sharing one with another random effect
  – naming the random effects, instead of fitting the model without them
  and then failing with “subscript out of bounds” while assembling the
  reported omega at the end of the run
  ([\#1047](https://github.com/nlmixr2/nlmixr2est/issues/1047)).

- The analytic outer gradient takes Omega^-1 and its estimation-scale
  derivatives from the native Cholesky map the objective already
  maintains (verified against the R handle on first use, which stays the
  fallback), so a gradient evaluation no longer calls the `rxSymInvChol`
  closure.

- Swapping a peer model into the shared FOCEi solve pool (the augmented
  outer-gradient model for every analytic gradient, the outer Hessian’s
  probes, the AGQ node model) installs its event-sensitivity shape from
  the registry with a C call. Only the first swap of a model goes
  through R (`rxEventSensLoadModel()`); the shape it installed is read
  back and reused. Before, every swap re-derived it in R, which kept
  every batch boundary on the R side of the derivative passes.
  `.odeSwapInfo()` reports `esInstallC`/`esInstallR`.

- A model containing `mtime()` can be fit again, with every estimation
  method. `etTrans()` materializes the modeled times as `EVID` 10-99
  records (`TIME=0`, `AMT=NA`) and `$dataSav` persisted them, so
  re-translating it for each estimation solve rejected them as doses
  with a missing amount. They are now dropped, and since
  [`rxode2::rxS()`](https://nlmixr2.github.io/rxode2/reference/rxS.html)
  keeps only the mtime variable name, the `mtime()` declarations are
  re-emitted into every generated model so the modeled times survive
  estimation and the mtime variable stays defined. The extra records the
  solve regenerates are also kept out of the fit’s output table and out
  of the `nlme` objective
  ([\#919](https://github.com/nlmixr2/nlmixr2est/issues/919)).

- An `mtime()` whose time depends on an estimated parameter (a boundary
  that moves with a theta or an eta) now contributes to the
  sensitivities. The declaration is loaded into `symengine` as an
  ordinary assignment, so the switch time is differentiated like the
  same branch written in place (`ifelse(t < exp(tsw), ...)`); it used to
  reach `symengine` as a free symbol, which made every derivative
  through the boundary zero – the EBEs for an eta the boundary depends
  on stayed pinned at their initial values, and
  `foceiControl(fast=TRUE)` reported a gradient of exactly `0` for the
  theta.

- A model that declares `mtime(v)` and also assigns `v` as an ordinary
  variable is refused instead of silently using the declared value. The
  declaration is re-emitted at the top of every generated model, so a
  later `mtime()` reading `v` got the declared value where `rxode2`
  gives it the reassigned one.

- `fit$cor` returns `NULL` instead of erroring when the fit has no
  covariance (`covMethod=""`), matching `fit$cov`
  ([\#1038](https://github.com/nlmixr2/nlmixr2est/issues/1038)).

- Fit accessors, the control getters,
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  and [`print()`](https://rdrr.io/r/base/print.html) look items up only
  in the fit environment itself. A fit reloaded by `nlmixr2save` is
  parented on the global environment, so `fit$cov` resolved to
  [`stats::cov`](https://rdrr.io/r/stats/cor.html) (which broke
  [`print()`](https://rdrr.io/r/base/print.html)), `fit$ranef` to
  [`nlme::ranef`](https://rdrr.io/pkg/nlme/man/random.effects.html), and
  `$mixNum`, `$mixList` or `$parHist` to a variable of that name in the
  user’s workspace
  ([\#1038](https://github.com/nlmixr2/nlmixr2est/issues/1038)).

- [`print()`](https://rdrr.io/r/base/print.html) on a fit shows the
  fixed-parameter correlation line again. It was gated on
  `exists("cor", fit$env)`, which is never true for a fit that has not
  been through a save/load round trip, so a strong theta correlation was
  never reported
  ([\#1038](https://github.com/nlmixr2/nlmixr2est/issues/1038)).

- A focei fit of a model whose dosing depends on an eta – `f()`,
  `alag()`, `rate()`, `dur()` – now says so when rxode2’s analytic event
  (“jump”) sensitivities cannot be installed, instead of silently
  returning a fit whose dosing etas never left their initial values
  while their omegas stayed finite. The event-sensitivity mode already
  rides with the cached model bundle; it now also survives a second
  deflate/inflate round trip, and the model bundle records which etas
  enter a dosing expression so the fit can tell a model that needs the
  jumps from one that does not
  ([\#1016](https://github.com/nlmixr2/nlmixr2est/issues/1016)).

- `saemControl(covMethod="sa"|"fim")` keeps its own Omega standard
  errors on a diagonal-Omega model. The variance parameters the analytic
  FIM cannot cover (a non-additive endpoint’s residual error) are still
  taken from the linearized FIM, but that splice replaced the WHOLE
  variance block, so a near-singular residual pair propagated into the
  Omega rows – on a two-endpoint `add()+prop()` / `add()` model
  `om.eta.ka` reported an SE of 560 against an estimate of 1.1, where
  the analytic FIM gives 0.51. A declared Omega block still takes the
  whole block from the linearized FIM, because the Louis score only ever
  sees the diagonal of Omega
  ([\#1022](https://github.com/nlmixr2/nlmixr2est/issues/1022)).

- `saemControl(covMethod="sa"|"fim")` no longer reports a standard error
  for a [`fix()`](https://rdrr.io/r/utils/fix.html)ed additive residual
  error. The SAEM kernel fills an endpoint’s residual slot whether or
  not the value is estimated, so a fixed `add.sd` came back with a
  covariance row – printed as a back-transformed 95% interval on a value
  the fit never estimated – and the remaining parameters were given the
  marginal instead of the conditional information. Found while fixing
  [\#1022](https://github.com/nlmixr2/nlmixr2est/issues/1022).

- `foceiControl(fast=TRUE)` no longer converges to a non-stationary
  point when an external likelihood contribution is registered
  (`nlmixrRegisterLikContrib`, e.g. from `nlmixr2nn`). The analytic
  outer gradient re-derives d(objective)/d(theta) from the model
  sensitivities alone, so a contributor that adds a theta-dependent
  log-likelihood term left the objective right and the gradient wrong.
  It now declines to the finite-difference gradient for a contributor
  that writes back `llik` or `d(LL)/d(eta)`; a pure observer changes
  nothing and stays on the fast path
  ([\#1051](https://github.com/nlmixr2/nlmixr2est/issues/1051)).

- `covMethod="analytic"` judges positive definiteness on the full
  theta + sigma

  - Omega matrix even when only the structural-theta block is installed.
    A submatrix of the inverse of an indefinite observed information can
    look positive definite on its own, so a `covFull = FALSE` fit (or
    `setCov(fit, "analytic")`) could install a covariance derived from a
    point that is not a local minimum
    ([\#1055](https://github.com/nlmixr2/nlmixr2est/issues/1055)).

- A focei fit reports standard errors that match its own covariance
  again. `.foceiInstallFdFullCov()` replaces `$cov` with the full
  theta+omega matrix after the C++ step has already derived `popDf$SE`
  from the native theta-only covariance it discards, so `parFixedDf$SE`
  described a matrix the fit no longer held and a
  [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)
  round trip silently changed the reported SEs. The parameter table is
  now refreshed from the covariance actually installed
  (nlmixr2extra#125).

- [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  works on a fit that already reports the focei (or foce) objective
  function and has no CWRES, instead of stopping with “objective
  function ‘FOCEi’ already present”. `setOfv(fit, "focei")` adds that
  objective function row without the residual columns, so
  `setOfv(fit, "focei")` followed by `addCwres(fit)` – and any
  estimation method that reports the focei objective function of its
  own, such as the `nlmixr2bayes` methods run with `ofv="focei"` – had
  no way to add CWRES at all.
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  now adds the residual columns and leaves the objective function row
  the fit already carries alone. The table step also calculates CWRES
  for any fit whose own objective function is already the focei one,
  since there is no way to add them afterwards.

- The analytic outer Hessian no longer drops to a finite-difference
  Hessian the first time a 3rd-order probe fails to solve. The probes
  run tighter than the fit (1e-12), which is where they fail, so the
  probe tolerance is now loosened a rung at a time
  (`foceiControl(outerOdeRecalcFactor=)`, up to `outerMaxOdeRecalc`
  rungs, never looser than the fit’s own tolerance) and retried before
  falling back – the escalation the inner problem already takes on a bad
  solve (`maxOdeRecalc`). The rungs taken are reported as the fit’s
  `$nHessTolRelax`.

- `foceiControl(fast=)` no longer moves a `maxOuterIterations = 0` fit’s
  ETAs. That fit evaluates the analytic outer gradient once so
  `.foceiGradDirect()` has something to report, and the evaluation ran
  an extra inner optimization pass per subject before the final one;
  under the default warm start (`mceta < 0` keeps the last eta) the
  inner solve converges only to its own tolerance, so the extra pass
  shifted the reported ETAs and everything derived from them. On
  `theo_sd` at `sigdig = 4` the `covMethod = "analytic"` standard errors
  differed by 1.8e-4 relative between `fast = TRUE` and `fast = FALSE`;
  they now agree to 2.7e-12.

- The FOCEi family (`focei`, `foce`, `focep`, `laplace`, `agq`,
  `posthoc`, and their `i`/`m` prefixed variants) now applies the
  M2/M3/M4 censoring correction to a
  [`t()`](https://rdrr.io/r/base/t.html), `cauchy()` or
  [`dnorm()`](https://rdrr.io/r/stats/Normal.html) endpoint instead of
  silently scoring a censored row with its ordinary, uncensored density
  ([\#992](https://github.com/nlmixr2/nlmixr2est/issues/992), completing
  [\#979](https://github.com/nlmixr2/nlmixr2est/issues/979) which
  covered the nlm family only). Such an endpoint is compiled to a scalar
  log-density, which hid the location, scale and degrees of freedom the
  correction needs; the inner model now carries them (together with
  `d(f)/d(eta)` and `d(R)/d(eta)`, so the inner eta gradient is
  corrected as well, not just the objective). A censored
  [`t()`](https://rdrr.io/r/base/t.html)/`cauchy()` fit under these
  methods changes its objective and its parameter estimates, and no
  longer emits the “censoring ignored” note in `$runInfo`. An
  [`ar()`](https://rdrr.io/r/stats/ar.html) endpoint is excluded: its
  reported scale is the marginal, not the conditional, one.

- `foceiControl(fast=TRUE)` now downgrades to `fast=FALSE` for a
  CENSORED log-likelihood endpoint, as the documentation already said it
  did. Both the augmented outer-gradient model and the exact
  second-order inner Hessian differentiate the uncensored log-density,
  which the M2/M3/M4 correction replaces for a censored row; the outer
  gradient already refused such a fit at run time, but the inner Hessian
  did not.

- The persisted FOCEi model cache (`rxUiGet.foceiModelCache()`) now keys
  on the `nlmixr2est` version. That cache lives in rxode2’s user cache
  directory when
  [`rxode2::rxCreateCache()`](https://nlmixr2.github.io/rxode2/reference/rxCreateCache.html)
  has been run, so it survives an upgrade: any release that changes the
  generated inner-model text (the censoring columns above, for one) was
  silently ignored for a model already cached there.

- `est="impmap"`’s inner Hessian (`impGetHessian`), which builds the
  importance-sampling proposal, could read a stale cached `linCmtB()`
  Jacobian on a `linCmt()` model with a non-mu structural theta (a theta
  with no random effect, e.g. `ka` fixed but `V` estimated on log
  scale). Several compiled peer models share one solve pool (`odeSwap`);
  `linCmtB()` caches its Jacobian in a field gated by `rx->ndiff`, a
  process-global that `odeSwapSolveInd()` never restored per peer, so a
  solve could read a Jacobian built for a DIFFERENT peer’s
  structural-parameter set. The resulting proposal was artificially
  wide, which masked a real heavy tail (Pareto k-hat) as healthy rather
  than repairing it. `odeSwapSolveInd()` now restores each peer’s own
  `ndiff` before every solve. That restore is itself a write to a field
  on the single shared solve struct, so `impGetHessian`’s parallel
  per-subject loop (a subject that falls back to the doFD/pred path can
  pick a different peer, and so a different `ndiff`, than a subject
  still on the plain inner path, concurrently) now serializes that
  write-then-solve window whenever the fit has a peer that needs it,
  rather than risk one subject’s solve reading another’s in-flight
  `ndiff`.

- The FOCEi family (`focei`, `foce`, `foi`, `fo`, `posthoc`, `agq`,
  `laplace`) no longer refuses an ordinary population dataset with
  “dataset too large for this mixture model configuration”
  ([\#1010](https://github.com/nlmixr2/nlmixr2est/issues/1010)). The
  per-subject residual variance block `gVid` was sized as
  `nall * (nMix + 1)` squared, but it holds one `nobs_i x nobs_i` matrix
  per subject, so it only needs `sum(nobs_i^2)`. `nall` counts dose (and
  `evid=2`) records as well, and `(sum x)^2` exceeds `sum(x^2)` by
  roughly the number of subjects, so the request was inflated by several
  orders of magnitude; the `> 65535` guard added to turn the resulting
  32-bit overflow into a clean error was therefore rejecting fits that
  need well under a megabyte. The block is now sized from the
  observation counts it is actually indexed by, and the guard is
  replaced by an overflow check on the allocation the setup really
  makes. The per-subject offset accumulators in that setup are now
  `size_t` as well, so a subject with more than 46,340 observations no
  longer wraps its own `nobs_i^2` stride.

- FOCEi’s `geta` block (the per-subject current eta vector) was
  allocated `neta` doubles inside the same setup, but it is indexed once
  per subject – it needs `(neta + 1) * nsub` like the ten per-subject
  eta arrays that follow it. Every subject past the first therefore
  wrote its eta through storage belonging to `gtryEta` (the trial eta of
  the eta-reset/nudge path). Both arrays now get their own block.

- A FOCEi fit of a model with no random effects (`neta == 0`) sized its
  per-subject `thetaGrad` block with `neta * nsub`, which is zero on
  exactly that path, so the block had no storage and the per-record
  log-likelihood array started at the same address. The gradient writes
  ran past the allocation whenever the parameter count times the subject
  count exceeded the event-record count.

- A fit’s per-record `llikObs` came back reversed by subject. Its
  per-subject offsets were a running total taken in the FOCEi setup
  loop’s backwards order, while the array is handed to R as one
  contiguous block in record order, so the first subject was given the
  tail of the buffer. With unequal observation counts the subject
  boundaries did not line up either. The offsets now follow the subject
  order.

- `est="saem"` with `saemControl(nMix > 1)` (mixture SAEM) inverted the
  `propT()`/`powT()` (transformed-basis) vs. plain `prop()`/`pow()`
  (raw-basis) proportional/power error term in the two MSAEM-only E-step
  helpers, `mixObsLoss()` (softmax mixture-component responsibility
  weights) and `mixNaiveClassify()` (chain-init classification)
  ([\#982](https://github.com/nlmixr2/nlmixr2est/issues/982)). Every
  other E-step call site picks the boxCox/yeoJohnson-transformed
  prediction when `propT()`/`powT()` is used and the raw prediction
  otherwise; these two passed the pair in the opposite order, so a
  `propT()`/`powT()` model was scored against the raw prediction and a
  plain `prop()`/`pow()` model against the transformed one, biasing
  mixture-component assignment for any `nMix > 1` fit with a transformed
  residual model. `nMix == 1` fits are unaffected.

- Every NLM-family method (`nlm`, `bobyqa`, `newuoa`, `uobyqa`, `n1qn1`,
  `lbfgsb3c`, `optim`, `nlminb`) silently mis-scored any
  M2/M3/M4-censored normal endpoint, whether or not
  [`ar()`](https://rdrr.io/r/stats/ar.html) was present
  ([\#976](https://github.com/nlmixr2/nlmixr2est/issues/976)). NLM
  forces every normal endpoint through a log-likelihood (`dnorm`) path
  so a single scalar objective can be emitted; that path always set
  `rx_r_ ~ 0` (a full log-density has no separate variance to report),
  but the censoring correction reads `rx_r_` as a real variance, so a
  hardcoded zero corrupted the correction for every censored
  observation. `rx_rll_` (the standard deviation actually used to build
  the log-density) is emitted immediately beforehand in the same branch,
  so it is now squared back into `rx_r_` instead of being discarded.

- Every NLM-family method also silently ignored M2/M3/M4 censoring on a
  [`t()`](https://rdrr.io/r/base/t.html)/`cauchy()` endpoint entirely –
  a censored row was scored with its ordinary (uncensored) density
  ([\#979](https://github.com/nlmixr2/nlmixr2est/issues/979)). Added a
  Student-t/Cauchy CDF-based correction (`doCensT1()`; cauchy is
  Student-t with `nu=1`, so one function covers both) alongside the
  existing normal one. FOCEi/FOCE/AGQ/Laplace and every other
  generalized-likelihood distribution (`pois`, `binom`, `beta`, and so
  on) still silently ignore censoring for now, but a fit now warns when
  that combination is used instead of staying silent.

- The `rx_r_` fix above (`.fixCensRNuLine()`, `R/focei.R`) rebuilt
  `rx_r_` by re-inlining `rx_rll_`’s defining expression, which for a
  transformed `propT()`/`powT()` error model contains the symbol
  `rx_pred_` – a symbol already overwritten with the scalar
  log-likelihood by that point in the same branch, silently corrupting
  the variance for any censored `propT()`/`powT()` endpoint (found by an
  independent Antigravity review). Fixed by referencing the
  already-computed `rx_rll_` variable instead of its expression.

- An [`ar()`](https://rdrr.io/r/stats/ar.html) endpoint’s censoring
  correction now uses a self-consistent marginal (not the exact
  AR(1)-conditional) mean/variance for M2/M3/M4 scoring – a real
  improvement over the previous corrupted state, but still an
  approximation for [`ar()`](https://rdrr.io/r/stats/ar.html)
  specifically; tracked as
  [\#1001](https://github.com/nlmixr2/nlmixr2est/issues/1001).

- `est="saem"` with a `pow()` residual error model (`rmPow`/`rmAddPow`/
  `rmPowLam`/`rmAddPowLam`) never applied the estimated power exponent
  in the E-step’s MCMC-acceptance likelihood – it always scored
  proposals as if the exponent were 1, no matter what the M-step
  estimated ([\#972](https://github.com/nlmixr2/nlmixr2est/issues/972)).
  The M-step’s own objective did use the exponent, so the two steps
  disagreed about what model they were fitting: the power estimate
  collapsed toward 0 while the proportional-SD estimate inflated to
  compensate. The per-observation combined-error-SD builder now applies
  the current power exponent (refreshed from the M-step every iteration,
  not just read once at setup), matching the M-step’s
  `combined1`/`combined2` formulas.

- `est="saem"` scored a censored (M2/M3/M4) observation with the wrong
  sign, the wrong scale, and the untransformed DV, so a censored row’s
  contribution to the chain’s acceptance could drive the fit away from,
  rather than toward, the true parameters
  ([\#876](https://github.com/nlmixr2/nlmixr2est/issues/876)). The
  residual-error M-step also still counted a censored row’s recorded
  LOQ/limit as if it had been measured, biasing the residual SD low
  relative to `focei` on the same data
  ([\#916](https://github.com/nlmixr2/nlmixr2est/issues/916)). Both are
  fixed: the E-step now scores a censored row the way `focei`’s inner
  likelihood does, and the M-step now simulates each censored row’s
  value from the truncated normal implied by the current fit (data
  augmentation, Samson/Lavielle/Mentre 2006) before building the
  residual sum of squares. The truncated-normal draw itself uses the
  same Botev

  2015. minimax-tilting algorithm CWRES’s censored-observation
        simulation already relies on (`censResid.h`’s `truncnorm()`, via
        rxode2’s `rxRmvn`), ported to the seeded per-thread engine this
        file already uses everywhere else, rather than a plain
        inverse-CDF draw – which loses precision once the truncation
        bounds are a few SDs from the mean, the regime a BQL row’s bound
        often sits in.

- `est="npag"`/`est="npb"`’s residual-error moment (`npResidMoments()`)
  counted a censored (M3/M4) observation’s recorded LOQ/limit as if it
  had been measured, the same bug shape as
  [\#916](https://github.com/nlmixr2/nlmixr2est/issues/916) but in the
  nonparametric methods
  ([\#978](https://github.com/nlmixr2/nlmixr2est/issues/978)). For the
  common configuration – one `add()`/`prop()` scale per endpoint, no
  regressor theta – that biased moment is installed as the final
  residual-error estimate with no further optimizer correction, so a
  censored row could badly distort it (an extreme recorded LOQ was
  measured to inflate `est="npag"`’s proportional SD from 0.03 to 14.7,
  and `est="npb"`’s from 0.03 to 8.1). A censored row’s DV is now
  excluded from the moment entirely, matching how the function already
  excludes an endpoint with no defined prediction to take a moment of.
  Excluding the row still leaves the moment a biased-low estimate of the
  true residual variance whenever the data really is censored (the
  variance of a truncated normal is always less than the untruncated
  one), so an endpoint that had any row excluded this way no longer
  takes the direct-install fast path either – it is refined against the
  already censoring-aware ELS objective instead, the same way a
  regressor theta already was.

- `foceiControl(fast=TRUE)` could converge to a different fit than
  `fast=FALSE` when a transform-both-sides (`lnorm`/`boxCox`) endpoint’s
  untransformed prediction was non-positive at some observation – for
  example a depot model’s `TIME==0` row, where the central compartment
  is exactly zero
  ([\#867](https://github.com/nlmixr2/nlmixr2est/issues/867)). rxode2
  floors such a row’s transformed prediction at a constant, so the
  objective is locally flat there, but the analytic (“fast”) outer
  gradient kept differentiating the unclamped expression – not the
  gradient of the objective actually being minimized. Such a subject’s
  analytic gradient contribution is now detected and replaced with the
  same per-subject finite difference already used for a failed augmented
  solve, which differences the objective rxode2 actually evaluates.

- `est="saem"` scored a censored (M2/M3/M4) row on an
  [`ar()`](https://rdrr.io/r/stats/ar.html) endpoint against the
  marginal normal distribution instead of the AR(1) conditional one that
  its uncensored neighbors already used
  ([\#918](https://github.com/nlmixr2/nlmixr2est/issues/918)).
  `arDYFhyp` whitened a discarded copy of the prediction/SD to build the
  uncensored loss, then handed the censored-loss calculation the
  original marginal values. The whitened prediction/SD are now kept and
  passed through, so a BQL row after an AR-active observation is scored
  consistently with the rest of its chain.

- Post-estimation machinery no longer refuses a model whose `ini({})`
  declares prior distributions
  ([\#938](https://github.com/nlmixr2/nlmixr2est/issues/938)). Two
  parts:

  - The `"output"` and `"posthoc"` pseudo-methods now declare
    `nlmixr2Priors = "all"`. Neither estimates anything – they evaluate
    an already-specified model and build its tables – so there is no
    prior they could silently ignore.

  - The internal zero-iteration `est="focei"` re-entries behind
    [`setOfv()`](https://nlmixr2.github.io/nlmixr2est/reference/setOfv.md),
    [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
    and the impmap objective recompute now run with the prior gate
    bypassed (scoped, restored on exit). By the time they run, the
    priors were already accepted or refused by the estimation method
    that produced the fit; refusing again only broke post-processing. A
    user-initiated `est="focei"` on a prior-carrying model is still
    refused.

  This was latent while no estimation method declared prior support; it
  would have broken assembling a finished fit for the first method that
  does.

- The Hessian-based covariance for every NLM-family method (`nlm`,
  `bobyqa`, `newuoa`, `uobyqa`, `n1qn1`, `lbfgsb3c`, `optim`, `nlminb`,
  `nls`) was 4x too large (SEs 2x too large), for both built-in error
  models and custom `ll()` likelihoods.
  [`.nlmFinalizeList()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmFinalizeList.md)
  converted the Hessian to a covariance using the `R = 0.5*Hessian`,
  `cov = 2*solve(R)` convention that is only correct when the Hessian is
  of a `-2*log-likelihood` objective (as FOCEI/FOCE/SAEM/ Laplace/AGQ
  use). NLM-family methods instead optimize a plain `-log-likelihood`,
  so their Hessian already is the observed information; halving then
  doubling compounded into a 4x inflated covariance. Point estimates,
  the objective value, and the log-likelihood were unaffected.

- `est="saem"` with `covMethod="sa"`/`"fim"` reported a nonsense (~1e-6)
  SE for a theta with no random effect (a “phi0” parameter, e.g. a
  covariate-free structural parameter), and on a model mixing
  mu-referenced and non-mu-referenced thetas could attribute the Fisher
  information rows to the wrong parameter names entirely
  ([\#906](https://github.com/nlmixr2/nlmixr2est/issues/906)). The
  stochastic-approximation kernel orders its Fisher information
  `[mu-referenced thetas][non-mu-referenced thetas]`, not `iniDf`/model
  order, and a non-mu-referenced theta’s mu information is a
  pseudo-variance the algorithm decays toward 0 (it is a fixed effect
  carried as a degenerate random effect), which blows up to a near-zero
  SE when inverted in place. The Fisher information block is now read
  out in its actual order, and non-mu-referenced theta rows are dropped
  before inverting and their SE spliced in from the linearized FIM
  instead. The kernel keeps a Fisher information row for a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed theta too, so that drop
  is computed against the FIM’s raw row order rather than a
  fixed-filtered one (a fixed theta ahead of the dropped row previously
  shifted every later position and dropped the wrong one); a model whose
  Fisher information order cannot be verified (a mu-referencing
  covariate, or an old cached fit) now refuses `"sa"`/`"fim"` and falls
  back to the linearized FIM instead of reporting from an unverified
  order.

- `est="saem"` on a
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  model (estimated or `fixed()`) fit at the identity transform instead
  of the declared one
  ([\#914](https://github.com/nlmixr2/nlmixr2est/issues/914)). Two
  compounding defects: the kernel’s working `lambda` was never refreshed
  from the M-step’s `lres`, so every `_powerD()` call used the
  transform’s initial value (1) all fit long, and `transMat` reported
  that same wrong value instead of the fitted/fixed lambda; and the pure
  additive-plus-lambda and proportional/power-plus-lambda residual
  models never zeroed the error component they do not use
  (`bres`/`ares`), leaving it at its nonzero default and corrupting the
  residual SD `g = ares + bres*|f|`. Together these biased theta, BSV,
  and the residual SD (the BSV would collapse and the residual SD would
  inflate to absorb the untransformed data), matching neither the
  declared model nor FOCEi’s fit of the same data. The unzeroed
  component defect also affected the plain (non-`boxCox`/`yeoJohnson`)
  pure power error model `pow()` with no `add()`/`prop()` term, which
  shares the same fix.

- SAEM’s analytic Fisher information (`covMethod="fim"`/`"sa"`) had
  exactly one residual slot no matter how many endpoints a model
  declared, so a multi-endpoint fit’s residual score/Hessian always came
  from whichever endpoint the internal loop happened to process last,
  divided by the *first* endpoint’s residual variance
  ([\#893](https://github.com/nlmixr2/nlmixr2est/issues/893)). Because
  that slot is coupled to the fixed-effect/BSV block through the full
  Fisher information matrix, this corrupted the reported theta and Omega
  standard errors for any multi-endpoint `fim`/`sa` fit, not just the
  (previously unreported) residual SE. The analytic FIM now carries one
  residual slot per endpoint; a pure additive endpoint gets a real
  entry, and any other endpoint’s slot is held at exactly zero and
  dropped before the matrix is inverted, falling back to the linearized
  FIM for that endpoint’s residual SE as before.

- `calc.COV()`‘s `covFull` residual-variance block (`saemix`
  `func_FIM.R` `blocB`) is now masked to the endpoint each residual
  parameter belongs to
  ([\#904](https://github.com/nlmixr2/nlmixr2est/issues/904)). For a
  multi-endpoint SAEM model with separate residuals per endpoint, every
  residual parameter’s `dVi/d(param)` previously spanned all endpoints’
  observation rows instead of only its own, so the reported residual
  standard errors were wrong. Single-endpoint models, including combined
  `add()+prop()`, were unaffected.

- `est="saem"`’s E-step (the simulated chain and mixture
  responsibilities) now honors `saemControl(addProp=)` instead of always
  forming the combined-error SD as `a + b*|f|` (`combined1`)
  ([\#912](https://github.com/nlmixr2/nlmixr2est/issues/912)). The
  M-step objective already branched on `addProp`, so a `combined2`
  endpoint (`a + b*f` combined as `sqrt(a^2+b^2*f^2)`, the default) was
  simulated under the wrong SD: the chain targeted a different posterior
  than the one being estimated. Only `addProp="combined2"` (or
  model-declared `combined2()`) fits with both an additive and a
  proportional/power term move; `combined1` fits are bit-for-bit
  unchanged since that branch’s formula did not change.

- `est="saem"`’s M-step objective for a plain `add()+pow()` endpoint (no
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md))
  formed the `combined2` residual SD as `a^2+b^2*f^(2*pw)` and used it
  directly in place of the SD, missing the
  [`sqrt()`](https://rdrr.io/r/base/MathFun.html) every sibling combined
  objective (`add()+prop()`, and
  `add()+pow()+boxCox()`/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md))
  applies. Found while auditing the `addProp` branches for the E-step
  fix above; only a plain `add()+pow()` endpoint under the default
  `addProp="combined2"` was affected.

- `"indLin"` is no longer excluded from the ODE-method fallback
  candidates a post-fit table/residual solve tries when the fit’s own
  ODE method is neither `"dop853"`, `"liblsoda"`, nor `"lsoda"`
  ([\#858](https://github.com/nlmixr2/nlmixr2est/issues/858)).
  rxode2/#1183-#1185 restored `indLin()`/matrix-exponential correctness,
  which was the reason for the exclusion.

### Internal

- The SAEM `predOnly` model (used for residuals, tables and the
  covariance step) no longer emits a THETA/ETA alias assignment that
  exactly duplicates one the mu-reference replacement block already
  emitted. These were trailing dead stores that rxode2 repeated in both
  `dydt` and `calc_lhs`; the emitted model, its solve column layout, and
  every value it produces are unchanged.

- [`getBaseSimModelFit()`](https://nlmixr2.github.io/nlmixr2est/reference/getBaseSimModelFit.md)
  for the focei family (`focei`, `foce`, `focep`, `fo`, `foi`,
  `posthoc`) no longer does three times the work for the same answer.
  The method built a `predOnly`-based simulation model expression and
  then discarded it, and called
  [`getBaseSimModelFit.default()`](https://nlmixr2.github.io/nlmixr2est/reference/getBaseSimModelFit.md)
  twice – once with the result thrown away – so lowering a focei fit to
  a simulation model lowered it three times, one of those through a
  `rxNorm()` of the focei `predOnly` model. These methods are now
  aliases of the default, which is what they already amounted to.

- [`rxode2::rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  on a fit no longer re-derives the model on every call
  (nlmixr2/rxode2#1289). Each call used to lower the fit to an rxode2
  simulation model *and* re-run the pre-process hooks to build
  `$simInfo`; for an ODE model that was most of the ~0.1 s per call, and
  it grew process memory by a couple of MB per call that neither
  [`gc()`](https://rdrr.io/r/base/gc.html) nor
  [`rxode2::rxUnloadAll()`](https://nlmixr2.github.io/rxode2/reference/rxUnloadAll.html)
  gave back, so simulating from a fit in a loop eventually exhausted
  memory. The lowered simulation model is now cached (keyed on the
  fitted model itself, so a piped or refit model gets its own; set
  `options(nlmixr2.simModelCache = FALSE)` to disable), and `$simInfo`
  is only derived when the simulation actually uses the model’s
  uncertainty – which a plain `rxSolve(fit, events)` does not. On the
  issue’s reprex (one-compartment ODE fit of `theo_sd`) repeated
  `rxSolve(fit, ev)` went from 0.106 s and +2.0 MB per call to 0.008 s
  and no measurable growth; the solved results are unchanged, seed for
  seed.

- A covariate whose value is carried on the model in
  [`rxode2::rxForcedPars()`](https://nlmixr2.github.io/rxode2/reference/rxForcedPars.html)
  is no longer required to be a column of the data. Such a covariate is
  supplied by the model itself, so demanding it from the data rejected a
  well-specified fit and forced the caller to add a placeholder column.
  This is the same rule rxode2 applies when resolving solve parameters,
  and it lets a model own parameters the user never sees – for example
  neural-network weights.

- [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) on a
  fit now calls
  [`rxode2::.iniHandleLine()`](https://nlmixr2.github.io/rxode2/reference/dot-iniHandleLine.html)
  rather than the
  [`rxode2::.iniHandleFixOrUnfix()`](https://nlmixr2.github.io/rxode2/reference/dot-iniHandleLine.html)
  alias for it. They are the same function; this was the last caller of
  the old name anywhere in the ecosystem, so rxode2 can now drop it
  (nlmixr2/rxode2#1250).

- `est="npb"`’s Gibbs sampler
  (support-point/stick-breaking/mixture-proportion draws) and the shared
  `npbSampleMixProbs()` mixture Dirichlet step now draw from rxode2’s
  per-thread threefry engine instead of R’s own RNG
  (`R::rnorm`/`R::unif_rand`/`R::rbeta`/`R::rgamma`, seeded via an
  R-level [`set.seed()`](https://rdrr.io/r/base/Random.html) call). A
  distribution the engine does not cover directly (Beta, Gamma) is drawn
  by inverse-CDF from a threefry uniform, the same technique already
  used for `est="impmap"`’s chi-square proposal scale. This is the
  convention every other estimation method already follows, and it means
  `npbControl(seed=)` reproducibility no longer depends on R’s ambient
  RNG state; a fit’s exact draws (and so its reported values, given the
  same seed) change as a result.

## nlmixr2est 7.0.2

CRAN release: 2026-08-04

### Breaking changes

- `est="vae"`: naming a covariate in `vaeControl(shapes=)` now also
  **limits the search to it**. The list form gained a `fixCov` element
  defaulting to `TRUE`, so `shapes = list(WT = "power")` searches `WT`
  and nothing else, where previously it searched every covariate with
  `WT` restricted to `"power"`. Add `fixCov = FALSE` to restore the old
  meaning. Excluded covariates are listed in `$runInfo`. A character
  vector (`shapes = c("power", "lin")`) names no covariate and is
  unaffected.

- Dropped the `qs2` dependency (and with it `stringfish`, which no
  longer loads against RcppParallel \>= 6.0.0): the focei model disk
  cache now uses RDS files and compressed fit components use base R
  serialization
  ([`rxode2::rxGetDefaultSerialize()`](https://nlmixr2.github.io/rxode2/reference/rxGetDefaultSerialize.html),
  “bzip2” by default). Old fits holding qs2-serialized components can
  still be read when the `qs2` package is installed; otherwise accessing
  them warns and returns `NULL`. Requires rxode2 (\>= 5.1.5) for
  `rxDeserialize()`.

### New features

- The **mu-referenced FOCEi family is experimental**. `est = "mfocei"`,
  `"ifocei"`, `"mfoce"`, `"ifoce"`, `"mfocep"`, `"ifocep"`, `"magq"`,
  `"iagq"`, `"mlaplace"`, `"ilaplace"` and their `fast=TRUE` siblings
  (`"mfoceif"` and relatives) are research methods. They are not
  validated to the standard of the established estimation methods, their
  results should not be relied on without independent checking, and
  their interface and defaults may change or be withdrawn in a future
  release without a deprecation cycle.

  - The same machinery is reachable from the ordinary methods with
    `foceiControl(muModel=)` (`"lin"` or `"irls"`, default `"none"`),
    which is where it will continue to live.

- The default `sigdig` is now `3` (was `4`) for every estimation method
  except `est="nls"`. `sigdig` drives the ODE solver tolerances as
  `rtol = 10^-sigdig` and `atol = 10^(-sigdig-3)`, so the default solve
  is now `rtol = 1e-3`, `atol = 1e-6` – what most open-source ODE
  solvers default to, and still tighter than the precision the optimizer
  targets. Fits are faster. Pass `sigdig = 4` to any control function to
  restore the previous tolerances.

  - `est="nls"` keeps `sigdig = 4`: its Levenberg-Marquardt step is
    sensitive to solver noise, and it already requests a solve three
    orders tighter than the optimizer target.

  - The optimizer tolerances that are tuned values rather than the
    `10^-sigdig` formula (`est="nlm"`, `est="nlme"`) stay anchored at
    `sigdig = 4`, so at the new default they also sit one order looser.

  - **Printed parameter tables now show 3 significant digits** rather
    than 4. `sigdigTable` follows `sigdig` when it is not set
    explicitly, and that coupling is deliberate: a fit converged to
    about 3 digits should not report 4. Set `sigdigTable = 4` to keep
    the previous output.

- Importance-sampling EM (`est="imp"` / `"impmap"` / `"qrpem"`): the
  proposal density is adapted **per subject** rather than by one global
  setting, and a diagnostic is reported that can tell when it matters.

  - The proposal scale is adapted from the second iteration on. The
    first iteration normalizes its weights against the starting mode,
    which is not yet a meaningful reference, so its coverage statistic
    reads far worse than the truth and would otherwise inflate the
    proposal for the whole fit.

  - `fit$env$impPsisK` gives a **Pareto k-hat** per subject – the tail
    index of that subject’s importance weights. `k > 0.7` means those
    weights have infinite variance and that subject’s contribution is
    untrustworthy. This is worth checking because the two statistics
    already reported cannot detect the problem: `xi` (NONMEM’s `IACCEPT`
    quantity) and the Kish effective sample size are both means over
    samples drawn *from* the proposal, so neither sees a tail the
    proposal rarely visits. On plain theophylline, two of twelve
    subjects have k-hat of 2.60 and 1.28 while `xi` reads ~0.97 and the
    effective-sample fraction ~0.99 for those same subjects.

  - `impmapControl(df=)` switches the proposal from a multivariate
    normal to a multivariate **t** (NONMEM `DF`). This is the remedy for
    a bad k-hat, because it changes the proposal’s *tails* rather than
    its width, and tail weight is what decides whether the weights are
    well behaved. More samples does not help – boosting a failing
    subject tenfold moved its k-hat from 0.76 to 3.28 – whereas
    `df = 20` cleared every failing subject for 0.25% of the effective
    sample size.

  - `impmapControl(isample=)` additionally accepts one count **per
    subject**.

  - `impmapControl(gammaMethod=)` selects how the proposal scale is
    adapted: one shared value, or per subject two-sided toward `iaccept`
    on that subject’s own `xi` (NONMEM’s rule). `"auto"`, the default,
    uses the per-subject law only for models that are not transformably
    normal, since `gamma = 1` is already efficient when the individual
    posterior is close to Gaussian.

  - `impmapControl(auto=)` is NONMEM’s `AUTO=1`: choose `df`, `isample`
    and `iaccept` per subject. **It defaults to `TRUE`.** It escalates
    `df` only for subjects whose k-hat says they need it, leaving the
    rest on the cheaper Gaussian, and shifts sample budget from
    data-rich subjects to difficult ones. Measured on theophylline
    against a high-accuracy reference, it takes the worst k-hat from
    2.44 to 0.49 and improves `Omega` accuracy about 20%, for about 19%
    more Monte-Carlo noise on the objective; infinite-variance weights
    are a correctness problem whose error is unbounded in the worst
    case, while the added noise is bounded and measurable. Set
    `auto = FALSE` for the un-adapted behaviour, which is the better
    choice when `fit$env$impPsisK` is already comfortably below 0.7
    everywhere and the tightest possible objective is wanted.

  Note NONMEM does not publish the values its `AUTO=1` uses; only the
  `nobs < neta` trigger and `IACCEPT ~ 0.2` are documented. The concrete
  numbers here (`df = 30`, the k-hat thresholds, the sample-budget rule)
  are nlmixr2’s own, tuned on the measurements above.

- Importance-sampling EM: the `covMethod="imp"` covariance is now
  evaluated at the proposal the fit actually converged on, rather than
  at the control’s initial `gamma` with a Gaussian proposal.

- Importance-sampling EM: `$runInfo` now names which sampling-efficiency
  statistic a fit is reporting, and states that `xi` and the Kish
  effective-sample fraction are not comparable with each other.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  gains `outerMaxOdeRecalc`, `outerOdeRecalcFactor` and
  `outerStickyRecalcN`, which loosen ODE tolerances and retry the
  analytic outer (augmented sensitivity) solve for a single subject that
  fails at the requested tolerance. Previously one subject’s failed
  augmented solve dropped the whole gradient to finite differences; now
  that subject can still contribute an analytic gradient, which is
  generally more accurate than the FD approximation. The loosening is
  per subject, so it is safe under the parallel outer solve, and it is
  tracked separately from the inner problem’s
  `maxOdeRecalc`/`odeRecalcFactor`/`stickyRecalcN` – a fit may loosen
  one and not the other, and the warning names whichever applied.

- `est="vae"`: `vaeControl(shapes=)` list elements are now dispatched
  individually, so the covariate-named and `list(var=, covar=, shapes=)`
  forms can be mixed in one list. A named element is exact shorthand for
  the covariate-wide rule, and a shape value of `TRUE` means “eligible,
  default shapes” – which is how a categorical covariate is named, since
  it takes no parameterization:

  ``` r

  vaeControl(shapes = list(list(var = "cl", covar = "WT", shapes = "power"),
                           SEX = TRUE))
  ```

  This is also how a covariate is restricted to particular parameters
  without writing the effect into the model: a `var`+`covar` rule makes
  only that pair eligible.

- The `est="vae"` automatic covariate search gained a `"hockey"` shape,
  a two-armed piecewise-linear relationship knotted at the covariate’s
  centering value and written as

  ``` r

  ka <- exp(tka + beta.tka.WT.hockey.low * (WT <  70.5) * (WT - 70.5)
                + beta.tka.WT.hockey.hi  * (WT >= 70.5) * (WT - 70.5)
                + eta.ka)
  ```

  It is continuous at the knot, so the structural theta keeps its
  meaning as the parameter value there. Both arms enter or neither does,
  and hockey competes with the covariate’s other shapes for the same
  slot, so a parameter never carries two parameterizations of one
  covariate. It costs two coefficients against a linear shape’s one, so
  BICc only takes it when the bend earns its keep. `"hockey"` is part of
  the default `shapes=`; name `shapes=` without it to opt out. A
  covariate with fewer than `catCutoff` of the subjects on one side of
  the knot is skipped, with a note in `$runInfo` – reachable only with a
  `covCenter=` override, since the median splits the subjects in half.

  A hockey stick you write yourself already worked and is unchanged:
  each arm is independently a mu2 reference, so
  `vaeControl(pinCovariates=TRUE)` (the default) keeps your model text
  and coefficient names exactly as written.

- `L0Learn` moved from `Suggests` to `Imports`. The covariate search
  already errored rather than fall back when it needed `L0Learn` and the
  package was absent, so it was effectively required; making that
  explicit removes the failure mode.

- The covariate coefficients `est="vae"` injects after covariate
  selection are now named with `.` separators instead of `_`:
  `beta.tka.WT.lin` rather than `beta_tka_WT_lin`. This matches the
  separator the rest of `nlmixr2` uses for generated and conventional
  parameter names (`eta.cl`, `add.sd`, `prop.sd`). A categorical
  coefficient is built from the covariate and its level directly
  (`beta.tka.SEX.M`), so the separator is consistent there too.
  Coefficients you write yourself are untouched – with
  `vaeControl(pinCovariates=TRUE)` (the default) the model keeps your
  names exactly as written.

- The `est="vae"` automatic covariate search now explores several
  parameterizations (“shapes”) of each covariate rather than the single
  hard-coded `log(cov/mean)` form. `vaeControl(shapes=)` takes the same
  vocabulary as `nlmixr2scm::runSCM()` – `"power"`
  (`beta*log(COV/ctr)`), `"lin"` (`beta*(COV - ctr)`), `"log"`
  (`beta*log(COV)`), `"identity"` (`beta*COV`) – plus a new `"center"`
  (`beta*(COV/ctr)`). At most one shape of a covariate may enter a given
  parameter, as in a stepwise covariate search. `shapes=` also accepts a
  list named by covariate, or a list of `list(var=, covar=, shapes=)`
  items restricting a single parameter/covariate pair; which covariates
  are searched is still governed by `pinCovariates`. Because the
  selection objective is a least-squares fit with a free intercept,
  `"power"` and `"log"` span the same model, as do `"lin"`, `"identity"`
  and `"center"`; the search chooses between the two families and
  `shapes=` chooses how the winner is written back, with the coefficient
  and the structural parameter adjusted together so the prediction is
  unchanged.

- `est="vae"` gains `vaeControl(covCenterType=)` (`"median"`, the new
  default, or `"mean"`), `vaeControl(covCenter=)` for per-covariate
  centering values such as `c(WT = 70)`, and `vaeControl(catCutoff=)`.

- The `est="vae"` covariate search now considers factor and character
  data columns, which were previously dropped without comment. Each
  becomes a set of 0/1 indicators against the most frequent level per
  subject, with levels held by fewer than `catCutoff` (default 5%) of
  subjects lumped into that reference. Several levels of one factor may
  enter a parameter together; only alternate shapes of one covariate are
  mutually exclusive.

- [`vaeCovariates()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeCovariates.md)
  now returns one row per candidate search column, adding `raw`,
  `shape`, `level` and `group` columns, and takes the same `shapes`,
  `covCenterType`, `covCenter` and `catCutoff` arguments as the fit.

  Together these change the default `est="vae"` covariate search: more
  candidate forms are considered and centering moves from the mean to
  the median, so selected covariates and estimates may differ from
  7.0.1. Setting `vaeControl(shapes="power", covCenterType="mean")`
  reproduces the previous search.

- `vaeControl(covSelectMaxExact=)` is now measured in bits of
  feasible-support space
  (`sum over covariates of log2(1 + shapes tried)`) rather than a plain
  candidate count, so the exact branch-and-bound keeps the same
  worst-case node budget whether a covariate carries one shape or
  several. With a single shape per covariate the setting means exactly
  what it did before. The default stays `17`: re-measuring with
  `tools/benchVaeCovSelect.R` puts the exact-vs-L0Learn crossover at
  roughly 16 bits in BOTH regimes (one shape per covariate and two),
  which is what makes a single threshold in these units meaningful.

- The variational inference method previously called `est="advi"` is now
  two methods, `est="emvi"` (variational EM) and `est="fbvi"` (full
  Bayes), sharing a shared control –
  [`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  with
  [`fbviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/fbviControl.md)
  as its thin wrapper, the way
  [`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md)/[`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md)
  already work (was `adviControl()`). The old name was wrong on both
  halves: there is no automatic differentiation in the implementation
  (the gradients come from the FOCEi forward sensitivities), and the
  default mode was never the published algorithm but a variational-EM
  hybrid. The two modes were previously selected by `pointEstimate=`,
  which is kept but now defaults to whichever the chosen `est` implies;
  `est` wins over a contradicting value and says so. `covMethod="advi"`
  is likewise now `covMethod="vi"`. `est="advi"` never appeared in a
  released version, so no deprecation shim is provided.

- `est="vae"` and `est="emvi"` now estimate the omega off-diagonals of a
  correlated random-effect block (`eta.cl + eta.v ~ c(0.1, 0.01, 0.1)`),
  like `saem` and the `focei` family. Both previously kept only the
  variances and reported the ini correlation unchanged. The estimated
  block appears in `fit$omega` and in the updated model’s
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html). Only
  the declared off-diagonals are estimated – a diagonal model is
  unchanged, and `est="fbvi"` (full Bayes) errors on a correlated block
  rather than silently dropping it.

- `est="vae"` gains `vaeControl(covSelectMethod=)` and
  `vaeControl(covSelectMaxExact=)`, which make covariate selection
  practical on large candidate sets. The exact branch-and-bound blows up
  past a few dozen covariates (a single 30-covariate latent dimension
  takes ~43s, and the M-step runs one per dimension per iteration). With
  the suggested `L0Learn` package installed, `covSelectMethod="auto"`
  (the default) has `L0Learn` propose candidate supports for any latent
  dimension holding at least `covSelectMaxExact` (default 17, the
  measured wall-clock crossover) candidates, counted after
  `pinCovariates` trimming. Those are candidates only: each is scored
  with the same exact `RSS/omega + penalty*|S|` objective, the same OLS
  and the same tie-break the branch-and-bound uses, then improved by an
  add/drop/swap local search – so `L0Learn`’s own objective and scaling
  cannot shift a selection. Below the threshold the search stays exact
  and unchanged. When the exact search would be impractical but
  `L0Learn` is not installed, the fit errors rather than run it
  silently; `covSelectMaxExact = Inf` forces the exact branch-and-bound
  everywhere. A fit that used the approximate search says so in
  `$runInfo` and records it in `fit$vae$covSelectMethodUsed`.

- `est="vae"` gains `vaeControl(nonMuTheta="grad")`, which estimates a
  structural population `theta` with no random effect using the exact
  analytic outer gradient (the machinery behind
  `foceiControl(fast=TRUE)`) rather than the bounded `bobyqa` regression
  `nonMuTheta="regress"` uses: one augmented sensitivity solve per
  M-step replaces the derivative-free sweep. Both modes target the same
  (full outer) objective, so this is an optimizer change: on `theo_sd`
  with a non-mu-referenced `tv` it reaches a slightly better objective
  than `"regress"` and lands within 0.0005 of the FOCEi
  maximum-likelihood value. It is chosen for that accuracy, not for
  speed – it runs slower than `"regress"` (1.47x with one non-mu theta,
  1.13x with three). It covers a conditionally Gaussian model and a
  single non-Gaussian (`ll()`/generalized) endpoint, which
  differentiates the log-density directly. A model outside analytic
  scope (`linCmt()`, IOV, `fo`, a multi-endpoint or censored `ll()`
  model) reverts to `"regress"` with a note in `$runInfo`.

- `est="vae"` `residOptimize="twoStage"` now applies to a log-likelihood
  (`ll()`) or generalized endpoint. Stage two eligibility was “the
  parameter has a slot in the error-parameter vector”, and such a model
  has none, so stage two never ran and `"twoStage"` silently behaved
  like the experimental joint `"optimize"` solve. Eligibility is now
  decided per parameter – an error parameter (as before), OR a parameter
  no `d/dt()` right-hand side, initial condition or dosing modifier can
  reach – so a theta read only by the log-density is optimized in its
  own frozen-ODE block as intended. A multi-endpoint model with one
  Gaussian and one `ll()` endpoint gets both its error parameter and its
  log-density-only theta into stage two.

- The `est="vae"` ELBO now includes the transform-both-sides Jacobian,
  so a model with
  `lnorm()`/[`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  reports its objective on the DV scale – matching what `est="focei"`
  already does – instead of the transformed scale. No effect on a model
  without a both-sides transform.

- `est="vae"`’s non-mu theta M-step (both `nonMuTheta="regress"` and
  `"grad"`) now optimizes the FULL outer objective – the Laplace
  determinant, `0.5*log|Omega^-1|` and the transform-both-sides Jacobian
  – rather than the joint likelihood at frozen encoder etas. Every
  mu-referenced theta is held at its current M-step value, so the two
  modes now differ only in optimizer (exact analytic gradient vs
  derivative-free `bobyqa`) and are directly comparable. On `theo_sd`
  with a non-mu `tv` this moves `"regress"` from 3.4175 to 3.4324
  against a FOCEi maximum-likelihood value of 3.4299.

- Fixed `est="vae"` diverging when a structural `theta` with no random
  effect had no
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) bounds.
  With infinite bounds nothing constrained the non-mu theta M-step, and
  a parameter whose likelihood is flat in one direction ran away (an
  unbounded `tv` on `theo_sd` reached ~1e68). An unbounded such theta
  now falls back to a generous finite window around its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  estimate, chosen wide enough not to bind at a sane optimum; a user
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) bound
  still wins. The unbounded model now converges to the same value as the
  bounded one (`tv` 3.4324 for `nonMuTheta="regress"`, 3.4294 for
  `"grad"`, against a FOCEi maximum-likelihood value of 3.4293).

- `est="vae"` gains `vaeControl(residRhoend=)`, the convergence
  tolerance of the bounded optimizer that estimates the residual
  parameters (defaults to `rhoend`). Worth setting separately because
  that step runs with the ODE frozen, so tightening it is far cheaper
  than tightening `rhoend`, which also tightens the structural
  regression.

- `est="vae"` gains an experimental
  `vaeControl(residOptimize="twoStage")`, which estimates the
  residual-error parameters by block coordinate descent: the
  non-mu-referenced structural thetas first (driven by `dv - f`), then
  the residual parameters alone against the extended least-squares
  objective over the cached `(y, f)` pairs, needing no ODE re-solve. It
  is the only path that can estimate an error model with no closed form,
  and it beats the moment estimator on both additive (131.79 vs 131.81)
  and combined (121.03 vs 122.47) `theo_sd` fits. It is now the DEFAULT,
  so an `est="vae"` fit with a residual-error parameter changes;
  `residOptimize="moment"` restores the previous estimator. It is also
  the only path that estimates an error model with no closed form.
  `pow()` and `lnorm()` residuals were previously classified “other” and
  left SILENTLY at their
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) values
  – on `theo_sd`, `pow(prop.err, pw)` returned 0.300/0.800 unchanged
  (objective 154.4 against 134.8 estimated) and `lnorm(add.err)`
  returned 0.500 unchanged (objective 26163 against 849). A
  transform-both-sides
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)/[`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda was frozen the same way and is now estimated too, bounded to
  `(-2, 2)` (`boxCox` 181.6 -\> 43.1, `yeoJohnson` 131.8 -\> 108.4,
  `boxCox` 181.6 -\> -29.2 on `theo_sd`). Residual scale parameters are
  also floored strictly above zero, since the likelihood’s zero-variance
  floor (`r == 0 -> r = 1`) would otherwise make a collapsed residual
  look attractive to the optimizer.

- `est="vae"` gains `vaeControl(sigma0Interp=)` for how `sigma0` becomes
  the encoder’s initial posterior spread. `"sd"` (default) makes the
  initial posterior SD `sigma0`, as documented; `"reference"` makes it
  `sigma0` squared, reproducing the reference implementation (which
  documents `sigma0` as a standard deviation, so its squaring appears
  unintended).

- `est="vae"`’s encoder is now conditioned on the covariates, as in
  Rohleff et al. (2025), which concatenates them to the LSTM’s final
  hidden state before the head that emits the posterior
  (`torch.cat((hidden[-1], covariates), dim=1)`). The covariates were
  previously not passed to the encoder at all, so the approximate
  posterior could not express a covariate relationship and the covariate
  M-step had a weaker signal to read off the posterior means. Fixing it
  moves the neonatal case study’s covariate estimates close to the
  reference’s (`kin ~ GA` 3.51 against its 3.45, previously 2.45) and
  removes a spurious effect. This changes the results of any `est="vae"`
  fit on a model with covariates.

- `est="vae"` gains `vaeControl(gammaSeries=)`, selecting the decaying
  step-size series used in the smoothing phase: `"reference"` (default)
  `1/(iter - gammaIter)`, the textbook Kuhn-Lavielle series the
  reference uses, or `"saem"` `1/(1 + iter - gammaIter)`, the
  continuation form
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  uses (its decay starts at `1/2` rather than repeating a gain of 1).

- `est="vae"` aligns three more details with Rohleff et al. (2025): the
  smoothing gain is now `1/(iter - gammaIter)` (it was
  `1/(1 + iter - gammaIter)`, smoothing a step harder than the reference
  throughout the tail); new `vaeControl(omegaUpdate="suffStat")`
  (default) forms the population variances from the EMA sufficient
  statistics and assigns them instead of blending them a second time at
  the M-step gain (`omega` only – the residual error is still smoothed
  on the SD scale, a documented remaining difference); and new
  `vaeControl(inputScale="reference")` (default) computes the
  encoder-input centering/scaling across the whole padded observation
  matrix as the reference does, rather than over the observed values
  only – on a ragged dataset the two differ materially (neonatal SD 1582
  vs 506). `omegaUpdate="blend"` and `inputScale="observed"` restore the
  previous behavior.

- `est="vae"` covariate selection now regresses the SAEM sufficient
  statistic (an exponential moving average of the posterior means)
  rather than the current posterior means, matching Rohleff et
  al. (2025); `vaeControl(covSelectSmooth=)` restores the previous
  behavior. The effect is small in practice, since the M-step gain is 1
  until `gammaIter`.

- `est="vae"` gains `vaeControl(mStepObjective=)`, selecting the
  objective the M-step for a structural theta with no random effect is
  optimized against: `"outer"` (default) uses the full FOCEi outer
  objective (the frozen-eta joint likelihood plus the Laplace
  determinant, `0.5*log|Omega^-1|` and the transform Jacobian), while
  `"elbo"` reproduces the plain variational bound of Rohleff et
  al. (2025). The default is a deliberate deviation from the reference:
  the Laplace term is what makes an analytic gradient available for
  those parameters (the gradient differentiates the marginal
  likelihood), so under `"elbo"` `nonMuTheta="grad"` is downgraded to
  `"regress"` with a note in `$runInfo`. The deviation is confined to
  that M-step – it does not touch the encoder, the ELBO training step or
  the covariate-selection criterion – so a model whose structural
  parameters are all mu-referenced fits identically under either
  setting.

- `est="vae"` gains `vaeControl(pinCovariates=)` (default `TRUE`) to
  respect the covariates already written in the model. When the model
  declares covariate effects, the automatic BICc covariate search is
  restricted to those covariate/parameter pairs – it may still drop a
  declared covariate, but never adds one on a parameter the model did
  not specify – and the original model is updated with the estimates,
  writing a dropped covariate’s coefficient as `0`. A declared covariate
  that cannot be searched (time-varying, or a raw-linear form on a
  continuous covariate) is estimated in place by the regress M-step.
  With `pinCovariates=FALSE` a model’s declared covariates are estimated
  in place and the search is turned off; with no declared covariates the
  full search runs. Each case is noted in `$runInfo`. (Time-varying
  covariates are still reported as excluded from the search regardless
  of the setting.)

- `est="vae"` now honors mu2/mu3 (algebraic/centered) covariate
  references, like `saem` and the mu-focei family, via
  `vaeControl(muRefCovAlg=)` (default `TRUE`). A centered covariate such
  as `wt.cl*(WT/70)` or `wt.cl*log(WT/70)` is evaluated into an internal
  linear `nlmixrMuDerCov#` column – the centering is carried by the
  mu2/mu3 data rather than re-applied by the VAE covariate search – so
  it can be pinned and selected like any other covariate; the original
  expression is restored in the reported model.

- The `est="vae"` covariate search no longer adds its own centering on
  top of the model’s. A pinned covariate is searched at its MODEL value
  (the centering the model specifies – typically already applied by
  mu2/mu3 referencing – is retained), so the structural theta is the
  model’s intercept directly. A `0`/`1` indicator covariate
  (e.g. `SEXF`) is never centered, since it is already in its natural
  parameterization; other categorical covariates remain mean-centered
  and continuous ones remain `log(cov/mean)`.

- The optimization `sigdig` now sets both the ODE solver tolerances and
  every estimation method’s optimizer convergence tolerance with one
  consistent formula, so the optimizer converges to exactly the
  precision the solve supports. The ODE `rtol` exponent IS `sigdig` and
  `atol` sits three orders below – `rtol = 10^-sigdig`,
  `atol = 10^(-sigdig-3)` – the same for every solver (stiff, non-stiff,
  auto-switching); the sensitivity (`atolSens`/`rtolSens`) solves match
  the main solve (the outer gradient and covariance are built from them,
  so a looser sensitivity tolerance would degrade analytic
  gradient/covariance accuracy), while steady-state (`ssAtol`/`ssRtol`)
  solves run one order looser. Every optimizer’s convergence tolerance
  is `10^-sigdig` to match (`n1qn1` `epsilon`;
  `bobyqa`/`newuoa`/`uobyqa` `rhoend`; `nlminb` `rel.tol`/`x.tol`;
  `lbfgsb3c`/`optim` `factr` as `10^-sigdig/eps`; the FOCEi outer
  optimizer; `saem`’s inner residual `tol`; the standalone `nlm` and
  `optim`). At the default `sigdig = 4` this is ODE
  `atol = 1e-7, rtol = 1e-4` and optimizer tolerance `1e-4` (previously
  a symmetric ODE `5e-7` with optimizer `1e-5`). `sigdig` is routed
  through all of focei/foce/fo/laplace, saem, emvi/fbvi, vae, nlme, nls,
  and the nlm family. `est="nls"` keeps a tighter ODE (three orders
  below the shared target) because its Levenberg-Marquardt step is
  sensitive to solver noise. An explicit `atol`/`rtol` passed through
  `rxControl` still overrides the `sigdig`-derived value.

- The default `sigdig` is now `4` for every estimation method. The FOCE
  family (`foce`/`fo`/`foi`/`focep`), `agq`/`laplace`, `impmap`,
  `posthoc`, and the mu-referenced / IRLS variants previously defaulted
  to `sigdig = 3`; with `sigdig` now driving the ODE tolerances, that
  inconsistency solved those methods a decimal looser than `focei`. A
  single default keeps every method at `rtol = 1e-4`.

- Added sugar aliases for the
  [`optim()`](https://rdrr.io/r/stats/optim.html) methods so
  `est = "neldermead"`, `"bfgs"`, `"cg"`, `"lbfgsb"`, `"sann"` and
  `"brent"` stand in for `est = "optim"` with
  `optimControl(method = ...)`. Any other
  [`optimControl()`](https://nlmixr2.github.io/nlmixr2est/reference/optimControl.md)
  options still apply; the alias only sets the method (and its
  bounded/unbounded handling, so `"brent"`/`"lbfgsb"` honor bounds).

- The inner bounded-`bobyqa` optimizer that fits the residual-error
  thetas in `est="npag"`, `est="npb"` and the `est="vae"` regress M-step
  now takes a configurable `rhoend` (final trust-region radius) via
  `npagControl(rhoend=)`, `npbControl(rhoend=)` and
  `vaeControl(rhoend=)`, threaded to the C++ engine. It defaults to
  `1e-4`, matching the optimizer convergence tolerance `10^(-sigdig)` at
  the default `sigdig=4`; `vaeControl` derives it from `sigdig` when set
  (`npag`/`npb` have no `sigdig`, so they use the fixed default).
  (`est="saem"` already routes its inner tolerance through
  `saemControl(tol=)`.)

- FOCEi guards each `theta`’s scaling constant per transform, keeping
  the derivative-based `scaleC` where it is well-behaved and falling
  back only in that transform’s singular / out-of-range region. Each
  parameter keeps `1/|init|` (linear/additive), `1` (log-normal), or its
  transform-specific formula while the value stays inside a band
  tailored to that transform (the linear band is
  `foceiControl(scaleCband=)`, default `c(0.1, 10)`). Outside the band
  it falls back to the parameter’s native magnitude `|init|` (NONMEM7
  Appendix K, eq 15.2); for a bounded transform
  (`logit`/`expit`/`probit`/`probitInv`), if `|init|` is also out of
  range it uses the geometric middle of the band. This fixes the
  singular cases that froze or destabilized the fit – `1/|init|` blowing
  up for a small covariate initial estimate (and the issue-641
  large-additive case, whose special handling this subsumes),
  [`log()`](https://rdrr.io/r/base/Log.html) at init `1`, `logit` at the
  interval midpoint, `factorial`/`gamma` at a digamma zero – while
  leaving the well-scaled common case, and its results, unchanged.

- The bounded-transform (`logit`/`expit`/`probit`/`probitInv`) `scaleC`
  band is now built from each parameter’s OWN low and high bound instead
  of a fixed cutoff. The derivative-based `scaleC` factors as `N * M`,
  where `N` is a per-parameter scale using the distance to each bound
  (`(x-low)(hi-x)/(hi-low)` for `logit`/`probit`, `E/(hi-low)` for
  `expit`/`probitInv`) and `M` is a bounds-invariant factor that carries
  the singularity. Guarding `scaleC` to `N * [lo, hi]` applies the same
  dimensionless band at every bound, so `logit(x, 0, 1)` and
  `logit(x, 1, 100)` are guarded identically at equal fractional
  position. Previously a wide interval (e.g. `logit(x, 1, 100)`) had its
  healthy large `scaleC` clipped by the fixed `c(1e-4, 10)` band and
  slammed to the midpoint; `(0, 1)` results are unchanged.

- Fixed FOCEi `scaleC` for a
  [`gamma()`](https://rdrr.io/r/base/Special.html)-transformed
  population parameter: rxode2 reports it as `curEval="lgammafn"`, which
  the scaling setup did not recognize, so it silently received the
  linear `1/|init|` default instead of its `1/digamma` scaling.

- The FOCEi family nudges a structural population parameter (`theta`)
  initialized at exactly `0` off zero before estimation, controlled by
  `foceiControl(zeroTheta=)` (default `0.001`), since a zero initial
  estimate has no native scale to scale by. `+zeroTheta` is used when
  within the parameter’s bounds, otherwise `-zeroTheta`; if neither is
  within the bounds it errors. Fixed parameters (including those fixed
  at `0`) are left untouched. Residual error parameters are also left
  untouched: they carry their own scaleC, so an error `sd` set to
  exactly `0` still disables that component and a combined error model
  reduces to the smaller model as before.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  gains `shi21hMax` and `shi21hMin` (defaults `2.0` and `1e-4`), the
  upper and lower bounds on the adaptive shi21 finite-difference step
  used for FOCEi gradients (both the inner eta and, when
  `shi21maxOuter != 0`, the outer theta/covariate finite differences). A
  larger upper bound lets the gradient of a flat, small-magnitude
  parameter clear the ODE-solver noise floor. The NLM family keeps its
  own fixed bounds.

- The `imp` / `impmap` / `qrpem` importance-sampling family is faster:
  the theta-score M-step, the Monte-Carlo covariance (`covMethod="imp"`,
  the default) and the per-subject proposal build in the E-step are now
  parallelized over subjects, using the `cores` set in the control’s
  `rxControl` (defaulting to
  [`rxode2::getRxThreads()`](https://nlmixr2.github.io/rxode2/reference/getRxThreads.html)),
  joining the already-threaded E-step weight loop. All are bit-identical
  to the single-threaded run at any thread count. This also fixes a
  latent bug in the theta-sensitivity M-step where `d(V)/d(theta)` was
  read from an under-sized per-thread lhs buffer, so a residual-error
  variance that depends on a structural parameter now contributes the
  correct M-step gradient.

- `est="vae"` now runs multi-threaded. The per-subject encoder forward
  pass and the exact branch-and-bound covariate M-step (previously
  serial, dominating the EM and covariate-selection phases) are
  parallelized over the `cores` set in
  `vaeControl(rxControl=rxode2::rxControl(cores=))` (defaulting to
  [`rxode2::getRxThreads()`](https://nlmixr2.github.io/rxode2/reference/getRxThreads.html)),
  joining the already-threaded decoder solve. The encoder forward pass
  and the covariate branch-and-bound are bit-identical to the
  single-threaded run. The encoder backward (gradient) pass is also
  parallelized by default (`vaeControl(parEncoderBackward=TRUE)`); its
  cross-subject sum cannot be reduced in parallel bit-identically, so it
  is deterministic for a fixed `cores` but differs slightly from the
  serial path. A note is added to the fit’s `$runInfo` when it is
  active. For bit-identical, fully reproducible results set
  `options(nlmixr2.identical=TRUE)` (flips the default to serial) or
  `vaeControl(parEncoderBackward=FALSE)`.

- The SAEM Louis stochastic-approximation FIM (`covMethod="sa"`) and the
  importance-sampling Monte-Carlo observed information
  (`covMethod="imp"`) are no longer tied to `est="saem"`/`est="imp"`.
  They can now be requested as the `covMethod` of any mixed-effects
  estimation method (computed post-fit at the converged estimates) and
  switched onto any completed fit with `setCov(fit, "sa")` /
  `setCov(fit, "imp")`. (The population-only NLM family has no random
  effects, so `sa`/`imp` do not apply there.)

- Several estimation families changed their default `covMethod` now that
  any covariance can be applied to any mixed-effects method:

  - the FOCEI family (`focei`/`foce`/`laplace`/`agq`) now defaults to
    the `"r,s"` sandwich (was `"analytic"`);
  - `est="vae"` now defaults to `"r,s"` (was `"analytic"`);
  - `est="nlme"` now keeps nlme’s own covariance (`"nlme"`) by default;
  - the nonparametric family (`npag`/`npb`) now defaults to the
    importance-sampling covariance (`"imp"`). `est="saem"` (`"sa"`), the
    importance-sampling family (`"imp"`), the NLM family
    (`"r"`/optimizer Hessian), `est="emvi"`/`est="fbvi"` (`"vi"`) and
    `fo`/`foi` (no covariance) keep their previous defaults.

- `vaeControl(bnbStrategy=)` selects the frontier discipline for the
  exact branch-and-bound covariate selection in `est="vae"`: `"lifo"`
  (default, the existing last-in-first-out depth-first search), `"fifo"`
  (first-in-first-out) or `"lc"` (least cost / best-first). The solver
  is exact, so the selected covariates are identical for every strategy;
  only the search order differs.

- `est="vae"` can now estimate structural population parameters that
  have no random effect (are not mu-referenced). Previously such a
  `theta` was frozen at its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) value
  because the VAE only estimates parameters in the latent space.
  `vaeControl(nonMuTheta=)` selects the treatment: `"regress"` (default,
  matching `saemControl(nonMuTheta=)`) injects no eta and estimates each
  such theta directly by a bounded `bobyqa` regression against the FOCEi
  inner likelihood every M-step (bounds from the
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)
  lower/upper, blended with the M-step gain), recovering a
  no-random-effect population parameter without adding a spurious random
  effect. The eta-injection alternatives estimate it as
  `theta + mean(eta)` (the temporary eta is dropped from the output
  model): `"eta"` estimates the injected omega and the typical value;
  `"fix"` holds both the injected omega AND the typical-value theta
  fixed at their
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) values
  (nothing about the parameter is estimated, so it does not appear in
  the iteration table); `"none"` keeps the old freeze behavior. A
  `$runInfo` note lists which parameters were converted.

- The analytic observed-information covariance is now the preferred
  `covMethod` across the mixed-model estimation methods, falling back to
  each method’s previous default when a model is out of analytic scope:

  - `est="saem"` keeps the stochastic-approximation FIM (`"sa"`) as the
    default `covMethod`, now followed by `"analytic"` and `"linFim"`.
    `covMethod="analytic"` computes the FOCEI analytic covariance at the
    converged SAEM estimates and falls back to the linearized FIM
    (`"linFim"`) with a message when out of scope or not positive
    definite; the `"linFim"` covariance stays selectable via
    `setCov(fit, "linFim")`.
  - `est="nlme"` gains a `covMethod` argument
    (`c("analytic", "r,s", "r", "s", "nlme", "")`, default `"analytic"`)
    that recomputes the covariance at the converged nlme estimates;
    `"nlme"` keeps nlme’s own standard errors (also available via
    `setCov(fit, "nlme")`).
  - `est="npag"`/`"npb"` (and their `m`/`i` variants), which previously
    reported no covariance, now compute one post-fit at the converged
    estimates (default `"analytic"` with the finite-difference fallback
    chain).
  - `est="imp"`/`"impmap"`/`"qrpem"` gain a `covMethod` argument
    (`c("imp", "analytic", "r,s", "r", "s", "")`, default `"imp"`).
    `"imp"` is the Monte-Carlo importance-sampling covariance that the
    old `impCov=TRUE` selected (the `impCov` argument is removed); the
    other tokens compute the post-fit FOCEI covariance.
  - `est="emvi"`/`est="fbvi"` keep their variational covariance (`"vi"`)
    as the default but now honors an explicit `covMethod`
    (e.g. `"analytic"`) without overwriting it with the variational
    covariance.
  - [`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md)/[`getVarCov()`](https://rdrr.io/pkg/nlme/man/getVarCov.html)
    accept `covMethod="analytic"` post-fit.

- A general FOCE-family per-subject log-likelihood can now be built from
  an `rxode2` UI model and used outside of a fit, for MCMC/SAMBA-style
  algorithms (issue
  [\#414](https://github.com/nlmixr2/nlmixr2est/issues/414)).
  [`foceiLikLoad()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikLoad.md)
  compiles the inner model and sets up the problem (including the data)
  in memory,
  [`foceiLikRun()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikRun.md)
  evaluates the individual log-likelihood at a supplied population
  parameter vector and eta matrix – in parallel per subject – and
  [`foceiLikUnload()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiLikUnload.md)
  frees it. The likelihood type may be `"focei"` (with interaction),
  `"focep"` (FOCE+) or `"foce"` (NONMEM-style), and `foceiLikRun(type=)`
  selects the individual joint density `log p(y_i, eta_i)` (`"joint"`,
  the default) or the conditional data log-likelihood
  `log p(y_i | eta_i)` alone (`"cond"`). Only one likelihood system may
  be loaded at a time; loading a second errors until the first is
  unloaded.

- `fit$etaCI` returns per-subject confidence intervals for each
  individual’s eta, complementing the existing `fit$etaSE` and
  `fit$etaRSE`. The intervals are the empirical-Bayes estimate
  plus/minus a normal quantile times the eta standard error, using the
  fit’s `ci` level (default 0.95). Like `etaSE`, it requires `CWRES` in
  the fit (add with
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md)
  for non-focei methods).

- `est="agq"` now supports the analytic outer gradient
  (`agqControl(fast=TRUE)`), which was previously available only to the
  FOCEi family. The AGQ objective is the FOCEi objective with one term
  swapped – `l(etahat)` becomes `log(sum_k a_k)` over the quadrature
  nodes, while the `log det`, Omega and tbs terms are unchanged – so its
  gradient reuses the same sensitivity solve and adds the node terms
  plus `tr(Ht^-1 dHt/dp)` for the node placement. As with FOCEi this
  replaces the finite-difference outer gradient, so it is exact rather
  than a difference approximation and costs one augmented solve instead
  of one extra solve per parameter. The quadrature nodes solve a cheaper
  1st-order model than the eta-hat point needs (they never read the
  2nd-order block), which is where most of the node cost goes once the
  grid grows. Requires `interaction=TRUE`; a fit that cannot use it
  falls back to finite differences rather than failing.

- FOCEi `fast=TRUE` (and the `*f` wrappers) now handle general
  log-likelihood (`ll()`) and generalized (Poisson, binomial, …)
  endpoints analytically, where they previously fell back to finite
  differences. For such an endpoint the per-observation prediction is
  the log-density, so the inner Hessian is the exact
  `H = Omega^-1 - sum d2(logLik)/deta2` assembled from a second-order
  sensitivity model at the empirical Bayes estimate. Both the
  objective’s `log|H|` and the Almquist outer gradient use it; the
  gradient’s parameter derivative of `H` comes from a batched central
  finite difference of the analytic second-order sensitivities (no
  third-order tensor). This is markedly faster than the
  finite-difference outer gradient for models with many subjects.
  Endpoints outside the analytic gradient’s scope (multiple endpoints,
  censored observations, `linCmt()`, IOV, `nAGQ>1`, or a bounded
  parameter transform) fall back to the finite-difference gradient, and
  a model whose second-order expansion is unsupported keeps the
  finite-difference inner Hessian – all transparently, rather than
  failing.

- `covType="analytic"` now covers `est="agq"` as well (it previously
  declined for `nAGQ > 1` and fell back to the finite-difference
  covariance). The AGQ observed information is the FOCEi one with the
  same single term swapped, so the `log det` half is reused unchanged
  and only the data half becomes an expectation over the quadrature
  nodes plus a covariance between their score contributions. At `nAGQ=1`
  it reduces to the FOCEi observed information exactly, and the FOCEi
  and Laplace results are unchanged. Validated against a
  finite-difference oracle (tight ODE tolerance, Richardson
  extrapolation): the AGQ standard errors agree to that oracle’s own
  noise floor. As with the gradient, a model outside its scope – a
  general or multi-endpoint residual variance, censoring, IOV, a finite
  `agqLow`/`agqHi` clamp, `cholSECov=TRUE`, or `interaction=FALSE` –
  reports why and keeps the finite-difference covariance.

- Requesting an unsupported `est=` method (e.g. a typo) now prints the
  available estimation methods grouped by category (Linearized, Integral
  approximation, Stochastic EM, Nonparametric, Machine learning,
  Optimizer (NLM family)) with a short description of each, instead of a
  single flat list. Calling
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  with no arguments prints the same grouped list (and invisibly returns
  it). The new
  [`nlmixr2AllEstType()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AllEstType.md)
  returns the same information as a data frame, and each built-in method
  carries `type` and `description` attributes
  (e.g. `attr(nlmixr2Est.focei, "type")`) that third-party methods can
  set to join the list.

- `est="npag"`/`est="npb"` now PIN the current ODE solve during the
  residual-error (`err`) parameter optimization instead of
  re-integrating. Those parameters do not change the prediction `f`, so
  each subject’s states are cached at its posterior etas and the ODE is
  frozen (`op_focei.freezeOde`) while only `r` is recomputed – for a
  mixture the frozen recompute reuses each component’s cached states
  rather than re-solving them. A structural regressor (which does move
  `f`, including an estimated per-component clearance) still re-solves.
  Results are unchanged.

- SAEM mixture models now fix per-subject membership by default
  (`saemControl(mixProbMethod="regress")`, the new default): each
  subject is hard-classified to its best component once, held fixed, and
  the soft-EM responsibility step is skipped (reusing the existing
  responsibility-weighted machinery via a 0/1 `mixWeights`). This avoids
  the soft-EM collapse (a component running away to a degenerate value)
  and is lower-bias on both well-separated and overlapping component
  evaluations; on heavily overlapping components it can be
  higher-variance, so the previous soft-EM behavior remains available
  with `mixProbMethod="regularized"`. Because membership is fixed, the
  S-step solves each subject once under its own component (a per-subject
  mixest regressor) instead of running one MCMC chain per component –
  roughly an `nMix`-fold reduction in ODE solves per iteration.
  Split-ETA mixtures (a separate eta per component, which start
  symmetric and must differentiate during the fit) automatically fall
  back to soft-EM (`regularized`).

- SAEM warm-starts its residual-error parameters from the observed
  per-endpoint moments at the initial predictions (additive SD from
  `sqrt(mean(err^2))`, proportional SD from `sqrt(mean((err/f)^2))`),
  the same moment estimate `est="npag"`/`est="npb"` use –
  `saemControl(residWarmStart=TRUE)`, the default. Because SAEM forms
  this at the unconverged population prediction, the proportional moment
  excludes near-zero predictions (where between-subject variability
  dominates) and the warm-started value is clamped to a sane multiple of
  the `ini` value. Set `residWarmStart=FALSE` to start from the `ini`
  residual values. For mixture models the warm-start is disabled (the
  poor population initial fit would inflate the residual and stop the
  components from separating).

- The proportional residual moment used to warm-start
  `est="npag"`/`est="npb"` (and now SAEM) guards against a near-zero
  prediction: the ratio is `err / (abs(f) <= 1e-6 ? 1 : f)`, so an `f`
  at (or near) zero no longer blows up the proportional moment.

- SAEM now estimates population `theta` parameters that have no
  associated random effect (the SAEM `phi0` fixed effects) by a bounded
  direct optimization of the observation likelihood each iteration –
  `saemControl(nonMuTheta="regress")`, now the DEFAULT – keeping them as
  plain directly-estimated regressors instead of stochastic `phi0` draws
  with a shrinking variance. The optimization uses robust coordinate
  descent within a local trust region, honoring each theta’s `ini`-block
  bounds, and holds `phi0` fixed once the optimizer owns it. On a
  simulated model with three no-eta thetas (`ka`, `V`, a Hill power)
  this recovered them far more accurately than the old handling
  (e.g. the absorption theta RMSE dropped ~16x), at some extra runtime
  (the objective re-solves the ODE). The previous behavior is available
  with `saemControl(nonMuTheta="eta")`. For mixture models this falls
  back to the stochastic `phi0` block (the direct optimizer cannot
  partition a per-component structural theta by subject membership).

- `est="npag"`/`est="npb"` now ESTIMATE a mixture (`mix()`) model’s
  component structural parameters (e.g. a per-subpopulation clearance)
  instead of holding them at their initial values. The
  residual/regressor step optimizes them against the exact mixture
  negative log-likelihood `-sum_i log(sum_m a_m exp(cll_m))` (NONMEM7 eq
  1.182), marginalizing over the components with the current proportions
  `a_m` (which the proportion update step moves); each per-component
  conditional log-likelihood carries the `-0.5*log(r)` penalty, so the
  additive residual does not collapse. Verified: a two-subpopulation
  clearance model recovers both component clearances and the mixing
  proportion, with a non-zero additive SD.

- The per-endpoint residual moment warm start now attributes each
  observation to its endpoint via a new rxode2 accessor (`getIndCmt`,
  reading the CMT time-varying covariate), so a multi-endpoint model
  warm-starts each endpoint’s residual from its own moment. Requires the
  matching rxode2 (function-pointer table index 82).

- `est="npag"`/`est="npb"` now estimate the residual-error parameters
  with EXTENDED LEAST SQUARES at the individual predictions instead of
  the marginal likelihood. The marginal likelihood over a flexible
  nonparametric support rewards a vanishing residual (each support point
  can then fit its subjects arbitrarily well), so the residual could
  drift toward zero. The residual step now minimizes the exact
  conditional normal negative log-likelihood
  `sum_obs(0.5*(f-dv)^2/r + 0.5*log(r) + 0.5*log(2*pi))` at the
  posterior-mean etas (equivalently extended least squares – same
  minimizer) – the `0.5*log(r)` term penalizes `r -> 0`, giving the
  saem/focei residual (e.g. theophylline add.sd ~ 0.73, prop.sd ~ 0.15)
  rather than a collapsed one. Each variance-scale parameter is
  warm-started (and, for a single scale per endpoint, set) from the
  saem-style per-endpoint moment: an additive SD from
  `sqrt(mean(err^2))`, a proportional SD from `sqrt(mean((err/f)^2))`,
  both on the transform-both-sides scale (so lognormal / box-cox are
  handled on the transformed residual). A non-mu structural “regressor”
  is optimized in the same step, with the posterior-mean etas re-derived
  per candidate so the eta grid cannot stale-absorb the structural shift
  (this identifies it, e.g. recovering theophylline’s clearance from a
  deliberately-wrong start). After the residual + regressor thetas
  converge, a final adaptive-grid pass re-optimizes the support with
  those thetas held CONSTANT, so the support is the nonparametric MLE of
  the mixing distribution for the fitted residual and the D(F)
  global-optimality certificate is restored (~0). npb runs the same
  residual/regressor step inside its sampler. (A mix() model’s
  structural component parameters are held at their initial values – the
  ELS step is not mixture-aware; the components are handled by the
  mixture marginalization and proportion update.)

- `est="npag"` now picks the initial grid size automatically from the
  model’s dimensionality when `npagControl(points=)` is not supplied:
  `max(2028, 512 * n_eta)` (2028 is the Pmetrics NPAG default, which
  covers a low-dimensional model but grows sparse and can collapse in
  high dimensions). Theophylline (3 etas) resolves to 2028 (matching
  Pmetrics); warfarin (8 etas) to 4096. Supply `points` to override.

- `est="npag"` is more robust on high-dimensional models (many etas),
  validated by a golden comparison against Pmetrics NPAG on the Warfarin
  PK/PD model (transit absorption + Emax turnover, 8 parameters): the
  per-cycle Psi build is now per-row log-sum-exp normalized on the
  non-gamma path too, so a hard subject’s conditional density cannot
  underflow a whole row to zero (which aborted condensation); the Burke
  interior-point solve ridges the Newton matrix and retries instead of
  aborting when it is ill-conditioned; and
  [`npagControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npagControl.md)
  exposes `gridWidth` and `gridBounds` (`"auto"`/`"ini"`/`"both"`) so a
  bounded, high-dimensional grid can be focused on the plausible region
  (an unbounded box collapses the support). These are numerically
  transparent for well-conditioned fits (the normalization restores the
  exact objective; Burke weights are scale-invariant).

- `est="npag"`/`est="npb"` now estimate non-mu structural fixed-effect
  parameters (a theta with no eta, e.g. `ke <- exp(tke)`, which npag’s
  grid otherwise does not cover – it covers only mu-referenced and
  residual/likelihood parameters). By default they are optimized as
  “regressors” in the residual step: the bounded `bobyqa` moves them
  alongside the residual parameters, re-solving the ODE per candidate
  (they feed the states, so the ODE freeze is turned off for that step).
  This identifies them sharply – e.g. recovering theophylline’s
  clearance from a deliberately-wrong start, and a bimodal mixture
  proportion (p1 = 0.70) that the grid alternative recovered only
  weakly. The opt-in `npagControl(muExpand=TRUE)` instead uses the
  saem-style mu-expansion: inject a pseudo-eta
  (`ke <- exp(tke + eta.tke)`), grid-estimate, and recover it as a fixed
  effect at finalization (support-mean folded into the theta, injected
  random effect collapsed; the injected eta carries a FIXED omega,
  excluded from the free omega objective like IOV, so it also works in
  mixture models). `residOptimize="none"` holds the structural
  regressors together with the residual parameters. (A non-mu-referenced
  ETA – an eta with no paired theta – needs neither: the npag box
  already covers every eta, so it is a grid dimension estimated as a
  pure random effect.)

- `est="npag"` now supports generalized (non-normal) / user-`ll()`
  likelihoods. The nonparametric objective sums the inner
  per-observation llikObs, which for a non-normal endpoint is exactly
  the user’s log-likelihood, so the objective is already correct; the
  residual/likelihood parameters (e.g. a Student-t’s degrees of freedom,
  `iniDf$err` non-NA) are estimated with the same frozen-ODE bounded
  step as the residual parameters. Freezing the ODE during that step is
  valid only when every optimized parameter feeds the post-solve f/r
  alone (err-tagged) – if a non-err parameter ever enters the optimized
  set the step re-solves instead. gamma is forced off (a non-normal
  endpoint has r == 1). A non-mu-referenced structural fixed-effect
  parameter cannot be placed on the grid and is held at its initial
  value, reported in the fit’s `$runInfo`. `est="npb"` handles
  non-normal endpoints too (the Gibbs sweep sums the same llikObs).

- `est="npb"` now runs the residual/regressor optimization (previously
  it held the residual-error and non-mu structural “regressor” thetas at
  their initial values and only sampled the mixing distribution). With
  the sampled mixing distribution held fixed, the same bounded `bobyqa`
  step npag uses fits the residual thetas (add/prop/ lnorm/lambda/ar)
  and any structural regressor – recovering, e.g., theophylline’s
  clearance from a deliberately-wrong start.
  `npbControl(residOptimize=)` selects it: `"alternate"` (default)
  re-fits during burn-in and then holds the thetas fixed for the
  sampling phase (so every collected draw shares the converged residual
  scale), `"final"` fits once at the converged draw, `"none"` holds them
  at their initial values. Unlike npag, npb does not optimize the
  assay-error multiplier (gamma) – the residual thetas are fit directly.

- `est="npag"` and `est="npb"` now support mixture (sub-population)
  `mix()` models. Each subject is split into per-component
  pseudo-subjects and the conditional likelihood is marginalized over
  the components using the mixture proportions
  (`p(y_i | phi) = sum_m mixProb_m * p(y_i | phi, component m)`). npag
  updates an estimated proportion each cycle by an EM step (support
  points and weights held fixed); npb samples the proportions inside the
  blocked Gibbs sweep – each subject draws a component from its
  posterior responsibility and the proportions are drawn from
  Dirichlet(1 + component counts), with the posterior-mean proportions
  reported in `$env$npbMixProb`. A
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed proportion is held at
  its ini value in both.

- `est="npb"` now supports multiple independent chains
  (`npbControl(nchains=)`): the stick-breaking Gibbs sampler runs once
  per chain (seed offset per chain), the posterior-mean draws are
  pooled, and a Gelman-Rubin R-hat per eta is reported in `$env$npbRhat`
  (~1 at convergence; \> ~1.1 flags non-convergence).

- `est="npb"` is faster: the two per-sweep loops that re-solve the ODE
  serially (the support-location Metropolis-Hastings step, and the
  mixture-proportion Gibbs step for `mix()` models) now solve their
  per-subject conditional likelihoods in parallel over subjects,
  matching the already-parallel Psi build. The proposal and
  accept/reject draws stay serial in their original order, so a
  fixed-seed fit is bit-for-bit identical regardless of thread count.

- `est="npag"` is faster: it no longer does a redundant full
  conditional-density build at the first cycle (the degeneracy check now
  reads the working build’s per-subject maxima), and the one-time D(F)
  global-optimality scan is smaller by default and configurable via
  `npagControl(dfScan=)` (`-1` auto, `0` to skip the certificate, or an
  explicit scan size). Neither change affects the fitted support, Omega,
  thetas, or objective.

- `npagControl(cores=)` and `npbControl(cores=)` set the number of
  threads used for the parallel per-subject conditional-likelihood
  solves. The default (`NULL`) uses the current `rxode2` thread count
  ([`rxode2::getRxThreads()`](https://nlmixr2.github.io/rxode2/reference/getRxThreads.html));
  an integer sets the thread count for the fit and restores it
  afterwards.

- `est="saem"` now fits general log-likelihood (`ll() ~ expr`) models
  the saemix way (the model returns the per-observation loglik; the
  standard MCMC kernels use `-ll` as the observation loss). The solve
  event data keeps `DV` when the model references it (previously
  dropped, so the likelihood solve errored “parameter(s) required for
  solving: DV”); the fixed-effect-only (phi0) parameters are optimized
  with the bounded `bobyqa` honoring the ini-block bounds (so a
  likelihood SD stays non-negative). Normal-endpoint saem is unchanged.

- Nonparametric engines (cont.): `est="npag"` optimizes the residual
  parameters with the bounded
  [`minqa::bobyqa`](https://rdrr.io/pkg/minqa/man/bobyqa.html), honoring
  the ini-block lower/upper bounds of each residual parameter (e.g. an
  additive SD stays \>= 0, an AR correlation in (-1,1)). An unbounded
  optimizer could wander into an invalid region, so newuoa / nelder-mead
  are no longer used for the residual step (the `residType` control is
  removed).

- SAEM general log-likelihood: the fixed-effect-only (phi0) refinement
  step (saemix “ind.fix10”, `distribution=general`) is now optimized
  with the same derivative-free optimizers as the residual step
  (nelder-mead / newuoa, selected by `type`) instead of L-BFGS-B – the
  model emits no analytic d(ll)/d(phi0), so the previous
  finite-difference-gradient L-BFGS was pure overhead. phi0 does not
  enter the ODE, so the states are solved once and held fixed while phi0
  is optimized (ODE-freeze), each evaluation recomputing only the
  log-likelihood. The SAEM-side L-BFGS plumbing (phi0 gradient,
  trampolines, `lbfgs*` config) is removed; FOCEI’s `outerOpt="lbfgsb"`
  is unaffected.

- Nonparametric engines (cont.): the `npag` residual-parameter
  optimization now freezes the ODE states – the inner likelihood solves
  each (support point, subject) once and re-evaluates only the output
  `f`/`r` for each candidate residual theta, skipping the (costly)
  re-integration. Results are identical to the full re-solve; on a
  combined-error theo fit it is ~35% faster, and much more for models
  with expensive ODEs. Exposed as a general `freezeOde` option on the
  inner likelihood (off by default, so all other engines are
  bit-identical).

- Nonparametric engines (cont.): `est="npag"` now estimates the
  residual-error parameters generally. A single variance-scale parameter
  (pure additive or proportional) is handled by the fast gamma up/down
  search folded into that theta; anything else – combined
  additive+proportional (the add/prop ratio a single gamma cannot
  recover), multiple endpoints (each `add.sd`/`prop.sd`), and transform
  (`boxCox`/`yeoJohnson` lambda) or autocorrelation (`ar`) parameters –
  is optimized against the nonparametric objective with the support
  points and weights held fixed, using the same optimizers as SAEM
  (`residType`: `"newuoa"` default, or `"nelder-mead"`), with gamma as a
  warm start. The `residOptimize` control selects `"alternate"`
  (default, every cycle), `"final"` (once at the converged support), or
  `"none"` (hold at ini). On a simulated two-endpoint model npag
  recovers `add.sd1`=0.20 and `add.sd2`=1.47 (truth 0.20 / 1.50),
  matching FOCEI, where a single global gamma had forced them equal; on
  simulated AR(1) data (true `ar1.cor`=0.6) it recovers ~0.54 from a 0
  start where gradient FOCEI stalls at the `ar1.cor`=0 saddle. The
  reported residual reflects the estimate. Note: because the support
  distribution is flexible it can absorb additive residual scatter, so
  the additive term of a combined error model may be smaller than a
  parametric fit (documented in
  [`?npagControl`](https://nlmixr2.github.io/nlmixr2est/reference/npagControl.md)).

- Nonparametric engines (cont.): the `npag`/`npb` conditional likelihood
  now folds in the transform-both-sides (dTBS) per-observation Jacobian,
  so `lnorm`, `boxCox`, and `yeoJohnson` residual models are handled
  correctly and lambda-type transform parameters are estimable.
  Proportional and combined additive + proportional error are supported,
  and the global-optimality certificate D(F) is now evaluated at the
  fitted gamma (so it reaches ~0 for proportional/combined models with
  gamma optimization on). A model whose transform link sees a
  non-positive prediction (e.g. `lnorm` at an observation where the
  prediction is

  0.  now raises a clear error instead of an Armadillo empty-matrix
      crash.

- Nonparametric engines (cont.): the `npag`/`npb` engines now support
  fixed parameters. Fixed population `theta`s (including fixed residual
  parameters such as `add.sd <- fix(0.7)`) are held at their ini value.
  Fixed-`Omega` etas – for example a fixed inter-occasion variance
  `iov.ka ~ fix(0.05) | occ` – remain support-point dimensions but keep
  their variance held at the fixed value instead of being estimated, so
  IOV models fit.

- Nonparametric engines (cont.): `est="npag"` now reports the
  global-optimality certificate D(F) (`$env$npagDF`; ~0 certifies the
  nonparametric maximum likelihood), records a per-cycle
  parameter-history trace through the shared scale.h printer
  (`$parHistData`), and installs the reported `Omega` masked by the
  model’s sparsity so correlated-eta models keep their off-diagonal
  terms. AR(1) and other transform-both-sides / structured residual
  models are supported (the residual enters as `f + sqrt(r)*eps`, so any
  structure carried in `r` flows through the conditional likelihood).

- Validation: a bimodal-recovery test confirms `est="npag"` recovers a
  two-subpopulation (fast/slow absorption) parameter distribution – both
  modes carry substantial weight and the recovered cluster means land
  near the simulated truth – the defining nonparametric capability a
  single-mode parametric random-effect model cannot reproduce.

- `est="npb"` (nonparametric Bayes) is now a usable engine: a truncated
  stick-breaking Dirichlet-process mixture sampled by a blocked
  Metropolis-within-Gibbs sampler (cluster assignments, stick weights,
  MH support locations). It reuses the same conditional-likelihood
  primitive as npag and returns a `nlmixr2FitData` with the posterior
  mixing distribution (`$env$npbSupport`/`npbWeights`), per-subject
  posterior-mean etas, and posterior draws of the population mean
  (`npbMeanDraws`) for Bayesian credible intervals.
  [`npbControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npbControl.md)
  exposes `points` (truncation K), `alpha`, `burnin`, `nsamp`, `propSd`,
  and `seed`. (Gelman-Rubin multi-chain convergence is a follow-up.)

- `est="npag"` is now a usable engine: it returns a standard
  `nlmixr2FitData` object with the nonparametric population summary
  (mean + variance mapped to the reported `theta`/`Omega`), per-subject
  posterior-mean etas, and the discrete support-point distribution
  attached to the fit (`$env$npagSupport`, `npagWeights`,
  `npagPosteriorEta`, `npagGamma`, `npagNspp`).
  [`npagControl()`](https://nlmixr2.github.io/nlmixr2est/reference/npagControl.md)
  exposes `points`, `cycles`, and `gammaOptimize`. (The reported `Omega`
  uses the support-point variances; correlated-Omega models and the
  global-optimality certificate are follow-ups.)

- Nonparametric engines (cont.): added the residual-error magnitude
  (gamma) optimization inside the NPAG cycle (per-cycle up/down search).
  Gamma scales the residual variance inside the FOCEi inner likelihood,
  so censoring (BLQ/ALQ via the M3 censored likelihood – the normal tail
  probability below/above the limit) and transform-both-sides are
  handled correctly at the scaled error. The objective uses a
  log-sum-exp row normalization for numerical stability. Generalized
  (non-normal) likelihoods are not supported and are rejected with an
  error. Note: the npag/npb objective is the nonparametric marginal
  log-likelihood and is NOT comparable to NONMEM/FOCEI -2LL.

- Nonparametric engines (cont.): assembled the NPAG adaptive-grid cycle
  (Yamada Alg 1) – Sobol grid, Psi, Burke IPM, weight/QR condensation,
  adaptive-grid expansion (`npExpandGrid`), and the eps/F convergence
  controller. Runs end-to-end on Theophylline (exposed as `npagCycle_`
  ahead of the full fit-object wiring).

- Nonparametric engines (cont.): added the Sobol initial grid
  (`npSobolGrid`), weight-threshold and QR rank-revealing condensation
  (`npCondenseWeights` / `npCondenseQR`), and the eta-space
  support-point box (`.npEtaBox`, control-selectable via
  `gridBounds`/`gridWidth`).

- Nonparametric engines (cont.): added the conditional-likelihood
  primitive (`npEvalCondLik`) and the parallel Psi-matrix builder
  (`npBuildPsi`), reusing the FOCEi inner solve so residual-error
  models, transform-both-sides and censoring carry over unchanged.

- Scaffolding for two native nonparametric estimation engines,
  `est="npag"` (nonparametric adaptive grid) and `est="npb"`
  (nonparametric Bayes), plus their mu-referenced sugar variants
  `mnpag`/`inpag` and `mnpb`/`inpb` (OLS and IRLS covariate M-step).
  Both reuse the FOCEI inner likelihood machinery; the estimation loop
  runs in C++. The algorithm itself is added in subsequent releases (the
  drivers currently report that estimation is not yet implemented).

- Fix the covariance matrix (`$cov`) of a bounded-parameter fit run with
  an unbounded method (e.g. `saem`): the internal `rxBoundedTr.<name>`
  name leaked into `$cov` and the back-transform Jacobian was not
  applied to it, so the reported standard errors were on the internal
  (transformed) scale. `$cov` (and the stashed full theta+Omega
  covariance) are now renamed to the original parameter names and
  Jacobian-corrected; Omega and residual terms are untransformed so they
  pass through unchanged.

- The nlm parameter-history machinery can now be driven by an external
  optimizer.
  [`nlmerSolveGrad()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmerSolveGrad.md)
  gains a `record` argument that logs the evaluation’s population
  parameter estimate (the per-subject mean of the `phi` columns) into
  the resident scale, and
  [`nlmGetParHist()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmGetParHist.md)
  is now exported so an externally-optimized engine (e.g. `babelmixr2`’s
  nlmer, driven by `lme4::nlmer`) can recover the accumulated parameter
  history before
  [`.nlmFreeEnv()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmFreeEnv.md).
  A new optional `showOfv` field in the nlm solve control hides the
  objective column for these engines (they record parameters only).

#### New estimation methods

- `est = "emvi"` and `est = "fbvi"`
  ([`emviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/emviControl.md)
  /
  [`fbviControl()`](https://nlmixr2.github.io/nlmixr2est/reference/fbviControl.md)):
  variational inference in the style of Kucukelbir et al. (2017),
  mean-field or block full-rank family. `emvi` is variational EM
  (variational posterior over the etas, population parameters
  point-estimated by an M-step); `fbvi` adds the population vector to
  the variational posterior under flat priors. Neither is the published
  ADVI algorithm and neither is named for it: the gradient comes from
  the FOCEi forward sensitivities rather than automatic differentiation,
  and even `fbvi` carries omega as per-eta log-variances rather than
  freely. The whole optimization runs in one C++ call, reproducibly and
  independent of the thread count.

- `est = "impmap"` and `est = "imp"`
  ([`impmapControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impmapControl.md)
  /
  [`impControl()`](https://nlmixr2.github.io/nlmixr2est/reference/impControl.md)):
  importance-sampling EM in the style of NONMEM `METHOD=IMP`, with the
  E-step proposal at each subject’s MAP mode (`impmap`) or running
  conditional mean (`imp`). Supports mu-referenced, mixture, bounded and
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed models; the reported
  objective is a FOCEi evaluation at the EM estimate. Quasi-random
  (Sobol) importance sampling (`qr=`, Leary & Dunlavey 2012) and SIR
  M-step acceleration (`sir=`) are available and stay thread-count
  independent.

- `est = "qrpem"`
  ([`qrpemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/qrpemControl.md)):
  sugar for the impmap EM with `qr = TRUE` and `sir = TRUE`.

- Mu-referenced FOCEI family: `mfocei`/`ifocei`, `mfoce`/`ifoce`,
  `mfocep`/`ifocep`, `magq`/`iagq`, `mlaplace`/`ilaplace` (with matching
  `*Control()` functions). Mu-referenced population and
  covariate-coefficient thetas are profiled out of the outer optimizer
  by an in-C++ OLS (`m*`) or IRLS (`i*`) regression; bounded mu
  parameters are regression-updated with a clamped step. New
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  options `muModel`, `muRefCovAlg`, `muModelTol`, `muModelMaxCycles`,
  `muModelClampRetries`.

- `focep`/`mfocep`/`ifocep`: the `foce`/`mfoce`/`ifoce` methods with
  `foce = "foce+"` forced.

- `*f` convenience methods (`focef`, `foceif`, `focepf`, `agqf` and the
  mu/irls variants `mfocef`/`mfoceif`/`mfocepf`/`magqf` and
  `ifocef`/`ifoceif`/`ifocepf`/`iagqf`): the base method with
  `foceiControl(fast = TRUE)` as the default.

#### FOCEI / FOCE

- `foceiControl(fast = TRUE)`: analytic FOCEI/FOCE outer gradient from
  Almquist

  2015. sensitivity equations, solved for all subjects in one threaded
        rxode2 solve; out-of-scope models fall back to finite
        differences. Covers censored M2/M3/M4, an estimated
        boxCox/yeoJohnson lambda, `matExp()`/`indLin()`, foce+, modeled
        dosing
        (`f()`/[`lag()`](https://rdrr.io/r/stats/lag.html)/`rate()`/`dur()`),
        and mu-referenced covariate reuse. Under `fast` the outer
        optimizer defaults to `lbfgsb3c` and `mceta` defaults to `-2`
        (Eq-48 warm-start of the next inner problem).

- `covMethod = "analytic"` (folding in the old `covType`): exact
  analytic observed-information covariance for FOCEI/FOCE matching
  NONMEM `$COV MATRIX=R`, covering additive/proportional/combined error,
  censored M2/M3/M4 (`censOption = "gauss"`), estimated lambda, foce+,
  `matExp()`/`indLin()`, and mu-referenced/covariate parameters;
  out-of-scope fits fall back to the finite-difference sandwich.

- `covFull = TRUE` (now the default) reports the full theta + residual +
  Omega covariance for both the analytic and finite-difference methods,
  with Omega rows named by the random effect (`om.eta.cl` /
  `cov.eta.cl.eta.v`). `covMethod = "r,s"` is a true sandwich
  `solve(Rfull) %*% Sfull %*% solve(Rfull)`, `"s"` is `solve(Sfull)`,
  `"r"` is `solve(Rfull)`; `covFull = FALSE` keeps the theta-only shape.

- `foceiControl(foce = c("nonmem", "foce+"))`: `"nonmem"` (default)
  freezes the FOCE residual variance at the `eta = 0` prediction to
  match NONMEM; `"foce+"` keeps the live conditional variance.

- `foceiControl(censOption = c("gauss", "laplace"))`: censored
  (M2/M3/M4/BLQ) inner-Hessian treatment; `"gauss"` (default) matches
  common tools, `"laplace"` uses the exact censored second derivative.

- `foceiControl(warm = c("calc", "save"))`: `"calc"` (default)
  warm-starts each `n1qn1` inner problem from the eta Hessian
  recalculated at the current theta.

- Residual (error-model) parameters are now included in the focei-family
  covariance (only fixed, IOV and mixture-probability thetas skip).

- Mixture (`mix()`) support for `focei`/`foce`/`fo`/`foi`.

#### SAEM

- `saemControl(covFull = TRUE)` (default): full theta + residual + Omega
  covariance from the linearized FIM. New `covMethod = "sa"`
  (stochastic-approximation Fisher information, Kuhn & Lavielle 2005).
  `parHistData` records off-diagonal Omega block covariances.

- `saem` fits general log-likelihood endpoints (`ll(name) ~ <expr>`,
  e.g. time-to-event); fixed-effect-only parameters are refined by a
  bounded derivative-free optimization honoring the `ini`-block bounds.
  (This entry originally said the refinement used bounded L-BFGS-B and
  that
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  gained `lbfgsLmm`/`lbfgsFactr`/`lbfgsPgtol`/`lbfgsMaxIter`; that was
  never true, and those options are removed in 7.0.3.)

#### matExp() / indLin()

- Matrix-exponential / inductive-linearization models estimate with the
  focei, nlm and SAEM families, matching the equivalent ODE model;
  compartments are ordered source-first from the `k_<from>_<to>` graph
  so default dosing is placed correctly.

#### Output and utilities

- The nonparametric eta-space outputs now carry the eta names: for
  `est = "npag"` the support-point matrix (`fit$env$npagSupport`) and
  posterior eta matrix (`fit$env$npagPosteriorEta`) get eta column
  names; for `est = "npb"` the same two matrices plus the posterior mean
  draws (`fit$env$npbMeanDraws`) get eta column names, and the per-eta
  R-hat vector (`fit$env$npbRhat`) gets eta row names.

- `est = "npb"` now prints its per-sweep iteration history through the
  shared iteration printer (like every other method) and stores it on
  the fit as `parHistData`; the sampler’s results are unchanged
  (bit-identical).

- The importance-sampling (`covMethod = "imp"`) covariance step now
  shows a progress bar over its finite-difference evaluations, like the
  focei covariance step (shown when iteration printing is on).

- New
  [`vaeCovariates()`](https://nlmixr2.github.io/nlmixr2est/reference/vaeCovariates.md)
  returns the covariates `est = "vae"` would explore.

- New
  [`formatMinWidth()`](https://nlmixr2.github.io/nlmixr2est/reference/formatMinWidth.md)
  for shorter `$parFixed` display; `$parFixed` is rebuilt with
  data.frame operations
  ([\#346](https://github.com/nlmixr2/nlmixr2est/issues/346),
  [\#516](https://github.com/nlmixr2/nlmixr2est/issues/516)).

- All estimators share one iteration printer
  ([`iterPrintControl()`](https://nlmixr2.github.io/nlmixr2est/reference/iterPrintControl.md),
  `src/scale.h`) with a common row layout; analytic gradients are
  tracked as their own `parHist` type and the fit header reports the
  gradient and mu-model used,
  e.g. `(outer: lbfgsb3c; grad: analytic; mu: irls)`.

- `est = "vae"` training runs entirely in C++ (`vaeTrainCpp_`) and
  reparameterizes the inner problem in place, so fits are substantially
  faster.

#### Changed defaults

- `outerOpt = "nlminb"` for the finite-difference methods (`"lbfgsb3c"`
  when `fast = TRUE`), `sigdig = 4`, `mceta = -2`,
  `censOption = "gauss"`, `foce = "nonmem"`, `covMethod = "analytic"`.

### Bug fixes

#### Estimation

- `covMethod="analytic"` now works for models with an **estimated
  [`boxCox()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  or
  [`yeoJohnson()`](https://nlmixr2.github.io/nlmixr2est/reference/boxCox.md)
  lambda**, which previously always fell back to the finite-difference
  covariance. The augmented model emits a residual-variance sensitivity
  for every sigma parameter *including* lambda, while the shared
  gradient/covariance model drops only the non-lambda sigma directions;
  the extra column widened the per-subject sensitivities past the
  covariance buffers and the assembly errored. Only the dropped
  directions are restored now.

- The analytic covariance says **why** it declined. Errors raised while
  it is assembled were caught and reported as the generic “not available
  for this model”, which is indistinguishable from a genuine
  out-of-scope model; they are now reported as
  `analytic err<n>: <message>` in `$runInfo`, where `<n>` identifies the
  entry point. A dozen internal bail-outs that returned silently now
  name their reason too.

- The FOCEi-family objective function is now reproducible, and no longer
  depends on how the ETAs were reached. The inner problem uses
  finite-difference steps (`etahf`/`etahr` for the ETA gradient, `etahh`
  for the FD Hessian) that are searched once per subject and then
  reused, so whichever call came first fixed them – during optimization
  that is the warm-start Hessian (`foceiControl(warm="calc")`) or an
  early inner iterate, at an ETA that is not the one being reported. All
  three are now re-searched at the reported ETAs before the final
  objective is computed. Two consequences:

  - **Repeating a fit now gives the same objective function value, and
    the same value regardless of the number of threads.** It previously
    varied between runs of the same model on the same data, and differed
    between a threaded and a single-threaded run.

  - **Objective function values change**, most visibly for models with a
    non-normal endpoint (`ll()`,
    [`dnorm()`](https://rdrr.io/r/stats/Normal.html),
    [`t()`](https://rdrr.io/r/base/t.html), `cauchy()`, count or
    ordinal), which difference the whole inner Hessian. A fit evaluated
    at supplied ETAs (`etaMat=`, `maxInnerIterations=0`) and the same
    fit optimized to those ETAs now agree exactly, where before they
    could differ by more than 100 objective units on an 8-ETA model.

- The mu-referenced methods (`est="mfocei"`, `"ifocei"`, `"mfoce"`,
  `"ifoce"`, `"mfocep"`, `"ifocep"`, `"magq"`, `"iagq"`, `"mlaplace"`,
  `"ilaplace"`) no longer discard a control belonging to another method
  in the FOCEi family. Each `*Control()` replaces its class rather than
  appending, so a
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md),
  [`focepControl()`](https://nlmixr2.github.io/nlmixr2est/reference/focepControl.md),
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  or
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md)
  was treated as invalid and silently replaced with defaults –
  **`sigdig`, `covMethod`, `fast`, the tolerances and the iteration caps
  were all dropped**, reported only as a note in the fit output. Such a
  control is now converted and the settings are kept.

  - The conversion keeps the METHOD’s identity. A setting is carried
    over only when it differs from the defaults of the control it came
    from, so a
    [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md)
    cannot quietly run `est="mfocei"` as FOCE, nor `est="magq"` as FOCE
    in place of the quadrature – while a deliberate `agqControl(nAGQ=5)`
    or `foceiControl(interaction=FALSE)` is still honored.

- The ETA-drift theta reset (`foceiControl(resetThetaP=)`,
  `resetThetaFinalP=`) now defaults to OFF. It re-centered a
  mu-referenced theta by the mean ETA and restarted the fit, but when
  the ETAs cannot re-center – every omega fixed, or a model whose misfit
  the ETAs must absorb – the shift did not stick and the reset repeated
  until the restart cap errored the fit out (“Maximum number of theta
  resets (10) exceeded”). Where it did converge it reached a worse
  optimum than leaving it off. Set `resetThetaP=` to restore the old
  behavior.

- Fixed a theta-reset restart reporting the PREVIOUS attempt’s objective
  function. The restart reuses the fit environment, and the objective
  was only computed when the environment did not already carry one, so a
  restarted fit could report an objective (and the
  `OBJF`/`AIC`/`BIC`/log-likelihood derived from it) belonging to the
  aborted attempt rather than to its own parameters.

- The nlm family (`est="nlm"`, `"nlminb"`, …), `est="nls"` and the
  importance-sampling EM sensitivity model now honor the covariate
  interpolation declared in the model (`nocb()`, `linear()`,
  `midpoint()`). Their gradient and prediction models were generated
  without those lines, so they always used the default `locf()`
  interpolation.

- Fitting many models in one R session uses far less memory. Each
  compiled model retained a source reference back to the session it was
  built in, and compiled models are kept for the life of the session, so
  the retained state grew with every model fitted. A compiled model now
  retains well under a megabyte instead of tens of megabytes.

- `foceiControl(fast=TRUE)` now solves its augmented outer-gradient
  model in the shared FOCEi solve pool (single-endpoint models), sized
  for the augmented model and with that model’s event (“jump”)
  sensitivities installed for the batch. This makes the analytic
  gradient exact for modeled dosing (`f()`/
  [`lag()`](https://rdrr.io/r/stats/lag.html)), which previously crashed
  or fell back to finite differences on that path; multiple-endpoint
  models keep the previous `rxSolve` route.

- `est="vae"` with `nonMuTheta="grad"` solved its augmented
  outer-gradient model through
  [`rxode2::rxSolve`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  on every M-step iteration instead of the shared FOCEi solve pool. The
  pooled and fallback routes are numerically equivalent, so this cost
  time rather than accuracy.

- The analytic outer gradient could silently degrade to finite
  differences. `vaeOuterSolve_()` returned `R_NilValue` from a
  `List`-returning function, which builds an *empty list* rather than
  `NULL`, so every refusal and every failed augmented solve looked to
  the caller like a successful solve that returned nothing. Affects
  `est="vae"` with `nonMuTheta="grad"` and any caller sharing that path.

- `foceiControl(fast=TRUE)` now computes the analytic outer gradient
  entirely in C++ for `est="foce"`/`"focep"`, `est="agq"` and
  general-likelihood (`ll()`) endpoints, as `est="focei"` already did.
  Those three shapes previously returned to R on every gradient
  evaluation to rebuild the fit’s etas, omega and setup as R objects;
  besides the cost, that let R run between the augmented solve and the
  assembly, where it could disturb the shared solve pool.

- `foceiControl(fast=TRUE)` fell back to finite differences for every
  model with no `d/dt()` – a purely algebraic `ll()`/generalized
  endpoint such as a Poisson or logistic regression. Such a model has no
  ODE state sensitivities and needs none (its prediction derivatives are
  plain symbolic ones), but the augmented sensitivity model refused to
  build on the empty expansion, and the pooled solve additionally
  required a non-zero ODE state count. Both are fixed, so these models
  now get the analytic gradient; measured against central differences of
  the objective, agreement is within 6e-7 relative.

- `foceiControl(fast=TRUE)` no longer returns to R for the outer
  gradient at all. The R implementation it used to fall through to has
  been removed: it was a second copy of the same mathematics that had to
  be kept in step by hand, and reaching it rebuilt the fit’s etas, omega
  and setup as R objects on every gradient evaluation. A model the
  analytic gradient cannot handle now goes straight to finite
  differences, as before, just without the intervening attempt.
  `est="vae"` with `nonMuTheta="grad"` evaluates the same C++ gradient.

- The `est="nlm"` family (`nlm`, `nlminb`, `bobyqa`, `nls` and
  relatives) solved its prediction model without compacting the shared
  solve pool to that model’s own state count. The pool is sized for the
  larger sensitivity model, so the predictions were read back at the
  wrong stride whenever the two differ. No current result changes – for
  the models covered by the tests the two size the same, so no
  compaction was needed – but the mismatch is removed rather than left
  latent.

- `foceiControl(fast=TRUE)` now uses the analytic outer gradient for
  **multiple-endpoint models**, which previously took the slower
  finite-difference route. Enabling this needed a fix: rxode2 normalizes
  `CMT` inside each compiled model by subtracting that model’s own
  sensitivity-compartment count, which is right for a standalone solve
  but means peers of different sensitivity depth cannot share one
  translated event table. Pooled, the inner model resolved every
  observation to no endpoint at all, so its prediction, residual
  variance and eta sensitivities evaluated to zero – the conditional
  estimates collapsed toward zero and `DV` was silently log-transformed.
  The shared solve pool now re-bases the `CMT` covariate for whichever
  model is reading. Single-endpoint models were never affected.

  - General-likelihood models (`ll()`, and named distributions such as
    `pois()` / `binom()`) with more than one endpoint likewise use the
    finite-difference gradient, with a message saying so.
    Single-endpoint models of that kind are unaffected and use the
    analytic gradient (nlmixr2/nlmixr2est#838).

- The FOCE EBE Newton convergence tolerance is no longer derived from
  `sigdig`; it is fixed at `1e-9`, the value it shipped with, and
  `foceiControl(foceEbeTol=)` overrides it. Deriving it made the
  analytic FOCE gradient available or not depending on the requested
  digits.

- FOCEi: the inner eta-reset / eta-nudge machinery could make the
  objective function depend on the optimizer’s history rather than on
  `theta` alone, so the same `theta` could return values hundreds of
  objective-function units apart. With a derivative-free outer optimizer
  (the default `bobyqa`) this corrupts the interpolation model and the
  fit stalls, oscillates, and can exit “normally” at a point worse than
  one it already visited. Fixed by:

  - Making the inner restart cascade **monotone**: each nudge restart is
    now a candidate and the best eta found is the one kept. Previously
    every `n1qn1` restart overwrote the previous result, so the last
    restart won even when it was worse.
  - Repairing the `if (!tryAgain)` re-check guards in that cascade,
    which were unreachable (always evaluated inside `if (tryAgain)`).
    Once the first nudge fired, every remaining restart ran
    unconditionally and the eta was then zeroed regardless of the
    result.
  - Making the standardized-eta reset **per component**. A single eta in
    its tail previously zeroed the subject’s entire eta vector,
    discarding every converged EBE that subject had.
  - Fixing `eta1SD`, which was computed as `1/sqrt(etaS)` where `etaS`
    is Welford’s *sum of squared deviations* rather than the variance.
    It is now divided by `n - 1`, and a zero/non-finite variance
    disables that criterion for the component instead of producing `Inf`
    (which made it fire for every nonzero eta).

- The per-subject “did this ODE solve fail” check now scans only the
  part of the solve buffer that the subject’s solve actually wrote. When
  a method sizes the shared solve buffer for a larger model and runs the
  inner solves compacted against it (`est="impmap"`, `"imp"`, `"qrpem"`,
  `"advi"`, `"emvi"`, `"fbvi"`, `est="vae"` with `nonMuTheta="grad"`,
  and `foceiControl(fast=TRUE)` with a general `ll()` endpoint), the
  check read past that point into slots holding stale values left by an
  earlier, wider solve of the same reused buffer. A stale `NaN`/`Inf`
  there was reported as a failed solve that had not happened, needlessly
  loosening ODE tolerances and, once the retry budget was spent,
  latching the loosened tolerance for the rest of the fit. Objective
  values for those methods may change slightly as a result.

- Fixed `est="vae"` freezing a declared covariate effect when the
  covariate reaches its coefficient’s model line only through an
  intermediate variable
  (e.g. `wt70 <- WT/70; ka <- exp(lka + beta*log(wt70) + eta.ka)`). The
  coefficient was mis-classified as a plain non-mu-referenced structural
  theta: frozen at its initial value under `nonMuTheta="none"` and,
  under `nonMuTheta="eta"`/`"fix"`, an eta was injected into the
  mu-referenced expression, erroring the fit (“2+ single population
  parameters in a single mu-referenced expression”).
  Covariate-coefficient detection now reads rxode2’s own
  `mu2RefCovariateReplaceDataFrame` (the same table `.uiModifyForCovs`
  folds into an `nlmixrMuDerCov#` column), which already recognizes the
  coefficient through the intermediate, so the declared effect is
  estimated in every `nonMuTheta` mode (issue
  [\#801](https://github.com/nlmixr2/nlmixr2est/issues/801)).

- Fixed `est="vae"` with `vaeControl(nonMuTheta="grad")` silently
  discarding every update to a residual-error parameter. An error
  parameter’s live value is the internal `a` vector, and the theta slot
  is rebuilt from it on each evaluation, so the gradient M-step’s
  theta-only write was overwritten before it was read (the `"regress"`
  path already wrote both). The residual was left near its starting
  value – on `theo_sd`, `add.sd` converged to 1.70 against 0.80 for
  `"regress"`, with an objective ~86 units worse – while the structural
  theta still looked correct. The gradient step now writes the error
  parameter back to `a`, and `"grad"` reaches a slightly better
  objective than `"regress"`.

- `est="vae"` with `vaeControl(nonMuTheta="grad")` now warm-starts a
  residual parameter from the closed-form moment estimate on its first
  gradient step, as the `"regress"` path already did. While the regress
  optimizer owns the error parameters the closed-form M-step leaves them
  alone, so a residual held its
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) value
  for the whole KL warmup and the gradient steps had to reach the
  optimum from there – a residual started far from it never arrived, and
  the result got worse the longer `klWarmup` was (on `theo_sd` starting
  `add.sd` at 3.0: 1.99 at `klWarmup=50` and 2.50 at 150, against 0.80
  for `"regress"`).

- `est="nlme"` now honors `sigdig` for the ODE solver tolerances. A
  reversed condition made
  [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)
  fall back to `atol=rtol=1e-4` whenever `sigdig` was set (i.e. always,
  since it defaults to `4`) and only pass `sigdig` through when it was
  `NULL`; the tolerances are now derived from `sigdig` like every other
  method.

- Fixed the FOCEi `scaleC` band guard corrupting `est="vae"` covariate
  selection. The guard only rescues a genuinely-computed
  derivative-based scaling constant (`> 0`) now; an uninitialized
  `scaleC` of exactly `0` is left for the usual min/max clamp instead of
  being overwritten with `|init|`. The overwrite had broken VAE
  covariate discovery on theophylline (no covariates selected, betas
  collapsed to `0`).

- `est="vae"` with `covariateSelection=FALSE` now estimates the
  covariate coefficients written into the model – both linear
  (`beta*WT`) and transformed (`beta*log(WT/70)`) effects – rather than
  holding them at their
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html) value.
  They are fit in place by the regress M-step regardless of `nonMuTheta`
  (previously fixed under `nonMuTheta="none"` and errored under
  `"fix"`/`"eta"`); a coefficient set with `ini(... ~ fix())` still
  stays fixed.

- `est="impmap"` now estimates the non-mu structural and residual-error
  thetas of a general (custom `ll()`) likelihood model. For such an
  endpoint `rx_pred_` is the log-likelihood itself and `rx_r_` is `0`,
  so the Gauss-Newton M-step skipped every observation (`V<=0`) and left
  those thetas frozen at their initial values; the M-step now uses the
  analytic `d(ll)/d(theta)` directly (empirical-Fisher information), so
  a raw `ll()` fit recovers the same parameters as the equivalent
  `add()` model.

- `est="npag"`/`est="npb"` no longer error with
  `unused argument: 'dfScan'` when the post-fit importance-sampling
  covariance is recomputed (the `dfScan` field leaked into the
  down-converted `foceiControl`).

- `est="npag"`/`est="npb"` with a transform-both-sides
  (`lnorm`/log/box-Cox) endpoint whose model prediction is non-positive
  at some observation (e.g. a pre-dose observation where the structural
  prediction is `0`) now records a note in the fit’s `$runInfo` instead
  of silently fitting the rxode2-floored value with no indication.

- `est="vae"` with `nonMuTheta="regress"` now shows the regressed
  non-mu-referenced thetas in the iteration table and parameter history.
  The M-step `bobyqa` regression already estimated them, but they were
  omitted from the printed parameter walk (only the latent-space thetas,
  omega, and residual error were shown), so their progress was
  invisible; they are now appended to each row with the correct
  back-transform.

- `est="vae"` covariate selection no longer silently selects nothing at
  32 candidate covariates. The best-subset step enumerated all `2^nCov`
  subsets, which is undefined behavior at `nCov = 32` (`1u << 32` wraps
  to `1`, so only the empty model was ever tried) and intractable well
  before that. It now uses an exact branch-and-bound over the same
  L0/BIC objective, returning the identical optimum while scaling to a
  few dozen covariates. The selection penalty now also follows the
  reference implementation’s warmup ramp, tunable via
  `vaeControl(covSelectAlpha=)` (default `2`, ramped to `1` over
  `klWarmup` iterations); ramp iterations are labeled `CovSel ramp` in
  the iteration table.

- `est="vae"` no longer errors with `replacement has 0 rows` on data
  that has no `AMT` column (dose-free datasets such as the neonate
  weight data); such rows are now treated as observations (`EVID = 0`).

- `est="saem"` no longer dies with `argument is of length zero` when
  building the SAEM model list. Some `rxode2` versions omit the `ar`
  column from a model’s `predDf`, and the SAEM autocorrelation helpers
  indexed that column directly; they now fall back to the `iniDf`
  (`err == "ar"`) representation when the column is absent.

- A mu-referenced or method-variant FOCEi fit (`ifocei`, `mfocei`,
  `foce`, `focep`, `agq`, `laplace`, and the `*f` fast variants such as
  `ifoceif`) that needed to restart – for example after a
  zero/bad-gradient theta reset – died with
  `focei$control must be a focei control object`. These controls are all
  built by
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  and then reclassed to their own class, so they do not carry
  `"foceiControl"` in their class vector, and the restart-path
  environment check rejected them even though the fit had been set up
  from a valid control. The check now recognises the whole FOCEi control
  family.

- Models that combine `linCmt()` with ODEs (for example a solved PK
  driving an effect-compartment ODE) now estimate correctly with the
  FOCEi and nlm families; the linear compartments are solved as ODEs for
  those methods. Previously the sensitivity compartments those methods
  add (one per eta for FOCEi, one per theta for nlm) shifted
  `depot`/`central` past the compartment numbers the data was translated
  against, so the dose silently landed in a sensitivity compartment,
  every prediction came back `0` and the objective function was
  meaningless. Since the model is then no longer mixing a solved system
  with ODEs, these fits now warn (recorded in `fit$runInfo`) that the
  analytic `linCmt()` could not be used. `est="saem"` was never
  affected, keeps the analytic `linCmt()` and does not warn, as do
  `linCmt()` models with no other ODE
  ([\#286](https://github.com/nlmixr2/nlmixr2est/issues/286)).

- `est="saem"` no longer estimates a
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed theta that has no eta
  attached to it; such a parameter now stays at its initial estimate, as
  it already did for the FOCEi family. The direct phi0 optimization
  (`nonMuTheta="regress"`, and general-likelihood models) takes over
  phi0 partway through the fit and skips the update that restores fixed
  values, so a fixed non-mu-referenced theta drifted off its initial
  estimate. Estimates of non-fixed parameters are unchanged.

- `foceiControl(freezeResidGrad=TRUE)` (the default) no longer makes a
  fit die with “maximum number of theta resets (10) exceeded”. The base
  solve that caches the states/EBEs for the frozen gradient ran without
  the gradient flag set, so an ETA-drift theta reset raised inside a
  gradient restarted the whole fit – on every gradient, until the reset
  limit tripped
  ([\#641](https://github.com/nlmixr2/nlmixr2est/issues/641)).

- A model that combines an inter-occasion variability (IOV) term with a
  zero inter-individual variability eta on another parameter (for
  example `eta.ka ~ 0` alongside `iov.cl ~ 0.1 | occ`) no longer fails
  with “initial ‘omega’ matrix inverse is non-positive definite”. With
  IOV present the omega is a per-condition list, so the zero-eta
  detector could not read the eta names and left the zero eta in the
  matrix, making it singular; the zero eta is now detected and removed
  as usual. Restoring the original model after such a fit also no longer
  errors for `est="saem"` (including `table=list(cwres=TRUE)`), where
  the IOV eta is re-expressed as per-occasion id-level etas
  ([\#627](https://github.com/nlmixr2/nlmixr2est/issues/627)).

- `est="saem"` no longer collapses subjects that combine two dosing
  episodes with overlapping clock times separated by an `evid=4` reset –
  for example a crossover where an IV arm and a depot (`f(depot)`) arm
  share the same times. SAEM solves each subject in the ODE solver’s
  internal time-sorted order, which relocated the reset ahead of the
  first episode’s observations and merged the two episodes into one
  trajectory; SAEM then reported a nearly constant `PRED` and a grossly
  inflated residual (`focei`/`posthoc` already handled this correctly).
  The reset episodes are now offset internally so the solve times
  increase within a subject, matching
  [`rxSolve()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)/`focei`;
  predictions are unchanged because only time-since-reset matters
  ([\#455](https://github.com/nlmixr2/nlmixr2est/issues/455)).

- The `est="fo"`/`est="foi"` linearization pass returned an intermediate
  fit object with an empty `control`, so `.updateParFixed()` silently
  fell back to default table settings (`ci`/`sigdigTable`) instead of
  the fit’s control
  ([\#517](https://github.com/nlmixr2/nlmixr2est/issues/517)). The
  FO/FOI fit now carries its control, and an intermediate fit without a
  method-specific `nmObjGetControl` surfaces its stored control rather
  than returning `NULL`.

- `est="nlme"` now accepts the common `print` control alias, so
  `nlmixr2(..., "nlme", list(print=0))` no longer errors with
  `unused argument: 'print'`. `nlme` prints through its own `verbose`
  option, so `print` maps to it (`print=0` runs quietly, any positive
  value is verbose); an explicit `verbose` is still honored when `print`
  is not supplied.

- FOCEi/FOCE models with a trigonometric term whose argument is a
  compound expression divided by something (for example a sinusoidal
  enterohepatic-cycle release
  `sin(2 * 3.14 * (time - mtime1) / period)`) no longer fail to build
  with “too few arguments to function ‘sin’”. The fix is in `rxode2`’s
  `rxFromSE()` (which was dropping the whole argument, emitting
  [`sin()`](https://rdrr.io/r/base/Trig.html)); a regression test is
  added here (nlmixr2/nlmixr2est#513).

- FOCEi now estimates a population parameter that is initialized at
  exactly `0` (e.g. a covariate effect or an additive term) instead of
  leaving it frozen at its starting value. The default scaling constant
  is `1/|initPar|`, which is `Inf` when `initPar` is `0`; it clamped to
  `scaleCmax` and made the parameter effectively unoptimizable.
  `getScaleC()` now falls back to unit scaling when the initial estimate
  is `0`.

- A single-subject / fixed-effect (“N of 1”) model – one whose only
  random effects are fixed to zero, which are dropped before estimation
  – now gives an actionable error when a method that requires random
  effects (`fo`, `foi`, `saem`, `nlme`) is used, pointing to methods
  that can fit it (`focei`, `foce`, or a population method such as
  `nlminb`, `bobyqa` or `nls`). The error also keeps the user’s original
  model name instead of reporting the internal `.mod` (issue
  [\#493](https://github.com/nlmixr2/nlmixr2est/issues/493)).

- A focei model whose predictions do not depend on any random effect
  (for example `y ~ dpois(rate)` where `rate` is a fixed population
  parameter rather than a model-predicted value) no longer reports the
  generic “Aborted calculation” message. The underlying cause is raised
  directly with guidance on linking each endpoint’s distribution
  parameter to an eta-varying model quantity
  ([\#515](https://github.com/nlmixr2/nlmixr2est/issues/515)).

- `est="saem"`’s “mis-match in nbr endpoints in model & in data” error
  is now actionable: it reports the number of endpoints in the model
  versus the data, lists the observation compartments found in the data,
  and points the user to check that the `CMT`/`DVID` values match the
  number of model endpoints (error terms). This is the common case of a
  dataset with extra `DVID` levels that the model has no matching
  endpoint for (issue
  [\#579](https://github.com/nlmixr2/nlmixr2est/issues/579)).

- `est="emvi"`/`est="fbvi"` now reject a mixture (`mix()`) model up
  front with a clear message
  ([`rxode2::assertRxUiNoMix`](https://nlmixr2.github.io/rxode2/reference/assertRxUi.html))
  instead of running a wrong fit that ignored the mixture structure and
  then failed late in the output tables with a cryptic “the
  probabilities in a mixture must sum to a number between 0 and 1, they
  sum to: 0”.

#### Estimation and convergence

- A FOCEI fit that hits a theta reset and then restarts no longer aborts
  with
  `Assertion on 'fitEnv$etaObj$ID' failed: Must be of type 'integer', not 'factor'`.
  The restart re-validated the previous attempt’s `etaObf`, whose `ID`
  column is a factor of the original subject IDs; it is now coerced back
  to an integer so a genuinely non-converging fit reports its real
  reason instead of this spurious assertion
  ([\#470](https://github.com/nlmixr2/nlmixr2est/issues/470)).

- Fixed the `est = "agq"` quadrature node scaling. The adaptive
  Gauss-Hermite nodes were placed without the change-of-variable factor,
  so increasing `nAGQ` did not converge to the marginal likelihood – it
  converged to a wrong value (still better than Laplace, so the
  objective looked reasonable). The nodes are Gauss-Hermite for the
  `e^{-x^2}` kernel while the integral has an `e^{-z'z/2}` kernel, so
  they belong at `sqrt(2) * chol(Ht)^-1 * x` with an `exp(x'x)` untilt.
  With the fix the objective converges to the exact marginal likelihood
  as `nAGQ` grows. Every `nAGQ > 1` objective value (and any standard
  errors derived from it) changes; `focei`/`foce`/`fo`/`laplace` are
  unaffected.

- The analytic covariance (`covType = "analytic"`) now falls back to
  finite differences under `cholSECov = TRUE`: the covariance step
  re-factors the eta Hessian with the generalized Cholesky, which for a
  non-positive-definite `Ht` differs from the
  [`chol()`](https://rdrr.io/r/base/chol.html) the analytic observed
  information assumes.

- Fixed the `fast = TRUE` analytic gradient for models whose residual
  variance depends on the prediction (`prop`, `add+prop`, `combined1`,
  `pow`, `add+pow`): a determinant chain-rule aliasing injected a
  spurious term.

- Fixed the `fast = TRUE` analytic gradient/covariance for a random
  effect shared across parameters, enabled sensitivity reuse for a
  covariate on an eta-less parameter, and fixed the gradient never being
  used live (it read finalize-only state and silently fell back to
  finite differences).

- Fixed the FOCE (`interaction = FALSE`) objective and empirical-Bayes
  estimates: the residual variance is now supplied at the `eta = 0`
  prediction, so ODE and `linCmt()` FOCE agree and match the NONMEM
  reference.

- Bounded the Shi (2021) finite-difference step so a curvature-free
  search can no longer corrupt the shared solver state.

- Fixed `muModel = "lin"`/`"irls"` erroring with two or more covariate
  expressions
  ([\#711](https://github.com/nlmixr2/nlmixr2est/issues/711)) and the
  user-fixed covariate-coefficient regression bias.

- Fixed `impmapControl(impSeed = )` being ignored.

- FOCEI now updates additive mu-referenced population parameters with
  large-magnitude initial estimates
  ([\#641](https://github.com/nlmixr2/nlmixr2est/issues/641)).

- FOCEI theta resets now keep every reset population parameter inside
  its bounds instead of restarting the optimization out of range, and
  stop with an informative error when a parameter’s bounds are
  infeasible
  ([\#454](https://github.com/nlmixr2/nlmixr2est/issues/454)).

#### Covariance and standard errors

- `setCov(fit, "analytic")` no longer silently installs (and mislabels)
  the `"r,s"` finite-difference covariance when the analytic covariance
  cannot be computed for the model; the fit’s covariance is left
  unchanged instead.

- `fit$etaSE` columns are now labeled `se(<eta>)` (matching
  `fit$etaRSE`’s `rse(<eta>)%`); the label was previously applied to a
  matrix’s [`names()`](https://rdrr.io/r/base/names.html) (a no-op) so
  the columns came back as bare eta names.

- `covMethod = "r"`/`"s"`/`"r,s"` standard errors were inflated by a
  constant factor (`sqrt(2)` for `"r"`, `2` for `"s"`) from using
  `2*R^-1`/`4*S^-1`; they now match NONMEM `$COV`
  ([\#666](https://github.com/nlmixr2/nlmixr2est/issues/666)).

- A bounded-parameter fit under an unbounded method (e.g. `saem`) leaked
  the internal `rxBoundedTr.<name>` into `$cov` without the
  back-transform Jacobian; `$cov` is now renamed to the original
  parameters and Jacobian-corrected.

- The analytic FOCE/foce+ covariance no longer falls out of bounds (from
  dropped `eta = 0` solve slots) to the finite-difference Hessian; the
  general `(f,R)` covariance reports `covMethod = "analytic"` (was
  `"r"`), and
  `foceiCovAnalytic()`/[`getVarCov()`](https://rdrr.io/pkg/nlme/man/getVarCov.html)
  reproduce it instead of falling back.

- Fixed a segfault in the analytic covariance for out-of-scope models
  (the augmented build freed the fit’s solve before the
  finite-difference fallback ran), and the sign of the M2 upper-tail
  term in the censored inner gradient.

- The mu-referenced/irls FOCEI-family fits (`mfocei`/`ifocei`/…) now
  report `Condition#(Cov)`/`Condition#(Cor)` in `$objDf`; the post-fit
  covariance install skipped them because the fit tables were rendered
  before the full-model covariance was recomputed.

- Converting a fit to a different covariance
  ([`setCov()`](https://nlmixr2.github.io/nlmixr2est/reference/setCov.md),
  [`getVarCov()`](https://rdrr.io/pkg/nlme/man/getVarCov.html)) now
  refreshes `Condition#(Cov)`/`Condition#(Cor)` and the eigen
  diagnostics from the newly installed covariance instead of leaving the
  previous method’s values in place.

- SAEM `covMethod = "fim"` adds the mu-block Hessian (was indefinite /
  NaN SEs), and `"fim"`/`"sa"` report off-diagonal Omega and combined
  residual SEs. Fixed `covMethod = "linFim"` and the SAEM covariance
  erroring for a single population/covariate parameter, and `cov2cor`
  for a one-nonzero-diagonal Omega.

#### Crashes and stability

- Fixed a Windows heap-corruption segfault at more than one core (rxode2
  saw every worker as thread 0); the inner loops now pass the real
  thread id.

- Fixed a segfault in `est = "vae"` (thread count capped at the solve’s
  core count) and in `nlmSetup` on the first estimator call of a
  session.

- Fixed FOCEi aborting with `Cube::slice(): index out of bounds` when
  `mceta >= 1` and `maxInnerIterations == 0`, and a heap-buffer overflow
  / wrong back-transform in SAEM Box-Cox residual models.

- A non-positive-definite `Omega` is projected to the nearest PD matrix
  (SAEM mid-run, with a `fit$runInfo` warning; and the sym-inv-chol
  setup for a degenerate fit) so residual/table diagnostics still run;
  NPDE with a degenerate simulated covariance sets the subject’s NPDE to
  `NA` instead of aborting.

- Fixed a segfault when a dataset has no observed subject at all (every
  subject is a placeholder with no `EVID==0` row, as in an
  aggregate-data output eval such as `babelmixr2`/`admixr2`). The
  no-observation-subject drop now keeps the rows when there is no
  observed subject to fall back to, and `foceiSetup_` no longer reads an
  empty id vector out of bounds.
  [`.nlmSetupEnv()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmSetupEnv.md)
  also now supplies a default `iterPrintControl` when an external caller
  omits it, instead of erroring with
  `Index out of bounds: [index='iterPrintControl']`.

#### Output, tables, and printing

- `est="saem"` with an estimated covariate effect on a time-varying
  covariate inside a mu-referenced expression (for example
  `expit(bvm + beta_F60*F60 + eta.bv)` with `F60` changing within a
  subject) now names its thetas correctly. The estimates were right, but
  the theta table,
  [`fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html),
  `$parFixedDf` and the parameter history put the names in the wrong
  order, so values (including
  [`fix()`](https://rdrr.io/r/utils/fix.html)ed ones) appeared under
  other parameters’ names and anything later computed from the named
  values, such as `setOfv(fit, "focei")`, used the wrong ones.

- [`vpcSimExpand()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSimExpand.md)
  no longer merges the entire observed dataset into the simulation when
  a requested `extra` column is missing: a dropped filter result meant
  an unknown column (e.g. a misspelled `stratify` in `vpcPlot()`)
  spliced every observed column into the simulation, and valid columns
  dragged the rest of the observed data along with them (colliding with
  the simulation’s own, e.g. `time.x`/`time.y`). Only the requested
  columns are merged now, and a column found in neither the simulation
  nor the data warns and is ignored
  ([\#830](https://github.com/nlmixr2/nlmixr2est/issues/830)).

- For models without etas, the `BSV(SD)` and `Shrink(SD)%` columns are
  no longer added to `$parFixed` and `$parFixedDf`; they were always
  blank for these models
  ([\#355](https://github.com/nlmixr2/nlmixr2est/issues/355)).

- Model-defined variables (e.g. `ka`, `cl`, `v`, `tad`, `dosenum`, and
  any user-added line such as `WT.OUT <- WT`) are now included in the
  output table whether or not `cwres` is requested. Previously
  `tableControl(cwres=FALSE)` dropped these columns while `cwres=TRUE`
  (the default) kept them, so the same model produced different output
  columns depending on the residual request
  ([\#497](https://github.com/nlmixr2/nlmixr2est/issues/497)).

- A zero-fixed eta (e.g. `bsva ~ 0`) is again restored into the fitted
  model’s
  [`ini()`](https://nlmixr2.github.io/rxode2/reference/ini.html)/[`model()`](https://nlmixr2.github.io/rxode2/reference/model.html)
  blocks when the estimation makes a nested
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  call (e.g. adding the focei objective or CWRES), so
  `fit |> ini(bsva ~ 0.1)` works; the nested call used to wipe the
  restore info held in a global
  ([\#741](https://github.com/nlmixr2/nlmixr2est/issues/741)).

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) now works on
  a `focei` fit whose model has a zero-fixed eta that appears in the
  prediction (e.g. `eta.v ~ 0` used in both the ODE and the residual),
  instead of erroring with
  `parameter(s) are required for solving: eta.v`; the simulation model
  drops the zero eta consistently with `saem`
  ([\#514](https://github.com/nlmixr2/nlmixr2est/issues/514)).

- `laplace`/`agq` family fits label their `$objDf` row
  `Laplace`/`AGQ<n>` (matching `$ofvType`) instead of `FOCEi`;
  previously the default `interaction=TRUE` made the interaction label
  win over the quadrature one. The quadrature objective stays the active
  one after CWRES; `setOfv(fit, "focei")` (and
  [`addCwres()`](https://nlmixr2.github.io/nlmixr2est/reference/addCwres.md))
  now evaluate the true focei objective on a quadrature fit instead of
  re-labeling its quadrature value.

- Restored the `Function Val.` objective column and the `$parFixed`
  shrinkage coloring; periodic headers now repeat only the column
  labels.

- `$parFixed` honors a user `sigdig`/`ci` for fits with literally-fixed
  parameters.

- Literally-fixed population parameters now report their
  back-transformed value (`exp`/`expit`/`probitInv`) in the
  `Back-transformed` column instead of the raw log/logit-scale estimate.

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) now keeps the
  fit’s original subject ids: the returned `id` factor carries the
  actual (character/factor) ids from the fit instead of the internal
  integer re-numbering
  ([\#450](https://github.com/nlmixr2/nlmixr2est/issues/450)).

- `vpcSim(fit, pred=TRUE)` (and hence VPC plots with a `pred` line) now
  works for models with IOV. With IOV the fit’s `omega` is a list of
  matrices (`id` plus one per occasion level), which the `pred` path
  treated as a single matrix and errored with
  `invalid 'times' argument`; the population prediction now zeros every
  random effect across all omega levels
  ([\#629](https://github.com/nlmixr2/nlmixr2est/issues/629)).

- `fit$time` again attributes model build/compile to `setup`/`configure`
  (and the nlm family times setup/optimize) instead of `other`.

- Aggregated ODE-solve warnings report the real subject id;
  `parHistData` shows mixture-probability parameters on the natural
  scale and `fit$mixList` returns all components; iteration printing
  labels the estimation phase (`Burn in`/ `KL anneal`/`EM`/`Smooth` for
  vae, `SA`/`EM` for saem).

- `fast = TRUE` with a `linCmt()` model downgrades to `fast = FALSE`
  with a message instead of silently falling back per gradient call.

- `est = "vae"` with automatic covariate selection now reports the
  selected covariate coefficients (`beta_<par>_<cov>`) in
  `$parFixed`/`$parFixedDf` instead of dropping them when a population
  parameter is fixed, and the covariate-bearing mu-parameters
  back-transform (`exp`) instead of printing on the raw log scale.

- `est = "vae"` no longer errors with `cannot find parameter 'NA'` when
  a structural (mu-referenced) parameter is fixed with
  [`fix()`](https://rdrr.io/r/utils/fix.html); its random effect is kept
  (variance estimated) with the fixed value carried in the model.

#### Data handling

- SAEM no longer errors with `No data with ID` for a dose-only subject;
  observation-less subjects are dropped before estimation and
  re-inserted into the output with a population `PRED` and `NA`
  individual columns, like FOCEi
  ([\#687](https://github.com/nlmixr2/nlmixr2est/issues/687)).

- FOCEi no longer errors with
  `'names' attribute [n] must be the same length as the vector [m]` when
  a subject’s records are all removed during data translation
  (e.g. every `TIME` is `NA`). Such a subject vanishes from the
  processed data entirely rather than losing only its observations, so
  it is now detected and dropped from the subject index alongside
  observation-less subjects
  ([\#606](https://github.com/nlmixr2/nlmixr2est/issues/606)).

- Fixed
  [`nlmControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmControl.md)
  listing `eventSens`/`sensMethod` twice. The “initial ETAs were nudged”
  warning fires only when a nudge actually happened, and a non-default
  `mceta` on a fully mu-referenced model falls back to the default with
  a warning. `saemControl(covMethod = "")` (skip covariance) no longer
  errors.

#### Other

- [`nlmixr2fix()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2fix.md)
  now actually repairs serialized fit components: it previously tested
  the component name (not the object) for rawness, so the repair loop
  never ran, and a successful qs2 read was discarded.

- Fixed `$parFixed` reporting an uninitialized-memory denormal (e.g.
  `9.4e-323`) as a residual-error parameter’s `SE`/`%RSE` for SAEM fits
  ([\#816](https://github.com/nlmixr2/nlmixr2est/issues/816)). The
  finalization filled theta SEs positionally from a covariance that does
  not span the residual thetas, reading past the end of its diagonal;
  the SE fill now maps by the covariance dimnames. Post-fit covariance
  installs also refresh the displayed `$parFixed` (previously only
  `$parFixedDf` was updated), so the residual `SE`, `%RSE`, and
  confidence interval now carry `sqrt(diag(fit$cov))`; a theta with no
  covariance row gets a blank `SE` instead of garbage.

- A non-default confidence level (e.g. `saemControl(ci=0.8)`) is now
  honored when a covariance install refreshes `$parFixed`. The refresh
  read `ci` from the model rather than the fit’s control, so it fell
  back to `0.95`: the column was labeled `Back-transformed(95%CI)` over
  an 80% interval, and any interval it recomputed used the wrong level.

#### Internal

- Removed an unreachable duplicate `missingTable` default assignment in
  `nlmixr2Est0()` (issue
  [\#385](https://github.com/nlmixr2/nlmixr2est/issues/385)); the
  earlier default already fixes the value, so the second block could
  never run. No change to fit results.

- Removed the last bare `Rf_error` call from the C++ sources (issue
  [\#632](https://github.com/nlmixr2/nlmixr2est/issues/632)): the
  [`Rcpp::compileAttributes()`](https://rdrr.io/pkg/Rcpp/man/compileAttributes.html)
  output now emits the parenthesized `(Rf_error)` form, and the internal
  `rxError` macro was switched to `(Rf_error)` as well, so the package
  no longer trips Rcpp’s upcoming `Rf_error` deprecation warning
  (RcppCore/Rcpp#1247). The C `.Call` entry-point validators keep their
  justified `Rf_errorcall` uses.

- Consolidated data preparation and the nlm-family control/fit
  functions, and the analytic-covariance augmented model now uses
  rxode2’s chunked `rxOptExpr()`; no change to fit results. The test
  suite runs a single testthat worker on CI/CRAN and parallel elsewhere,
  with within-solve threads capped to 2 on CRAN.

## nlmixr2est 6.1.0

- Added focei, foce, foi, fo mixture support in `nlmixr2est`

- Fix `focei` mixture models with llik residual distributions erroring
  when a model had exactly one mixture probability parameter

- Fix `fit$mixList` returning only the first mixture component

- `parHistData` Back-Transformed rows now show mixture probability
  parameters on the natural probability scale (0, 1) instead of the raw
  mlogit estimation scale.

- Fix issue 641: FOCEI now updates additive mu-referenced population
  parameters whose initial estimates are large in magnitude. Previously
  a missing branch in `.foceiOptEnvSetupScaleC()` let `scaleC` fall
  through to the C++ default of `1/|init|`, which mapped unit steps in
  scaled space to negligible steps in unscaled space and effectively
  pinned such parameters at their initial value (e.g. `tvemax <- -40`
  with no transform).

- When model estimation fails, all errors raised during the run are now
  collected and reported together, instead of only the last error. This
  is supported by a new `collectErr` argument to the internal
  [`.collectWarn()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-collectWarn.md)
  helper, which captures errors alongside warnings and returns them in
  the `error` element of its result list. As a result, errors hidden by
  `on.exit({rxode2::rxProgressAbort()})` handlers (such as the “Aborted
  calculation” message reported in issue 607) no longer mask the
  underlying cause; both the inner stop message and any follow-up error
  from `on.exit` are now reported to the user. parameters on the natural
  probability scale instead of the raw mlogit scale. parameters on the
  natural probability scale

- Hardened mixture-model (`mix()`) estimation: clearer errors for
  `est="nlme"` and invalid initial probabilities, warnings for
  underflowing/collapsing mixture probabilities, and a fix for the SAEM
  omega-diagonal floor being raised outside mixture fits

- Fix segfault in `nlmSetup` on the first estimator call of a fresh R
  session for pooled estimators

- Guard against null pointer arithmetic in inner.cpp

- Use OpenMP threading for S matrix calculation

- Use OpenMP threading while calculating NPDEs

## nlmixr2est 6.0.1

CRAN release: 2026-06-03

- Fix LTO violation as requested by CRAN by adding
  -DARMA_DONT_USE_OPENMP to PKG_CXXFLAGS in src/Makevars.in

- Require rxode2 5.1.2 which has the fixed M1-san issues observed here.

## nlmixr2est 6.0.0

CRAN release: 2026-05-31

- `focei`, `foce`, `fo`, `laplace`, and `agq` have all been successfully
  made thread safe and parallelized (for a single CPU). The default
  tolerance relaxation for difficult to solve ODEs has been changed to
  per individual instead of for the entire population (which is a
  breaking change, so major release). This should allow more precision
  for a majority of the subjects in the optimization process.

- Add `predict(fit, level="ipred")`, `predict(fit, level="individual")`
  or `predict(fit, level=1)` to predict individual fits (with possibly a
  new dataset).

- Change test files to `.rds` files

- Drop magrittr `%>%` in favor of `|>`.

- **Breaking change:** Minimum R version increased from 4.0 to 4.1.0.
  This change is required to support the native pipe operator `|>`.
  Users on R \< 4.1.0 will need to upgrade R to install this version of
  nlmixr2est.

- Bug fixes for deparsing nlmixr2 control objects

- `nlm` and related pooled methods now run in parallel (based on ID)

- Tests are optimized to reduce redundant fits and run in parallel.

- `nlm` (and related pooled optimizers: `bobyqa`, `newuoa`, `uobyqa`,
  `n1qn1`, `lbfgsb3c`, `optim`, `nlminb`) now support the same censoring
  behavior (M2/M3/M4) as FOCEI and SAEM. The `$censInformation` field is
  populated for these fits in the same way as FOCEI/SAEM.

- [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  and
  [`laplaceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/laplaceControl.md)
  now have
  [`rxUiDeparse()`](https://nlmixr2.github.io/rxode2/reference/rxUiDeparse.html)
  methods so they can be saved better in packages like `nlmixr2save` and
  `shinyMixR`.

- Added new `outerOpt`; methods to `focei` and related methods (`agq`,
  `laplace`, `foce`, `fo`, `foi`): “uobyqa” and “newuoa”.

- `saem` and other methods now respect bounds by default by internally
  adding the appropriate transform and then applying the
  back-transformation just before returning.

  For parameters that are mu-referenced, this breaks mu-referencing.
  When it breaks mu-referencing there is a warning issued. The best
  practice is still to have unbounded parameters with mu-referencing.

  If you want to ignore this behavior you may use
  `control=list(boundedTransform=FALSE)` or for saem
  `control=saemControl(boundedTransform=FALSE)`

- The mu referencing covariate procedure was made less fragile to
  support mu referencing in conjunction with iov and bounded parameter
  transformations.

- Add some bench-marking capabilities and small speed fixes for
  focei/saem

## nlmixr2est 5.0.0

- Remove `qs` and change to `qs2`. This breaks backward compatibility.

- Default to non-compressed nlmixr2 objects

## nlmixr2est 4.1.1

CRAN release: 2025-10-09

- Request nlmixr2est’s pre-processing hooks for
  [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html),
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  and `$simInfo`, which fixes augPred in cases where `etas=0` are used
  in `nlmixr2`
  ([\#587](https://github.com/nlmixr2/nlmixr2est/issues/587))

- Fix scale.h so that `scaleType="none"` does not also require
  `scaleTo=0`

- Request Armadillo 15 with the special flag in the new `RcppArmadillo`

- Fix `focei` without etas (and without log-likelihood normal) to run
  `ELS` (See [\#590](https://github.com/nlmixr2/nlmixr2est/issues/590)).

- Change the IOV implementation
  ([\#596](https://github.com/nlmixr2/nlmixr2est/issues/596)):

  - Now shows estimates as `CV%` or `sd` without shrinkage calculation.
  - Allow different forms of `iov` estimation, controlled by `iovXform`.
  - Retains the `iov` parameter(s) in the output `data.frame`.
  - With `iov`, the `$omega` shows a list of variability by the
    conditioning variable(s).
  - `fit$iov` will show the IOV deviations by the conditioning
    variables(s) with the exception of `id`
  - IOV models can be used in other estimation methods and inherits the
    ETA values.

- Added `$etaMat` method for `nlmixr2` fits to give the value that needs
  to be passed between each estimation method (related to iov
  [\#596](https://github.com/nlmixr2/nlmixr2est/issues/596))

## nlmixr2est 4.1.0

CRAN release: 2025-08-29

- Updated inferring the estimation method from the control object.
  Requires the control object to have a class of length one and match
  the estimation method. For example
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  would assume that the estimation method is related to `focei`.

- Changed Rstudio completion to not evaluate (in case it gets turned on
  for data.frames) (See
  [\#568](https://github.com/nlmixr2/nlmixr2est/issues/568))

- Turned on data completion for items like `$fitMergeInner`

- **Breaking change:** Changed the estimation method `posthoc` to add
  tables and calculate the covariance by default. It is now a method
  with it’s own control,
  [`posthocControl()`](https://nlmixr2.github.io/nlmixr2est/reference/posthocControl.md).
  As previously the default is not to include the interaction term (but
  you can turn it on with `posthocControl(interaction=TRUE)`).

- Added
  [`foceControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceControl.md),
  [`foControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foControl.md)
  and
  [`foiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foiControl.md)
  for the `foce`, `fo` and `foi` methods, respectively. They try to
  convert the related control structures to the correct control
  structure for the estimation method.

- Added iov support for `focei`, `foce`, and `saem`
  ([\#614](https://github.com/nlmixr2/nlmixr2est/issues/614))

- Added new estimation method `agq` which uses adaptive Gauss-Hermite
  Quadrature to fit a nonlinear-mixed effect model. In this method, you
  can choose the number of quadrature points to estimate the likelihood,
  with higher numbers giving more accurate likelihoods. The AGQ
  implementation in nlmixr2est allows you to specify the number of
  quadrature points via the
  [`agqControl()`](https://nlmixr2.github.io/nlmixr2est/reference/agqControl.md)
  function, and supports both single and multiple subject models. This
  method is particularly useful for models where accurate likelihood
  estimation is critical.

- Also added a `laplace` method which is the same as `agq` with 1 node
  (and is numerically the same as `focei`, `foce` or log-likelihood
  `focei`/`laplace`, etc), but uses the `agq` routine.

- Fixed saem mu-reference display by not compressing the internal item
  `saem0`.

## nlmixr2est 4.0.2

CRAN release: 2025-07-24

- The loading and unloading of DLLs has been minimized in this version
  of nlmixr2est. This avoids loading/reloading the same DLLs and causing
  the CRAN mac m1 ASAN/USBAN false positive issue observed in CRAN.

- Additionally a new function `nlmixr2fix(fit)` has been added to
  `nlmixr2est`. It attempts to make the fit loaded from a different
  version of nlmixr2 compatible with nlmixr2 4.0. It also prints out the
  versions of `nlmixr2` that were used when creating this fit. With this
  information you are more likely to find a way to use the fit in your
  current session (or in an old session). (Issue
  [\#562](https://github.com/nlmixr2/nlmixr2est/issues/562))

## nlmixr2est 4.0.1

CRAN release: 2025-07-19

- Initialize lbfgsb3 error message to an empty string to address
  valgrind finding (as requested by CRAN).

## nlmixr2est 4.0.0

CRAN release: 2025-07-15

- When using a model to start a new focei model, the ETAs from the last
  fit are used as the starting point. Now you can use
  `foceiControl(etaMat=NA)` to skip this and use `eta=0` for all items.

- When using `foceiControl(etaMat=fit)`, this will extract the ETAs from
  a fit for use in the next optimization.

- When using a `foceiControl(etaMat=)` option nlmixr2 no longer only
  evaluates the inner problem with the `etaMat` value.

- Add `mceta` option to `"focei"`.

  - `mceta=-1` is the default; the eta restarts at the best eta from the
    last step to start the inner optimization.
  - `mceta=0` the eta starts at `0` to start the inner optimization.
  - `mceta=1` the eta starts at either `0` or the best `eta`, which ever
    gives the lowest objective function to start the inner optimization.
  - `mceta=n` under the assumption of `omega` sample `n-1` `eta` values
    and use the lowest objective function of eta sampled, last best eta
    and eta=0 to start the inner optimization.

- Fix Rstudio print (issue
  [\#536](https://github.com/nlmixr2/nlmixr2est/issues/536))

- Support rxode2’s new `+var()` definition in `saem`

- Support literal fixing of residuals
  ([\#524](https://github.com/nlmixr2/nlmixr2est/issues/524)). All
  methods that support a literal fix of residuals have an option
  `literalFixRes` which defaults to `TRUE`. To get the behavior from
  older models you can use `literalFixRes=FALSE`

- More detailed error messages will be reported for models with errors

## nlmixr2est 3.0.4

CRAN release: 2025-02-18

- More robust covariance calculation in `focei`.

- Allow hook mechanism to handle piped arguments.

- Fix for when output message from optimizing doesn’t print well
  ([\#325](https://github.com/nlmixr2/nlmixr2est/issues/325))

## nlmixr2est 3.0.3

CRAN release: 2025-01-18

- Moved data check for covariates and required data items to a
  pre-processing step. This fixes
  [\#499](https://github.com/nlmixr2/nlmixr2est/issues/499). Each method
  that needs to have a covariate check needs to have a property
  `covPresent`. For example to apply the covariate data check to the
  `focei` method you need
  `attr(nlmixr2Est.focei, "covPresent") <- TRUE`.

- Bug fix for non-mu referenced etas when combined with mu referenced
  covariate values. (See
  [\#498](https://github.com/nlmixr2/nlmixr2est/issues/498))

- Changed option for `"saem"` to have `literalFix=FALSE`. This makes
  mu-referencing work better when fixing a population value.

## nlmixr2est 3.0.2

CRAN release: 2024-11-23

- Fix bug where models where omega boundary warnings caused problems in
  estimation ([\#490](https://github.com/nlmixr2/nlmixr2est/issues/490))

- Created a new api for pre-processing ui, allowing adding arbitrary
  hooks. As written now, this includes literal fix and zero omega as
  well as added the new rxode2 ui processing.

- Fixed compilation to only use -I in most systems for maximum
  compatibility

## nlmixr2est 3.0.1

CRAN release: 2024-10-22

### New features

- Now when optimizing only a single parameter with `focei`-family, will
  change to use
  [`stats::optimize()`](https://rdrr.io/r/stats/optimize.html) for the
  outer problem
  ([\#481](https://github.com/nlmixr2/nlmixr2est/issues/481))

- When estimating with all fixed population parameters, do a posthoc
  estimation.

- Internally removed
  [`assignInMyNamespace()`](https://rdrr.io/r/utils/getFromNamespace.html)
  replacing with `nlmixr2global`, which fixes some edge case bugs where
  the nlmixr2 environment was not reset properly.

- Treated edge case where all initial parameters are zero and change
  scaling from scaled to unscaled
  ([\#486](https://github.com/nlmixr2/nlmixr2est/issues/486))

- Added `mu`4 referencing that will change string expressions to
  `rxode2` numeric values. This allows derived strings to also be
  treated as `mu` expressions
  ([\#484](https://github.com/nlmixr2/nlmixr2est/issues/484))

### Bug Fixes

- Fix `focei` covariance step when many `omega` values are fixed
  [\#482](https://github.com/nlmixr2/nlmixr2est/issues/482)

## nlmixr2est 3.0.0

CRAN release: 2024-09-18

- No binary linking to `rxode2`, `lbfgsb3c` and `n1q1`, which means that
  updating these will not make `nlmixr2est` crash without recompiling.

- New `mu`3 referencing will take context from the model to see if the
  algebraic expression can be completed from defined model variables;
  These variable would have to be unique.

## nlmixr2est 2.2.2

CRAN release: 2024-05-28

### Breaking changes

- Saem non-mu reference input parameters/covariates were fixed so they
  work correctly with fixed parameters (Issue
  [\#445](https://github.com/nlmixr2/nlmixr2est/issues/445))

- Focei changed back to having a lower bound for standard deviations
  when not specified. This means that best model fits may change. You
  can revert to the old settings by using
  `foceiControl(sdLowerFact=0.0)`. You can also change the factors to
  other values than the default value, that is
  `foceiControl(sdLowerFact=0.000001)` for instance which would multiply
  the initial value by `0.000001` when either the lower bound isn’t
  specified or the lower bound is specified as zero for the error
  estimates related to error-based standard deviations.

- In `nlmixr2`, expressions are optimized. Because of that optimization,
  numerical rounding differences can cause different directions in
  optimization when fixing parameters in the model vs. fixing the
  parameters manually.

  This means that the fixed parameters in a model vs hard-coded fixed
  parameters could give different values in the final model.

  A new option `literalFix` was introduced which change the fixed
  population parameters to constants in the model while running the
  optimization. This makes the output of fixing within the model and
  fixing manually the same (which is what is likely expected). The
  default is for this to be turned on (ie. `literalFix=TRUE`). You can
  get back the old behavior by using the option `literalFix=FALSE`.

- In `saem`, the monte-carlo sampling occurs for all parameters
  including non-informative ETAs. A fix ensure that non-informative etas
  in `saem` are fixed to zero while sampling the `phi` values. This may
  change results for models with uninformative etas. To ignore the
  uninformative etas with `saem` you ca use use the prior `saem`
  handling with `saemControl(handleUninformativeEtas=FALSE)`.

### New features

- Gracefully degrade when \$cov is not in the right form (see
  [\#423](https://github.com/nlmixr2/nlmixr2est/issues/423))

- Add support for PopED in place solving (used in babelmixr2)

- If `est=foceiControl()` or other nlmixr2 control with the class
  `foceiControl` infer the estimation method is `focei`

- Add back the warnings when estimation methods ignore the boundaries

- When using `rxSolve`, now respects the values from
  [`tableControl()`](https://nlmixr2.github.io/nlmixr2est/reference/tableControl.md)
  ([\#465](https://github.com/nlmixr2/nlmixr2est/issues/465) and
  [\#297](https://github.com/nlmixr2/nlmixr2est/issues/297))

### Bug fixes

- Will emit warnings when the return object is not a nlmixr2 fit
  ([\#453](https://github.com/nlmixr2/nlmixr2est/issues/453))

### Other things

- Moved actual code of some matrix libraries to `lotri` and import them
  via function pointers

## nlmixr2est 2.2.1

CRAN release: 2024-01-31

- Align with the possibility that linCmt sensitivities may not be
  present (like intel c++)

### Bug fix

- `focei` cache needs to be based on the parameter order as well as the
  model information
  ([\#415](https://github.com/nlmixr2/nlmixr2est/issues/415))

## nlmixr2est 2.2.0

CRAN release: 2023-12-12

### New Features

- Algebraic mu referencing has been implemented in `nlme` and `saem`.

- New estimation method “nlm” has been added to estimate population only
  likelihoods using [`stats::nlm`](https://rdrr.io/r/stats/nlm.html) and
  possibly return a standardized `nlmixr2` fit.

- New estimation method “nls” has been added to estimate population only
  problems. This uses `minpack.lm::nlsNM` by default if present, or the
  [`stats::nls`](https://rdrr.io/r/stats/nls.html)

- New estimation method “optim” has been added to estimate population
  only likelihoods. This uses
  [`stats::optim`](https://rdrr.io/r/stats/optim.html) and returns a
  standardized `nlmixr2` fit.

- New estimation method “nlminb” has been added to estimate population
  only likelihoods. This uses
  [`stats::nlminb`](https://rdrr.io/r/stats/nlminb.html) and returns a
  standardized `nlmixr2` fit.

- New estimation methods from the `minqa` package: “bobyqa”, “uobyqa”
  and “newuoa” have been added to estimate population only likelihoods.
  These methods returns a standardized `nlmixr2` fit.

- New estimation method “lbfgsb3c” to estimate population only
  likelihoods. This returns a standardized `nlmixr2` fit.

- New estimation method “n1qn1” to estimate population only likelihoods.
  This returns a standardized `nlmixr2` fit.

- Added new feature for
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  where a minimum number of subjects are simulated from the model when
  trying to fill in ODEs that were not solved successfully. By default
  this is `10`. This also works-around a bug when there is only one
  subject simulated and the `data.frame` has a slightly different
  output.

### Breaking changes

- Removed `fit$saemTransformedData` since it isn’t actually used in
  `saem` anymore (but will break anyone’s code who is using it)

- Now the internal function
  [`.foceiPreProcessData()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-foceiPreProcessData.md)
  requires the rxode2 control
  [`rxControl()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  because some of the new steady state lag features need to translate
  the data differently based on
  [`rxControl()`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)
  options.

### Bug fixes

- Printing models with correlated omega values and omega values fixed to
  zero no longer fails
  ([\#359](https://github.com/nlmixr2/nlmixr2est/issues/359))

- Add back values for \$parHistData
  ([\#368](https://github.com/nlmixr2/nlmixr2est/issues/368))

- This requires a new `rxode2` which will fix multiple endpoint issues
  observed ([\#394](https://github.com/nlmixr2/nlmixr2est/issues/394))

- Manual back-transformed values in `$parFixed` are now displaying
  correctly and are calculated based on the confidence interval in the
  control instead of 95% confidence no matter what
  ([\#397](https://github.com/nlmixr2/nlmixr2est/issues/397))

### Other changes

- An
  [`as.rxUi()`](https://nlmixr2.github.io/rxode2/reference/as.rxUi.html)
  method was added for fit models
  ([\#377](https://github.com/nlmixr2/nlmixr2est/issues/377))

## nlmixr2est 2.1.8

CRAN release: 2023-10-08

- Version bump and a minor documentation update (same as nlmixr2est
  2.1.7). This version bump is to simply allow correct binary linkage to
  rxode2 2.0.14. Otherwise `nlmixr2` models will crash R.

## nlmixr2est 2.1.7

CRAN release: 2023-09-18

- As requested by CRAN, remove `Rvmmin`

- Values in `$parFixed` for BSV without exponential transformation are
  now correctly shown
  ([\#366](https://github.com/nlmixr2/nlmixr2est/issues/366))

## nlmixr2est 2.1.6

CRAN release: 2023-05-25

### Breaking changes

- Since `rxode2` now allows simulation with `omega` having diagonal zero
  elements, `$omega` and `$omegaR` now reflects this information
  including the zero omega elements in the output. On the other hand,
  the other eta-information and standard error information for zero etas
  are still excluded in `$phiR`, `$phiSE`, `$eta` etc.

### Bug fixes

- [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  works when an eta value is fixed to 0
  ([\#341](https://github.com/nlmixr2/nlmixr2est/issues/341))

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) now
  consistently uses the simulation model (instead of the inner model
  used for `CWRES` calculation).

### Other changes

- Dropped dependence on orphaned package `ucminf`

## nlmixr2est 2.1.5

CRAN release: 2023-04-22

- Add `$fitMergeFull`, `$fitMergInner`, `$fitMergeLeft`,
  `$fitMergeRight` as a complement to `$dataMergeFull`,
  `$dataMergInner`, `$dataMergeLeft`, `$dataMergeRight`. The fit
  variants prefer columns in the fit dataset instead of the original
  dataset. This is useful for goodness of fit plots with censoring since
  the `DV` in the fit simulates values under the ipred/residual
  assumption and will give more appropriate goodness of fits, otherwise
  these values are the limit of whatever censoring is applied

- Moved the mu reference fix for the split mu referenced model here
  (from babelmixr2)

## nlmixr2est 2.1.4

CRAN release: 2023-04-02

- Breaking change, now calculate condition number based on covariance
  and correlation, the names have changed to be more explicit.
  `conditionNumber` changed to `conditionNumberCov` and a new metric
  `conditionNumberCor` has been added.

- A bug in boundary value detection prevented automatic covariance
  calculation with FOCEi estimation
  ([\#318](https://github.com/nlmixr2/nlmixr2est/issues/318))

- Fix `vpcSim` so that it will be a bit more robust when it is difficult
  to simulate.

- A bug in model piping which did not allow models to be appended to was
  fixed (rxode2#364)

- An internal change was made in
  [`nlmixr2.rxUi()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  to better support the babelmixr2 PKNCA estimation method
  (babelmixr2#75)

- Fixed bug where `$iniUi` did not return the initial ui when running
  non `focei` related methods. Also added alias of `$uiIni` to the same
  function.

- Dropped Stan headers for this package, also updated to C++17

## nlmixr2est 2.1.3

CRAN release: 2022-11-10

- Allows `$etaH` and related family to be integrated into a `saem` fit
  if `cwres` is calculated.

- Fixed a bug where `nlmixrLlikObs` in the merged dataset is sometimes
  named `llikObs`, now it is always named `nlmixrLlikObs`

- Fixed a bug where `nlmixrLlikObs` shows up in merged dataset when
  `cwres` is not calculated (it was always `0`), also allow `cwres`
  calculation to pick up `nlmixrLlikObs` in merged dataset.

- Dropped `dparser` dependency

## nlmixr2est 2.1.2

CRAN release: 2022-11-02

- Fixes `$etaH` memory corruption so the standard errors of etas are now
  correct

- Removed the memory requirements for focei by `neta*neta*nsub`

- Fixed character based covariates so the work correctly (again) with
  focei. Added a test for this as well.

## nlmixr2est 2.1.1

CRAN release: 2022-10-22

- Fixes `$dataMergeInner` so that observation-based log-likelihoods work
  with infusions. Should fix tests with `ggPMX`

- Fixes `$etaSE` and `$etaRSE` to work correctly when there is only 1
  eta.

- Fixes npde valgrind observed on CRAN machines

## nlmixr2est 2.1.0

CRAN release: 2022-10-19

### Breaking changes

#### FOCEi

- Gill forward differences will not repeat now (by default), You can
  change back to prior behavior with `foceiControl(repeatGillMax=3)`

- Number of sticky recalculation is reduced to 4; to have the old
  behavior use `foceiControl(stickyRecalcN=5)`

- `n2ll` has been changed to `ll` to specify individual log-likelihoods.
  This was only used in simulation and was not well documented.

- Generalized log-likelihood is only supported with `rxode2` `2.0.8` or
  later.

#### FOCEi covariance calculation

- The `S` matrix calculation was made a bit more robust to errors in
  individual gradients. When there are errors in the individual gradient
  calculation, assume the gradient is the same as the overall gradient.
  In the tests cases, were reasonable using this adjusted S matrix. This
  means if some individuals do not have very much data to support a
  specific parameter, a `S` matrix calculation for the population will
  still be generated. When there is some patients/subject combinations
  that do not have sufficient data, we will add the following to the run
  information:
  `S matrix had problems solving for some subject and parameters`. The
  `S` matrix calculation will still fail if the percentage of parameters
  that are being reset is lower than `foceiControl(smatPer=0.6)` or
  whatever you specify.

- The `r,s` covariance matrix will now also check for unreasonably small
  values (controlled by `foceiControl(covSmall=...)`) and select a
  different covariance estimate method even when the “r” and “s”
  matrices are calculated “correctly”.

### New features

- What type(s) censoring (if any) is now stored in `fit$censInformation`

- Standard errors of `$etas` can now be obtained with `fit$phiSE`, also
  available are `fit$phiRSE` (relative standard error), `fit$phiH`,
  (individual hessian), `fit$phiC` (individual covariances), `fit$phiR`
  (individual correlation matrices)

- Can also use Shi 2021 differences in addition to Gill differences. In
  our tests (using the same datasets as CPT) these produced worse
  estimates than the Gill 1983, though it is unclear why since it should
  be a faster more accurate method. A modified version is used in
  calculating the individual Hessians of numerically for the generalized
  likelihood approach.

- Generalized likelihood estimation is now present in `nlmixr2est` for
  `focei`, `foce` and `posthoc`

- [`nmNearPD()`](https://nlmixr2.github.io/nlmixr2est/reference/nmNearPD.md)
  is a function you may use for nearest positive definite matrix. This
  is derived from
  [`Matrix::nearPD()`](https://rdrr.io/pkg/Matrix/man/nearPD.html) but
  is implemented in C/C++ to be used in (possibly threaded)
  optimization.

- Individual Hessians can be accessed by `$phiH`, covariance by `$phiC`,
  eta standard errors by `$phiSE` and eta RSEs can be accessed by
  `$phiRSE`. There are `eta` aliases for these as well (`$etaH`,
  `$etaC`, `$etaSE`, and `$etaRSE`).

- Can now access the individual point’s contribution to the overall
  likelihood when merging to the original dataset. These merges can be
  accessed with `$dataMergeFull`, `$dataMergeLeft`, `$dataMergeRight`,
  and `$dataMergeInner`. The columns with the individual data column is
  `nlmixrLlikObs`.

  To calculate the total `focei`/`foce` objective function, the sum of
  the likelihoods still need to be adjusted by the omega/eta
  contribution, and the individual Hessians, and possibly the NONMEM
  objective function offset constant.

### Censoring fixes

- Fixed bug where datasets with censoring that are not lower case `cens`
  and `limit` do not produce the correct table output
  ([\#180](https://github.com/nlmixr2/nlmixr2est/issues/180))

### FOCEi updates

- Resets now scale properly when a value is simulated outside the limit
- Models with zero gradients on the first step now switch to `bobyqa` by
  default. With this, it is more important to examine the model
  parameters and fits for plausibility.

## nlmixr2est 2.0.8

CRAN release: 2022-06-22

### New features

- Add `pd`/`npd` as an output as well as `npd`/`npde`

### SAEM bug fix

- When loading a `nlmixr2` “saem” fit from another R session, `nlmixr2`
  will no longer crash with `fit$objf`

### NPDE/NPD fixes

- `NPDE` was identical to `NPD` even with correlated models, this was
  fixed (prior output was actually `NPDE`).

### Censoring fixes

- FOCEi censoring fixes:
  - M4 method equation bug fix
  - M4 method derivative change based on equation fix
  - M2 method added missing derivative
  - Censoring already dTBS
- SAEM Censoring fixes:
  - SAEM method M4 method equation bug fix
  - Censoring limit changed to dTBS
- Censoring handling was unified

### Internal changes

- Added `ui$getSplitMuModel` which is used in `babelmixr2` and will be
  used in the refined stepwise covariate selection of `nlmixr2extra`

- Added work-around to remove `_nlmixr2est_RcppExport_registerCCallable`
  since the registering of C callable are handled manually at the
  moment.

## nlmixr2est 2.0.7

CRAN release: 2022-05-23

- Use `.zeros()` for the matrices in armadillo in addition to relying on
  `calloc` to give zero matrices.

- Fixed one uninitialized object

- Fix for `augPred` so it works on population only models

- `nlme` no longer sets options to treat all covariates as non
  mu-referenced covariates, but directly calls a function that can turn
  on or off the mu-reference covariate selection.

- `vpcSim` now tries to simulate IDs that didn’t simulate correctly
  (with a warning)

- Export nmObjHandleControlObject

## nlmixr2est 2.0.6 – new package

CRAN release: 2022-05-12

`nlmixr2est` contains the estimation functions within `nlmixr2`.

### FOCEI family changes

- Remove lower level `foceiFit` function. Focei, foce, fo, foi, and
  posthoc now directly takes rxode2 ui objects

- New error types are supported in focei including mixing theta and etas
  in residual errors and different types of proportional errors

- Different types of additive and proportional errors can be used for
  each endpoint using `+ combined1()` or `+ combined2()` otherwise it
  takes the supplied `addProp` option to figure out which type of
  combined model is run (by default `combined2()`)

- Focei model cache is now named `focei-md5Digest.qs` and uses `qs`
  compression/saving/loading.

- [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  aligned between other methods.

- `foceiControl(adjLik=TRUE)` uses the NONMEM-style objective function
  throughout. `foceiControl(adjLik=FALSE)` uses the adjusted objective
  function throughout, and adjusts it back to the NONMEM objective
  function.

- Lag time and other between subject variability differences no longer
  calculate an ideal relative step size, but an absolute step size when
  using Gill differences (default)

- Objective function checks for infinite/NaN/NA values for the entire
  solving space and ensures no overflow occurs when calculating the
  inner hessian

### SAEM changes

- mu referencing is no longer required for `saem`; Internally non
  mu-referenced values are converted to mu referenced values and the
  converted back when calculating the nlmixr2 object.

- `nlmixr2` forced the parameter ordering to (1) population effects,

  2.  non mu-referenced between subject effects (3) omega estimates
      and (4) residual effects. This changes the order that `nlmixr2`
      sees the parameters. Since this is based on a random number
      generator, the optimization trajectory will be different and have
      different results than `nlmixr`

- Components of `omega` can now be fixed.

- Residual error components can also be fixed.

- When optimizing only one residual value, nlmixr2’s saem uses `nlm`
  from R, which is more efficient than the nealder-meade method.

- Lower level `saem` functions (like `configsaem()`) are not exported
  because they are increasingly difficult to use and convert to
  something standard; a few methods (like `print`, `summary` etc) are
  maintained to view the lower level object and for debugging it.

- Parameter history and print-out no longer includes fixed parameters.

- The model to calculate the residuals more closely matches the model
  used for estimation to remove small rounding differences that may
  occur in the models.

- Different types of additive and proportional errors can be used for
  each endpoint using `+ combined1()` or `+ combined2()` otherwise it
  takes the supplied `addProp` option to figure out which type of
  combined model is run (by default `combined2()`)

- Parameter history and printout now uses standard deviation for
  additive only components, matching the estimation of the components.

- `rxode2` solving options are now saved in the `rxControl` part of the
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md).
  That is `saemControl(rxControl=rxControl(...))`; This fixes any
  conflicting option names as well as allowing alignment between the
  control structures in `focei`, `nlme` and `saem`

- [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md)
  aligned between other methods.

### nlme changes

- `nlme` has been completely rewritten to directly run from the `rxode2`
  UI

- `nlme` always tries to use mu-referencing (when available)

- Internally `nlme` now uses parallel processing for solving so it
  should be faster.

- [`nlmixr2NlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md)
  (which will overwrite
  [`nlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md))
  documents and adds more options to `nlme`. Also aligned with other
  methods.

- `weights`, `fixed`, `random` can be specified in
  [`nlmixr2NlmeControl()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2NlmeControl.md).
  If so, then the `nlme` object will be returned.

- `returnNlme` is a new option that will return the `nlme` object
  instead of the traditional `nlme` object.

- `nlme_ode` and `lme_lin_cmpt` are both removed.

- `rxode2` solving options are now saved in the `rxControl` part of the
  [`saemControl()`](https://nlmixr2.github.io/nlmixr2est/reference/saemControl.md).
  That is `nlmeControl(rxControl=rxControl(...))`; This fixes any
  conflicting option names as well as allowing alignment between the
  control structures in `focei`, `nlme` and `saem`

### nlmixr2 object change

- With `saem`, the nlmixr2 function now saves/compresses the `phiM`
  information. This means the gaussian and Laplacians likelihoods can be
  calculated when you save the nlmixr object and then restore it later.

- The nlmixr2 object compresses infrequently used and removes many
  unneeded objects. Even with compression, the `saem` objects are often
  a bit bigger since they include the large `phiM` object.

- `nlmixr2` now supports non-mu referenced ETAs in the `fit$parFixed`
  and `fit$parFixedDf`

### nlmixr2 interface change

- `nlmixr2` interface changed to use `rxode2` UI

- `keep` and `drop` are added to `tableControl` to influence the end
  data-frame

- `$simInfo` uses a quoted expression for `$rx` instead of a string

- `$simInfo$sigma` is a diagonal matrix since now the normal simulation
  is controlled by the variability modeled as a population value.

- `nlmixr2` now allows etas that have initial omega estimates of zero to
  be dropped from the model (instead of issuing an error about a
  non-positive definite `$omega` matrix)

### NPDE changes

- Fixed a bug where the number of simulations for a NPDE calculation are
  correctly passed by `addNpde(fit, table=tableControl(nsim=500))`

### VPC changes

- `vpc` function rewritten and split out to
  [`vpcSim()`](https://nlmixr2.github.io/nlmixr2est/reference/vpcSim.md)
  and `vpcPlot()` (which is a replacement for `vpc()`).

- There were too many mismatches between `vpc::vpc` and `nlmixr::vpc`
  which caused inconsistencies in code based on load order of `vpc` and
  `nlmixr`. This way both coexist, and you can use the `vpc` simulation
  for other packages more easily (like `ggPMX`) without creating or
  summarizing data since `ggPMX` has its own methods for summarizing and
  creating plots.

- VPC now directly uses
  [`rxode2::rxSolve`](https://nlmixr2.github.io/rxode2/reference/rxSolve.html)

### augPred() changes

- [`augPred()`](https://rdrr.io/pkg/nlme/man/augPred.html) has been
  written to use the new fit object.

- `nlmixr2AugPred` was changed to
  [`nlmixr2AugPredSolve()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AugPredSolve.md)

- `augPred` uses the new interface and supports multiple endpoints. The
  endpoint name is now always on the `plot(augPred(fit))`.

### getFitMethod() change

- Internally, fit estimation method is saved in `fit$est`, and now
  `getFitMethod(fit)` simply returns `fit$est`

### Delete methods

- Many methods lower level utility functions have been deleted.

- `nmDocx`, `nmLst` and `nmSave` have been removed.

### Bug fixes

- Now will reset the cache when items cannot be loaded. In the past
  error messages like
  `function 'rx_0ba247452048de33b1ffb8af516714fc__calc_lhs' not provided by package 'rx_0ba247452048de33b1ffb8af516714fc_'`
  would cause the estimation to stop. Now
  [`rxode2::rxClean()`](https://nlmixr2.github.io/rxode2/reference/rxClean.html)
  is run when this occurs.
