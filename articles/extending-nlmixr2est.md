# Extending nlmixr2est: custom estimation methods and behavior hooks

`nlmixr2est` provides the estimation routines for the `nlmixr2`
ecosystem. This vignette is for **package developers** who want to plug
their own behavior into that machinery. There are four extension points,
from highest-level to lowest:

1.  **Add a new estimation method** (`est = "myMethod"`) via S3
    dispatch.
2.  **Intercept an estimation** so a *standard* method transparently
    does something extra, without a new `est` name.
3.  **Contribute to the objective function** from compiled code (C
    function-pointer linkage), e.g. to add likelihood terms or penalties
    during a fit (see also
    [`vignette("likelihood-penalties")`](https://nlmixr2.github.io/nlmixr2est/articles/likelihood-penalties.md)).
4.  **Use your own outer optimizer** for the FOCEi family (`focei`,
    `foce`, `laplace`, `agq`, …) with `foceiControl(outerOpt = )`.

The lowest-level solve hooks (injecting parameters or derivative forcing
into the `rxode2` solve itself) live in `rxode2`; see its *“Solve-time
hooks for package developers”* article.

## 1. Adding a new estimation method

[`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
dispatches on the `est` string through the
[`nlmixr2Est()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md)
S3 generic: the estimation *environment* is given the class
`c(est, "nlmixr2Est")`, so `est = "myMethod"` calls
`nlmixr2Est.myMethod()`. A method needs three pieces:

- **A control constructor** `myMethodControl(...)` returning a classed
  list.
- **`getValidNlmixrCtl.myMethod(control)`** – validate/coerce the user’s
  control (called before dispatch).
- **`nlmixr2Est.myMethod(env, ...)`** – do the fit and return an
  `nlmixr2FitData`.

By the time your method runs, the estimation environment `env` carries
everything you need:

| `env` slot | contents |
|----|----|
| `env$ui` | the model (an `rxUi`); `env$ui$iniDf` has the estimates |
| `env$data` | the (validated) data.frame |
| `env$control` | your validated control |
| `env$table` | the [`tableControl()`](https://nlmixr2.github.io/nlmixr2est/reference/tableControl.md) for output tables |
| `class(env)[1]` | the est name (`"myMethod"`) |
| `env$.nlmixr2Dots` | any extra named [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md) arguments (see section 2) |

The existing methods are the best templates – a population optimizer
such as `bobyqa` (`R/bobyqa.R`) is the simplest, and `saem`/`focei` show
the full pattern. Skeleton:

``` r

myMethodControl <- function(maxeval = 1000L, ...) {
  .ctl <- list(maxeval = as.integer(maxeval), ...)
  class(.ctl) <- "myMethodControl"
  .ctl
}

#' @exportS3Method nlmixr2est::getValidNlmixrCtl
getValidNlmixrCtl.myMethod <- function(control) {
  .ctl <- control[[1]]
  if (is.null(.ctl)) .ctl <- myMethodControl()
  if (!inherits(.ctl, "myMethodControl")) {
    stop("est = 'myMethod' needs control = myMethodControl(...)", call. = FALSE)
  }
  .ctl
}

#' @exportS3Method nlmixr2est::nlmixr2Est
nlmixr2Est.myMethod <- function(env, ...) {
  .ui   <- env$ui
  .data <- env$data
  .ctl  <- env$control
  ## ... run the fit, build the result ...
  ## return an nlmixr2FitData (see nlmixr2CreateOutputFromUi / the existing methods)
}
```

Optional method attributes (mirroring the built-ins) advertise
capabilities to the dispatcher,
e.g. `attr(nlmixr2Est.myMethod, "covPresent") <- TRUE`.

[`nlmixr2AllEst()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AllEst.md)
lists every registered method, so once your package is loaded
`est = "myMethod"` is available like any built-in.

## 2. Intercepting an estimation

Sometimes you do not want a *new* `est`; you want a model fit with a
**standard** estimator to transparently do something extra. For example,
`nlmixr2nn` lets a model that contains a neural-network term be fit with
`est = "focei"` and trains the network as a side effect – with no
`est = "nn"`.

Register an **interceptor** – a `function(env)` consulted at the top of
[`nlmixr2Est()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2Est.md),
*before* the standard method dispatches:

``` r

nlmixr2est::registerEstInterceptor("myPkg", function(env) {
  if (!shouldClaim(env$ui)) return(NULL)         # decline -> normal fit proceeds
  ## claim it: do the work and return a finalized nlmixr2FitData
  runMyThing(env)
})
```

- Returning **`NULL`** *declines* – the next interceptor, then the
  ordinary method, runs. Returning a fit **claims** the estimation.
- Interceptors are **re-entrancy guarded**: while a claimed interceptor
  runs, interceptors are suppressed, so it may call
  [`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
  internally (e.g. with the requested est) and get the ordinary method.
- Register in your package’s `.onLoad()` and
  `removeEstInterceptor("myPkg")` in `.onUnload()`.

### Passing options to your interceptor

Any *extra named argument* to
[`nlmixr2()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2.md)
is stashed on `env$.nlmixr2Dots`, so an interceptor can be configured
without wrapping the standard control. `nlmixr2nn` uses this so
`nn = nnControl(...)` rides alongside the ordinary `est`/`control`:

``` r

nlmixr2(model, data, "focei", foceiControl(), nn = nnControl(...))
#                                             ^ arrives as env$.nlmixr2Dots$nn
```

## 3. Contributing to the objective (compiled linkage)

The deepest hook lets a compiled plugin read, and add to, the objective
during the fit – per observation, inside the parallel subject loop, with
**no R callback** (R is not thread-safe). This is how `nlmixr2nn`
captures the error model’s cotangents `d(LL)/d(f)` in a running fit. The
per-observation hook fires in every method built on the FOCEi inner
problem (focei/foce/fo/laplace/agq, posthoc, imp/impmap/qrpem, npag/npb,
vae) and in the nlm family; it does not fire inside SAEM’s MCMC.

For per-subject and population terms (penalties on thetas, eta priors,
network weight regularization) that every method – SAEM included –
honors, use the likelihood penalty interface described in
[`vignette("likelihood-penalties")`](https://nlmixr2.github.io/nlmixr2est/articles/likelihood-penalties.md).

`nlmixr2est` exposes a registry of C callables via a function-pointer
table
([`nlmixr2est::.nlmixr2estLikContribPtrs()`](https://nlmixr2.github.io/nlmixr2est/reference/dot-nlmixr2estLikContribPtrs.md)),
consumed downstream through the header
`inst/include/nlmixr2estLikContrib.h`. A contributor supplies plain-C
entry points (a per-subject begin/obs/end bundle and/or an EM
per-subject log-likelihood) that read the per-observation prediction
`f`, residual variance `R`, and `dv`, and add into the accumulators
(`llik`, `dLL/deta`, …). Registration is via
`nlmixrRegisterLikContrib()` / `nlmixrRegisterEmLik()`; the registry is
*cycled in series*, so several packages can contribute at once.

Because the registry holds raw function pointers, the lifecycle matters
in both directions: install the pointer table on **every** `.onLoad()`
(a reloaded `nlmixr2est` hands back new addresses), and unregister every
bundle in your `.onUnload()` – `nlmixr2est` cannot tell that your DLL
has gone away, so a bundle left behind is called on the next objective
evaluation.

This is a C-linkage API rather than an R one – see
`inst/include/nlmixr2estLikContrib.h` for the exact struct and the
`nlmixr2nn` package (`src/*Contrib.c`) for a worked consumer. The
mechanism follows `rxode2`’s function-pointer-table convention described
in the `rxode2` hooks article.

## 4. Using your own outer optimizer

The FOCEi-family methods minimize the population objective over the
thetas and omegas (the *outer* problem) with
`foceiControl(outerOpt = )`. Any optimizer with this signature can be
used:

``` r
function(par, fn, gr, lower, upper, control, ...)
```

It minimizes `fn` from `par` within `lower`/`upper`; `gr` is the outer
gradient (analytic with `fast = TRUE` when the model allows it, else a
finite difference) and `control` is the
[`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
list. It returns a list with the final parameters `x` and, optionally,
`convergence` (0 for success) and `message`. The parameters are on the
optimizer’s scaled space, so start, bounds and result all stay on that
scale.

The quickest route is to pass the function itself:

``` r

nm <- function(par, fn, gr, lower, upper, control, ...) {
  .r <- stats::nlminb(par, fn, gr, lower = lower, upper = upper,
                      control = list(iter.max = control$maxOuterIterations))
  list(x = .r$par, convergence = .r$convergence, message = .r$message)
}
fit <- nlmixr2(one.cmt, theo_sd, "focei", foceiControl(outerOpt = nm))
```

A function passed this way is used as given. Registering it with
[`foceiOuterOptRegister()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiOuterOptRegister.md)
gives it a name and tells `nlmixr2est` whether it uses the gradient:

``` r

foceiOuterOptRegister("myNlminb", nm, gradient = TRUE)
fit <- nlmixr2(one.cmt, theo_sd, "focei",
               foceiControl(outerOpt = "myNlminb", fast = TRUE))
```

The `gradient` flag drives two decisions:

- A **derivative-free** optimizer (`gradient = FALSE`, like the built-in
  `"bobyqa"`) never reads `gr`, so `fast = TRUE` is turned off with a
  warning instead of computing an analytic gradient nobody uses.
- A **gradient-based** optimizer (`gradient = TRUE`, like `"trust"`,
  `"nlminb"` or `"lbfgsb3c"`) under `fast = TRUE` is watched at its
  first gradient. When the analytic gradient does not apply to the
  model, the gradient is a finite difference of an objective that
  carries the inner problem’s noise, which can stop a gradient-based
  optimizer early at a point that is not stationary. The fit then
  restarts with `foceiControl(outerOptFallback = )` (`"bobyqa"` by
  default; any registered derivative-free optimizer that respects the
  bounds, or `"none"` to keep `outerOpt`). The fit’s control is left as
  given; `fit$env$outerOptFallbackUsed` records the switch.

An optimizer that ignores `lower`/`upper` is registered with
`bounded = FALSE`: bounded parameters are then moved to an unbounded
scale before the fit, as for the built-in `"newuoa"`.

The built-in names (`"bobyqa"`, `"trust"`, `"lbfgsb3c"`, …) are
registered the same way and cannot be replaced. A registration lasts for
the R session, so a package that provides an optimizer registers it in
its `.onLoad()`.

## See also

- `rxode2`: *“Solve-time hooks for package developers”* – the par-loader
  hook, `rxForcedPars()`, and the dydt forcing hook used to change what
  the ODE solve sees.
- [`nlmixr2AllEst()`](https://nlmixr2.github.io/nlmixr2est/reference/nlmixr2AllEst.md)
  – the current dispatch table of estimation methods.
