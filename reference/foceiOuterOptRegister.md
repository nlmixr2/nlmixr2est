# Register an outer optimizer for the FOCEi family

Makes `name` available as `foceiControl(outerOpt = name)` (and to every
estimation method built on
[`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)).

## Usage

``` r
foceiOuterOptRegister(
  name,
  fun,
  gradient,
  bounded = TRUE,
  requires = character(0),
  hessian = FALSE
)
```

## Arguments

- name:

  the name passed to `foceiControl(outerOpt = )`

- fun:

  the optimizer: `function(par, fn, gr, lower, upper, control, ...)`
  minimizing `fn` from `par` within the bounds, returning a list with
  the final parameters `x` and, optionally, `convergence` (0 for
  success) and `message`. `control` is the
  [`foceiControl()`](https://nlmixr2.github.io/nlmixr2est/reference/foceiControl.md)
  list; its `hessian` function needs `hessian = TRUE` below and
  `foceiControl(fast = TRUE)`.

- gradient:

  `TRUE` when `fun` uses `gr`. A derivative-free optimizer turns
  `fast = TRUE` off (the analytic gradient would be unused), and with
  `fast = TRUE` a gradient-based optimizer is replaced by
  `foceiControl(outerOptFallback = )` when the first gradient is not
  analytic.

- bounded:

  `FALSE` when `fun` ignores `lower`/`upper`; bounded parameters are
  then transformed to an unbounded scale before the fit, as for
  `"newuoa"`, and `fun` cannot be an `outerOptFallback`

- requires:

  packages `fun` needs; checked when the control is built

- hessian:

  `TRUE` when `fun` calls `control$hessian` (the exact outer Hessian).
  With `fast = TRUE` the fit then builds the full second-order grid, as
  for `outerOpt = <function>`; otherwise it builds the cheaper minimal
  grid and `control$hessian` stops with a hint to register the optimizer
  with `hessian = TRUE`. It needs `gradient = TRUE`. `control$hessian`
  can still stop with an error at a point (for example outside the
  bounds or when the model cannot be solved there); catch it in `fun`,
  or the fit ends.

## Value

the names of the registered outer optimizers, invisibly

## Examples

``` r

# nlminb differencing the objective itself, so it never asks for `gr`
foceiOuterOptRegister("nlminbFd", function(par, fn, gr, lower, upper, control, ...) {
  .r <- stats::nlminb(par, fn, lower = lower, upper = upper)
  list(x = .r$par, convergence = .r$convergence, message = .r$message)
}, gradient = FALSE)

ctl <- foceiControl(outerOpt = "nlminbFd")
```
