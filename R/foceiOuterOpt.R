.foceiOuterOptEnv <- new.env(parent = emptyenv())

#' Register an outer optimizer for the FOCEi family
#'
#' Makes `name` available as `foceiControl(outerOpt = name)` (and to every
#' estimation method built on `foceiControl()`).
#'
#' @param name the name passed to `foceiControl(outerOpt = )`
#' @param fun the optimizer: `function(par, fn, gr, lower, upper, control, ...)`
#'   minimizing `fn` from `par` within the bounds, returning a list with the
#'   final parameters `x` and, optionally, `convergence` (0 for success) and
#'   `message`.  `control` is the `foceiControl()` list; its `hessian`
#'   function needs `hessian = TRUE` below and `foceiControl(fast = TRUE)`.
#' @param gradient `TRUE` when `fun` uses `gr`.  A derivative-free optimizer
#'   turns `fast = TRUE` off (the analytic gradient would be unused), and with
#'   `fast = TRUE` a gradient-based optimizer is replaced by
#'   `foceiControl(outerOptFallback = )` when the first gradient is not analytic.
#' @param hessian `TRUE` when `fun` calls `control$hessian` (the exact outer
#'   Hessian).  With `fast = TRUE` the fit then builds the full second-order grid,
#'   as for `outerOpt = <function>`; otherwise it builds the cheaper minimal grid and
#'   `control$hessian` stops with a hint to register the optimizer with `hessian = TRUE`.
#'   It needs `gradient = TRUE`.  `control$hessian` can still stop with an error at a
#'   point (for example outside the bounds or when the model cannot be solved there);
#'   catch it in `fun`, or the fit ends.
#' @param bounded `FALSE` when `fun` ignores `lower`/`upper`; bounded
#'   parameters are then transformed to an unbounded scale before the fit, as
#'   for `"newuoa"`, and `fun` cannot be an `outerOptFallback`
#' @param requires packages `fun` needs; checked when the control is built
#' @return the names of the registered outer optimizers, invisibly
#' @md
#' @export
#' @examples
#'
#' # nlminb differencing the objective itself, so it never asks for `gr`
#' foceiOuterOptRegister("nlminbFd", function(par, fn, gr, lower, upper, control, ...) {
#'   .r <- stats::nlminb(par, fn, lower = lower, upper = upper)
#'   list(x = .r$par, convergence = .r$convergence, message = .r$message)
#' }, gradient = FALSE)
#'
#' ctl <- foceiControl(outerOpt = "nlminbFd")
#'
foceiOuterOptRegister <- function(
  name,
  fun,
  gradient,
  bounded = TRUE,
  requires = character(0),
  hessian = FALSE
) {
  .foceiOuterOptInit()
  checkmate::assertString(name, min.chars = 1)
  checkmate::assertFunction(fun)
  checkmate::assertFlag(gradient)
  checkmate::assertFlag(bounded)
  checkmate::assertFlag(hessian)
  checkmate::assertCharacter(requires, any.missing = FALSE)
  if (hessian && !gradient) {
    stop(
      "'hessian = TRUE' needs 'gradient = TRUE': a derivative-free optimizer turns 'fast = TRUE' off, ",
      "so 'control$hessian' is never available",
      call. = FALSE
    )
  }
  if (isTRUE(.foceiOuterOptEnv$builtin[name])) {
    stop("'", name, "' is a built-in outer optimizer and cannot be replaced", call. = FALSE)
  }
  if (name %in% c("none", "custom", "stats::optimize")) {
    stop("'", name, "' is reserved and cannot name an outer optimizer", call. = FALSE)
  }
  .foceiOuterOptAdd(
    name,
    fun,
    gradient,
    requires,
    bounded = bounded,
    hessian = hessian
  )
  invisible(.foceiOuterOptNames())
}

#' Store one outer optimizer in the registry
#' @param cpp `-1L` for an R function, else the C++ optimizer index (`fun` is `NULL`)
#' @noRd
.foceiOuterOptAdd <- function(
  name,
  fun,
  gradient,
  requires = character(0),
  cpp = -1L,
  bounded = TRUE,
  hessian = FALSE
) {
  assign(
    name,
    list(
      name = name,
      fun = fun,
      gradient = gradient,
      requires = requires,
      cpp = cpp,
      bounded = bounded,
      hessian = hessian
    ),
    envir = .foceiOuterOptEnv$opt
  )
}

#' Register the built-in outer optimizers once per session
#' @noRd
.foceiOuterOptInit <- function() {
  if (!is.null(.foceiOuterOptEnv$opt)) {
    return(invisible())
  }
  .foceiOuterOptEnv$opt <- new.env(parent = emptyenv())
  .foceiOuterOptAdd("bobyqa", .bobyqa, FALSE)
  .foceiOuterOptAdd("nlminb", .nlminb, TRUE)
  .foceiOuterOptAdd("lbfgsb3c", NULL, TRUE, "lbfgsb3c", cpp = 1L)
  .foceiOuterOptAdd("L-BFGS-B", NULL, TRUE, cpp = 0L)
  .foceiOuterOptAdd("mma", .nloptr, TRUE)
  .foceiOuterOptAdd("lbfgsbLG", .lbfgsbLG, TRUE)
  .foceiOuterOptAdd("slsqp", .slsqp, TRUE)
  .foceiOuterOptAdd("uobyqa", .uobyqa, FALSE, "minqa", bounded = FALSE)
  .foceiOuterOptAdd("newuoa", .newuoa, FALSE, bounded = FALSE)
  .foceiOuterOptAdd("trust", .trustOuter, TRUE, "RcppTrust")
  .b <- ls(.foceiOuterOptEnv$opt, all.names = TRUE)
  .foceiOuterOptEnv$builtin <- setNames(rep(TRUE, length(.b)), .b)
  invisible()
}

#' The registry environment, with the built-ins in it
#' @noRd
.foceiOuterOptRegistry <- function() {
  .foceiOuterOptInit()
  .foceiOuterOptEnv$opt
}

#' Registry entry of an outer optimizer name, `NULL` when it is not registered
#'
#' A function, `NULL`, `NA` or `""` (what `rxGetControl()` returns for a control without
#' `outerOptTxt`) is not a name: `get0()` would fail on it.
#' @param name `outerOptTxt` of a fit's control
#' @noRd
.foceiOuterOptLookup <- function(name) {
  if (!checkmate::test_string(name, min.chars = 1)) {
    return(NULL)
  }
  get0(name, envir = .foceiOuterOptRegistry(), inherits = FALSE)
}

#' Names of the registered outer optimizers
#' @noRd
.foceiOuterOptNames <- function() {
  .foceiOuterOptInit()
  # the built-ins in foceiControl()'s documented order, so its default vector matches
  unique(c(eval(formals(foceiControl)$outerOpt), ls(.foceiOuterOptEnv$opt, all.names = TRUE)))
}

#' Look up a registered outer optimizer
#' @param name registered name
#' @return the registry entry (`fun`, `gradient`, `requires`, `cpp`)
#' @noRd
.foceiOuterOptGet <- function(name) {
  .foceiOuterOptInit()
  .e <- get0(name, envir = .foceiOuterOptEnv$opt, inherits = FALSE)
  if (is.null(.e)) {
    stop(
      "unknown outerOpt '",
      name,
      "'; registered: ",
      paste(.foceiOuterOptNames(), collapse = ", "),
      call. = FALSE
    )
  }
  for (.p in .e$requires) {
    rxode2::rxReq(.p)
  }
  .e
}

#' Put a registered outer optimizer into a focei control list
#' @param control focei control list
#' @param name registered name
#' @return control using `name`
#' @noRd
.foceiOuterOptSet <- function(control, name) {
  .e <- .foceiOuterOptGet(name)
  control$outerOpt <- .e$cpp
  control$outerOptFun <- .e$fun
  control$outerOptTxt <- name
  control$outerOptGradient <- .e$gradient
  control$outerOptBounded <- .e$bounded
  control$outerOptHessian <- .e$hessian
  control
}

#' Is the outer optimizer a user-registered one declared with `hessian = TRUE`?
#'
#' Like `outerOpt = <function>` it is called with `control$hessian` and the fit builds the
#' grid that Hessian reads.  The flag travels in the control with the optimizer's function, so a
#' saved control does not depend on the registry (a built-in optimizer's flag is `FALSE`).
#' @param ui model UI holding the fit's control
#' @noRd
.foceiOuterOptUserHessian <- function(ui) {
  isTRUE(rxode2::rxGetControl(ui, "outerOptHessian", FALSE))
}

#' The `control$hessian` function of a fit's outer optimizer
#'
#' Called from C++.  A user-registered optimizer without `hessian = TRUE` runs on the minimal
#' grid; its Hessian error then says how to register it.
#' @param control the fit's control
#' @param hessian [foceiOuterH()]
#' @noRd
.foceiOuterHessianFun <- function(control, hessian) {
  .foceiOuterOptInit()
  name <- control$outerOptTxt
  # only a registered optimizer has a FALSE flag (a function's is NA)
  if (!isFALSE(control$outerOptHessian) || isTRUE(.foceiOuterOptEnv$builtin[name])) {
    return(hessian)
  }
  function(theta, relStep = 1e-3) {
    tryCatch(
      hessian(theta, relStep),
      error = function(e) {
        .msg <- conditionMessage(e)
        # only a refused grid (status -4) is helped by registering with hessian = TRUE, which a
        # derivative-free optimizer cannot do; a point outside the bounds (status -2) is not
        if (isTRUE(control$outerOptGradient) && grepl("(status -4)", .msg, fixed = TRUE)) {
          .msg <- paste0(
            .msg,
            "\nregister the optimizer with foceiOuterOptRegister(\"",
            name,
            "\", ..., hessian = TRUE) and use fast = TRUE for control$hessian"
          )
        }
        stop(.msg, call. = FALSE)
      }
    )
  }
}

#' Does a registered outer optimizer ignore the parameter bounds?
#' @param name registered name (unknown names are bounded)
#' @noRd
.foceiOuterOptUnbounded <- function(name) {
  .e <- .foceiOuterOptLookup(name)
  isFALSE(.e$bounded)
}

#' Why the analytic outer gradient refused (the sites of `declineHere()` in src/inner.cpp)
#'
#' Only the refusals of the exact `ll()` Laplace gradient (`gradPooledCoreLL`) are named;
#' any other site is reported by its number.
#' @param site refusal site, 0 when unknown
#' @return one string
#' @noRd
.foceiDeclineReason <- function(site) {
  .r <- c(
    "121" = "an ll() endpoint with a variance model",
    "122" = "an estimated DV-transform lambda",
    "123" = "the outer model cannot be pooled",
    "124" = "the outer model has no lhs columns",
    "125" = "the parameter positions do not match the outer model",
    "126" = "no solving setup",
    "127" = "the outer model lhs is too narrow",
    "128" = "the etas do not match the data",
    "129" = "a subject's inner Hessian is not positive definite or its solve failed",
    "130" = "a parameter direction is outside the outer model",
    "131" = "a theta position is outside the parameter vector",
    "132" = "the finite-difference solves of the inner Hessian failed",
    "133" = "the 4-point finite-difference solves of the inner Hessian failed",
    "135" = "dH/dtheta is not finite",
    "136" = "the gradient is not finite",
    "137" = "the second-order (innerHess2) model is missing",
    "138" = "a subject's second-order Hessian solve failed"
  )[as.character(site)]
  # site 101: the set-up declined; the model build noted why
  if (site == 101L && !is.null(.foceiAnalyticWhy$detail)) {
    return(paste0(": ", .foceiAnalyticClip(.foceiAnalyticWhy$detail, 80L)))
  }
  if (is.na(.r)) "" else paste0(": ", .r)
}

#' The optimizer that replaces a gradient-based one whose first gradient declined
#'
#' Called from C++; the fit's control is left as given.
#' @param name registered bounded derivative-free optimizer (`foceiControl(outerOptFallback=)`)
#' @param announce say so (the first switch of a fit, not its restarts)
#' @param site where the gradient refused (`declineHere()` in src/inner.cpp), 0 when unknown
#' @return its function
#' @noRd
.foceiOuterOptFallback <- function(name, announce = TRUE, site = 0L) {
  .e <- .foceiOuterOptGet(name)
  if (!isFALSE(.e$gradient) || isFALSE(.e$bounded) || !is.function(.e$fun)) {
    stop("outerOptFallback '", name, "' is not a bounded derivative-free optimizer", call. = FALSE)
  }
  if (announce) {
    .minfo(paste0(
      "the first analytic outer gradient declined (site ",
      site,
      .foceiDeclineReason(site),
      ") -- using the derivative-free outer optimizer (",
      name,
      ")"
    ))
  }
  .e$fun
}
