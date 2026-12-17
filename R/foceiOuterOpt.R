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
#'   function stops with an error for a registered optimizer, since the
#'   second-order outer sensitivities are not built for it.
#' @param gradient `TRUE` when `fun` uses `gr`.  A derivative-free optimizer
#'   turns `fast = TRUE` off (the analytic gradient would be unused), and with
#'   `fast = TRUE` a gradient-based optimizer is replaced by
#'   `foceiControl(outerOptFallback = )` when the first gradient is not analytic.
#' @param bounded `FALSE` when `fun` ignores `lower`/`upper`; bounded
#'   parameters are then transformed to an unbounded scale before the fit, as
#'   for `"newuoa"`, and `fun` cannot be an `outerOptFallback`
#' @param requires packages `fun` needs; checked when the control is built
#' @return the names of the registered outer optimizers, invisibly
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
foceiOuterOptRegister <- function(name, fun, gradient, bounded = TRUE, requires = character(0)) {
  .foceiOuterOptInit()
  checkmate::assertString(name, min.chars = 1)
  checkmate::assertFunction(fun)
  checkmate::assertFlag(gradient)
  checkmate::assertFlag(bounded)
  checkmate::assertCharacter(requires, any.missing = FALSE)
  if (isTRUE(.foceiOuterOptEnv$builtin[name])) {
    stop("'", name, "' is a built-in outer optimizer and cannot be replaced", call. = FALSE)
  }
  if (name %in% c("none", "custom", "stats::optimize")) {
    stop("'", name, "' is reserved and cannot name an outer optimizer", call. = FALSE)
  }
  .foceiOuterOptAdd(name, fun, gradient, requires, bounded = bounded)
  invisible(.foceiOuterOptNames())
}

#' Store one outer optimizer in the registry
#' @param cpp `-1L` for an R function, else the C++ optimizer index (`fun` is `NULL`)
#' @noRd
.foceiOuterOptAdd <- function(name, fun, gradient, requires = character(0), cpp = -1L, bounded = TRUE) {
  assign(
    name,
    list(name = name, fun = fun, gradient = gradient, requires = requires, cpp = cpp, bounded = bounded),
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
  control
}

#' Is the outer optimizer a user-registered gradient optimizer?
#'
#' Like `outerOpt = <function>` it is called with `control$hessian`, whatever it does with it,
#' so the fit builds the grid the Hessian reads.
#' @param name `outerOptTxt` of the fit's control
#' @noRd
.foceiOuterOptUserGradient <- function(name) {
  if (!is.character(name) || length(name) != 1L) {
    return(FALSE)
  }
  .e <- get0(name, envir = .foceiOuterOptRegistry(), inherits = FALSE)
  !is.null(.e) && !isTRUE(.foceiOuterOptEnv$builtin[name]) && isTRUE(.e$gradient)
}

#' Does a registered outer optimizer ignore the parameter bounds?
#' @param name registered name (unknown names are bounded)
#' @noRd
.foceiOuterOptUnbounded <- function(name) {
  if (!is.character(name) || length(name) != 1L) {
    return(FALSE)
  }
  .e <- get0(name, envir = .foceiOuterOptRegistry(), inherits = FALSE)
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
