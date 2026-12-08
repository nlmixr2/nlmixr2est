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
#'   `message`.  `control` is the `foceiControl()` list.
#' @param gradient `TRUE` when `fun` uses `gr`.  A derivative-free optimizer
#'   turns `fast = TRUE` off (the analytic gradient would be unused), and with
#'   `fast = TRUE` a gradient-based optimizer is replaced by
#'   `foceiControl(outerOptFallback = )` when the first gradient is not analytic.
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
foceiOuterOptRegister <- function(name, fun, gradient, requires = character(0)) {
  .foceiOuterOptInit()
  checkmate::assertString(name, min.chars = 1)
  checkmate::assertFunction(fun)
  checkmate::assertFlag(gradient)
  checkmate::assertCharacter(requires, any.missing = FALSE)
  if (isTRUE(.foceiOuterOptEnv$builtin[name])) {
    stop("'", name, "' is a built-in outer optimizer and cannot be replaced", call. = FALSE)
  }
  if (name %in% c("none", "custom", "stats::optimize")) {
    stop("'", name, "' is reserved and cannot name an outer optimizer", call. = FALSE)
  }
  .foceiOuterOptAdd(name, fun, gradient, requires)
  invisible(.foceiOuterOptNames())
}

#' Store one outer optimizer in the registry
#' @param cpp `-1L` for an R function, else the C++ optimizer index (`fun` is `NULL`)
#' @noRd
.foceiOuterOptAdd <- function(name, fun, gradient, requires = character(0), cpp = -1L) {
  assign(
    name,
    list(name = name, fun = fun, gradient = gradient, requires = requires, cpp = cpp),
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
  .foceiOuterOptAdd("uobyqa", .uobyqa, FALSE, "minqa")
  .foceiOuterOptAdd("newuoa", .newuoa, FALSE)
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
  ls(.foceiOuterOptEnv$opt, all.names = TRUE)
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
  control
}

#' Switch a control to the optimizer that replaces a declined gradient-based one
#'
#' Called from C++ when a `fast` fit's first outer gradient is not analytic.
#' @param control the fit's focei control list
#' @param name registered derivative-free optimizer (`foceiControl(outerOptFallback=)`)
#' @return control using `name`
#' @noRd
.foceiOuterOptFallback <- function(control, name) {
  .minfo(paste0(
    "the analytic outer gradient does not apply to this model -- ",
    "using the derivative-free outer optimizer (",
    name,
    ")"
  ))
  .foceiOuterOptSet(control, name)
}
