#' Control options for the posthoc estimation method
#'
#' This option is for simply getting the maximum a-prior (MAP) also
#' called the posthoc estimates
#'
#' @inheritParams foceiControl
#' @param ... Parameters used in the default `foceiConrol()`
#' @param maxOuterIterations ignored, posthoc always sets this to 0.
#' @param muModel ignored, posthoc always sets this to `"none"` so the
#'   mu-referenced thetas are not regressed.
#' @param interaction Interaction term for the model, in this case the
#'   default is `FALSE` (FOCE), though you can set it to be `TRUE`
#'   (FOCEi) as well.  A `foceiControl()` (such as a FOCEi fit's
#'   `fit$control`) passed to `est="posthoc"` keeps its own
#'   `interaction`, so it reproduces the fit's objective function.
#' @param laplace When `TRUE`, Gaussian endpoints are evaluated by their
#'   log-density, as `est="laplace"` does.  A `laplaceControl()` (such as a
#'   Laplace fit's `fit$control`) passed to `est="posthoc"` sets it.
#' @param agqStartGrid The quadrature grid a Stieltjes fit's `fit$control`
#'   carries, reused with `agqCenter = "start"` so posthoc reproduces the
#'   fit's objective; `NULL` places the grid at the estimates.  It is
#'   not deparsed.
#' @details A `stieltjesControl()` passed to `est="posthoc"` keeps its
#'   quadrature settings; its `stage1` method does not apply to a posthoc
#'   evaluation and is dropped.
#' @return posthocControl object
#' @export
#' @author Matthew L. Fidler
#' @examples
#'
#' posthocControl()
posthocControl <- function(
  sigdig = 3,
  ...,
  interaction = FALSE,
  laplace = FALSE,
  agqStartGrid = NULL,
  maxOuterIterations = NULL,
  muModel = NULL
) {
  checkmate::assertFlag(laplace)
  .control <- foceiControl(
    sigdig = sigdig,
    ...,
    maxOuterIterations = 0L,
    interaction = interaction,
    muModel = "none"
  )
  .control$laplace <- laplace
  .control$agqStartGrid <- agqStartGrid
  class(.control) <- "posthocControl"
  .control
}


#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.posthocControl <- function(control, env) assign("posthocControl", control, envir = env)

#' Controls `est="posthoc"` converts with every field kept
#'
#' Posthoc re-evaluates a fit at fixed estimates, so a fit's own control
#' (`fit$control`) must keep its method settings, `interaction` included.
#' @noRd
.posthocControlConvertible <- .foceiFamilyControlConvertible

#' The laplace controls, whose Gaussian-endpoint treatment is chosen by class
#' @noRd
.laplaceControlClasses <- c("laplaceControl", "mlaplaceControl", "ilaplaceControl")

#' Convert a focei-family control to a `posthocControl()`, keeping every field
#'
#' A laplace control selects its method by class, which the conversion loses,
#' so it is kept as `laplace = TRUE`.
#' @inheritParams .foceiFamilyControlAs
#' @return a `posthocControl()`
#' @noRd
.posthocControlAs <- function(ctl, target) {
  .l <- unclass(ctl)
  .l$laplace <- inherits(ctl, .laplaceControlClasses)
  # the first stage of est="stieltjes" does not apply to a posthoc evaluation
  .l$stage1 <- NULL
  do.call(target, .l)
}

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.posthoc <- function(control) {
  .getValidCtl(control, "posthocControl", convert = .posthocControlConvertible, convertFun = .posthocControlAs)
}

#' The foceiControl that runs a posthoc control
#'
#' `laplace` is not a `foceiControl()` field; `.foceiFamilyControl()` has
#' already used it.
#' @param env fit environment, or list, holding `posthocControl`
#' @param assign when `TRUE`, also store the result as `env$control`
#' @param set named list of fields whose values are replaced
#' @return the `foceiControl` object
#' @noRd
.posthocToFoceiControl <- function(env, assign = TRUE, set = list()) {
  .ret <- .foceiFamilyControlToFoceiControl(env, "posthocControl", assign = FALSE, set = set)
  .ret$laplace <- NULL
  if (assign) {
    env$control <- .ret
  }
  .ret
}

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.posthoc <- function(x, ...) .nmObjGetControlByClass(x, "posthocControl")

#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.posthoc <- function(x, ...) {
  .posthocToFoceiControl(x[[1]], assign = FALSE, set = list(maxOuterIterations = 0L))
}

#'@rdname nlmixr2Est
#'@export
nlmixr2Est.posthoc <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'posthoc'", .var.name = .ui$modelName)
  .control <- env$control
  env$posthocControl <- .control
  .foceiFamilyControl(env, ..., type = "posthocControl")
  .posthocToFoceiControl(env, set = list(maxOuterIterations = 0L, muModel = "none"))
  on.exit({
    if (exists("control", envir = .ui)) {
      rm("control", envir = .ui)
    }
  })
  rxode2::rxAssignControlValue(.ui, "maxOuterIterations", 0L)
  .ret <- .foceiFamilyReturn(env, .ui, ..., est = "posthoc")
  .ret
}
attr(nlmixr2Est.posthoc, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.posthoc, "covPresent") <- TRUE
attr(nlmixr2Est.posthoc, "unbounded") <- FALSE
# Like "output", posthoc does not estimate anything (maxOuterIterations=0); it
# evaluates an already-specified model, so a prior in ini({}) is not something
# it could silently ignore.  See #938.
attr(nlmixr2Est.posthoc, "nlmixr2Priors") <- "all"

#' @export
rxUiDeparse.posthocControl <- function(object, var) {
  .rxUiDeparseFoceiControl(object, var, type = "posthocControl", internal = "agqStartGrid")
}
