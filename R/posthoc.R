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
#' @return posthocControl object
#' @export
#' @author Matthew L. Fidler
#' @examples
#'
#' posthocControl()
posthocControl <- function(sigdig = 3, ..., interaction = FALSE, maxOuterIterations = NULL, muModel = NULL) {
  .control <- foceiControl(
    sigdig = sigdig,
    ...,
    maxOuterIterations = 0L,
    interaction = interaction,
    muModel = "none"
  )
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
#' `stieltjesControl` carries fields `foceiControl()` does not take, and the
#' laplace controls are told apart by class, not by a field (`.foceiFamilyControl()`).
#' @noRd
.posthocControlConvertible <- setdiff(
  .foceiFamilyControlConvertible,
  c("stieltjesControl", "laplaceControl", "mlaplaceControl", "ilaplaceControl")
)

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.posthoc <- function(control) {
  .getValidCtl(control, "posthocControl", convert = .posthocControlConvertible)
}

#' @rdname nmObjGetControl
#' @export
nmObjGetControl.posthoc <- function(x, ...) .nmObjGetControlByClass(x, "posthocControl")

#' @rdname nmObjGetFoceiControl
#' @export
nmObjGetFoceiControl.posthoc <- function(x, ...) {
  .foceiFamilyControlToFoceiControl(x[[1]], "posthocControl", assign = FALSE, set = list(maxOuterIterations = 0L))
}

#'@rdname nlmixr2Est
#'@export
nlmixr2Est.posthoc <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'posthoc'", .var.name = .ui$modelName)
  .control <- env$control
  env$posthocControl <- .control
  .foceiFamilyControl(env, ..., type = "posthocControl")
  .foceiFamilyControlToFoceiControl(env, "posthocControl", set = list(maxOuterIterations = 0L, muModel = "none"))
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
rxUiDeparse.posthocControl <- function(object, var) .rxUiDeparseFoceiControl(object, var, type = "posthocControl")
