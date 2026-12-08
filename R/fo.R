#' Control options for the FO estimation method
#'
#' This is related to the focei methods and uses most of their control
#' options.  Some are ignored, `posthoc` is an extra parameter
#'
#' @inheritParams foceiControl
#' @param ... Parameters used in the default `foceiConrol()`
#' @param interaction Interaction term for the model; ignored by fo
#' @param fo Logical indicating if the estimation method is FO (first
#'   order), but this is controlled by the estimation method so this
#'   is ignored.
#' @param posthoc Logical indicating if the estimation method should
#'   calculate `foce` posthoc predicted parameters.
#' @return foControl object
#' @export
#' @author Matthew L. Fidler
#' @examples
#'
#' foControl()
foControl <- function(sigdig = 3, ..., posthoc = TRUE, interaction = NULL, fo = NULL) {
  checkmate::assertLogical(posthoc, len = 1, any.missing = FALSE, null.ok = FALSE)
  .control <- foceiControl(sigdig = sigdig, ..., interaction = 0L, fo = TRUE)
  class(.control) <- NULL
  .control <- c(.control, list(posthoc = posthoc))
  class(.control) <- "foControl"
  .control
}

#' Report the FO objective of an FO/FOI fit run without its posthoc step
#'
#' Without the posthoc step the second pass evaluates the FOCE/FOCEi objective
#' at eta = 0, which is not that objective, so its row is dropped.
#'
#' @param ret FO/FOI fit
#' @param posthoc the control's `posthoc` value
#' @return nothing, called for side effects
#' @noRd
.foReportFoWithoutPosthoc <- function(ret, posthoc) {
  if (isTRUE(posthoc)) {
    return(invisible())
  }
  .env <- ret$env
  .objDf <- get("objDf", envir = .env)
  assign("objDf", .objDf[rownames(.objDf) == "FO", , drop = FALSE], envir = .env)
  setOfv(ret, "fo")
  invisible()
}

#' @rdname nmObjHandleControlObject
#' @export
nmObjHandleControlObject.foControl <- function(control, env) assign("foControl", control, envir = env)

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.fo <- function(control) {
  .getValidCtl(control, "foControl", convert = c("foceiControl", "foceControl", "foiControl"))
}


#' @rdname nmObjGetControl
#' @export
nmObjGetControl.fo <- function(x, ...) {
  .nmObjGetControlByClass(
    x,
    "foControl",
    others = c("foiControl", "foceControl", "foceiControl", "foceiControl0"),
    convert = getValidNlmixrCtl.fo
  )
}


#'@rdname nlmixr2Est
#'@export
nlmixr2Est.fo <- function(env, ...) {
  .ui <- env$ui
  rxode2::assertRxUiNoAutoregressive(.ui, " for the estimation routine 'fo'", .var.name = .ui$modelName)
  rxode2::assertRxUiTransformNormal(.ui, " for the estimation routine 'fo'", .var.name = .ui$modelName)
  rxode2::assertRxUiRandomOnIdOnly(.ui, " for the estimation routine 'fo'", .var.name = .ui$modelName)
  rxode2::assertRxUiMixedOnly(.ui, .noRandomEffectMsg("fo"), .var.name = .ui$modelName)
  .foceiFamilyControl(env, ..., type = "foControl")
  .control <- .ui$control
  .posthoc <- .control$posthoc
  rxode2::rxAssignControlValue(.ui, "interaction", 0L)
  rxode2::rxAssignControlValue(.ui, "covMethod", 0L)
  rxode2::rxAssignControlValue(.ui, "fo", TRUE)
  ## FO linearizes at eta=0 and does not run the conditional inner sensitivity
  ## problem, so it always uses forward sensitivities.
  rxode2::rxAssignControlValue(.ui, "sensMethod", "forward")
  rxode2::rxAssignControlValue(.ui, "boundTol", 0)
  rxode2::rxAssignControlValue(.ui, "compress", 0L)
  on.exit({
    if (exists("control", envir = .ui)) {
      rm("control", envir = .ui)
    }
  })
  env$skipTable <- TRUE
  .ret <- .foceiFamilyReturn(env, .ui, ...)
  .objDf <- .ret$objDf
  .ui <- .ret$ui # This has the final estimates

  ## Now the posthoc/table step
  env$foControl <- .control
  .foceiFamilyControl(env, ..., type = "foControl")
  .foceiFamilyControlToFoceiControl(env, "foControl")
  .ui$control <- env$control
  rxode2::rxAssignControlValue(.ui, "interaction", 0L)
  rxode2::rxAssignControlValue(.ui, "covMethod", .control$covMethod)
  rxode2::rxAssignControlValue(.ui, "fo", FALSE)
  rxode2::rxAssignControlValue(.ui, "sensMethod", "forward")
  rxode2::rxAssignControlValue(.ui, "boundTol", .control$boundTol)
  rxode2::rxAssignControlValue(.ui, "compress", .control$compress)
  if (.control$posthoc) {
    rxode2::rxAssignControlValue(.ui, "maxInnerIterations", .control$maxInnerIterations)
  } else {
    rxode2::rxAssignControlValue(.ui, "maxInnerIterations", 0L)
  }
  rm(list = "skipTable", envir = env)

  rxode2::rxAssignControlValue(.ui, "maxOuterIterations", 0L)
  rxode2::rxAssignControlValue(.ui, "calcTables", .control$calcTables)
  env$control <- .control
  .ret <- .foceiFamilyReturn(env, .ui, ..., method = "FO", est = "fo")
  .ret$est <- "fo"
  assign("foControl", .control, envir = .ret$env)
  assign("control", env$control, envir = .ret$env)
  rm("control", envir = .ret$env)
  .addObjDfToReturn(.ret, .objDf)
  .foReportFoWithoutPosthoc(.ret, .posthoc)
  .ret
}
attr(nlmixr2Est.fo, "nlmixr2LikPenalty") <- "full"
attr(nlmixr2Est.fo, "nlmixr2Priors") <- "general"
attr(nlmixr2Est.fo, "covPresent") <- TRUE
attr(nlmixr2Est.fo, "unbounded") <- .foUnbounded

#' @export
rxUiDeparse.foControl <- function(object, var) .rxUiDeparseFoceiControl(object, var, type = "foControl")
