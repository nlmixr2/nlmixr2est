#' Say once per fit that a requested speed route declined, and keep the reason in the fit
#'
#' One shared place for `adjointGrad`, `covGrad`, the outer Hessian sweep (`outerHessianSweep` and its
#' covariance), `covMethod = "analytic"` and `sensPrune`: the first reason a route gives is written to the fit
#' control's `declines` (a named list, route to reason), and said once with the route's own message.  The
#' fit's `$env$declines` holds the list, so a benchmark can check which routes ran without reading messages.
#' @param where the fit's ui or the finished fit's environment (`NULL`: say it, record nothing)
#' @param route route name, the name in `declines`
#' @param why the reason, as one line
#' @param msg the message to give
#' @param say give the message (`FALSE`: only record, for a message a callee already gave)
#' @param fun function that gives the message
#' @return invisibly `TRUE` when this call gave the reason, `FALSE` when the route had one already
#' @noRd
.foceiDecline <- function(where, route, why, msg = sprintf("%s: %s", route, why), say = TRUE, fun = message) {
  # (the ui keeps the reasons of the set-up; the finished fit's environment keeps the later ones)
  .ui <- inherits(where, "rxUi")
  if (!is.null(where)) {
    .d <- if (.ui) {
      rxode2::rxGetControl(where, "declines", list())
    } else {
      get0("declines", envir = where, ifnotfound = list())
    }
    if (!is.null(.d[[route]])) {
      return(invisible(FALSE))
    }
    .d[[route]] <- why
    if (.ui) {
      rxode2::rxAssignControlValue(where, "declines", .d)
    } else {
      assign("declines", .d, envir = where)
    }
    # (a restart of the fit records the reason again but does not repeat it)
    if (.ui && identical(rxode2::rxGetControl(where, "declinesSaid", list())[[route]], why)) {
      say <- FALSE
    }
  }
  if (say) {
    fun(msg)
  }
  invisible(TRUE)
}

#' Start the declines of a fit
#'
#' A new fit (or a refit from an earlier fit's ui) starts with none.  A restart of the same fit without
#' `adjointGrad` keeps the adjointGrad reason, and remembers the others so they are not said again.
#' @param ui the fit's ui
#' @param restart `TRUE` for the restart after a declined adjoint
#' @return invisibly NULL
#' @noRd
.foceiDeclinesReset <- function(ui, restart = FALSE) {
  .d <- if (restart) rxode2::rxGetControl(ui, "declines", list()) else list()
  rxode2::rxAssignControlValue(ui, "declinesSaid", .d)
  rxode2::rxAssignControlValue(ui, "declines", .d["adjointGrad"[!is.null(.d$adjointGrad)]])
  invisible(NULL)
}

#' The declines of a finished fit, for `fit$env$declines`
#'
#' The reasons of the set-up are copied from the ui; the routes that decline after the fit (the covariance)
#' add theirs to the environment.
#' @param ui the fit's ui
#' @param ret fit environment
#' @param control the fit's `foceiControl()`
#' @return invisibly the named list (route to reason)
#' @noRd
.foceiDeclinesFinish <- function(ui, ret, control) {
  assign("declines", rxode2::rxGetControl(ui, "declines", list()), envir = ret)
  # covMethod = "analytic": the reason the analytic R gave (its message came with it)
  .why <- get0(".analyticReason", envir = ret, inherits = FALSE)
  if (identical(control$covType, "analytic") && !is.null(.why)) {
    .foceiDecline(ret, "covMethod", .why, say = FALSE)
  }
  .foceiEtaPolishDecline(ret, control)
  # subjects rxode2's adjoint refused at run time and no analytic gradient served (the count was said at run time)
  .nFd <- get0("nOuterFdInd", envir = ret, inherits = FALSE, ifnotfound = 0L)
  if (isTRUE(get0("nAdjSeeded", envir = ret, inherits = FALSE) > 0L) && isTRUE(.nFd > 0L)) {
    .foceiDecline(
      ret,
      "adjointGrad",
      sprintf("refused by rxode2 at run time: %d subject gradient(s) by per-subject finite differences", .nFd),
      say = FALSE
    )
  }
  invisible(get("declines", envir = ret))
}

#' The reason the in-inner eta polish never ran (a code from the C++ gate), as a declines entry
#' @param ret fit environment
#' @param control the fit's `foceiControl()`
#' @return invisibly `TRUE` when a reason was recorded
#' @noRd
.foceiEtaPolishDecline <- function(ret, control) {
  if (identical(as.character(control$etaPolish), "none")) {
    return(invisible(FALSE))
  }
  .code <- .foceiEtaPolishWhy()
  if (.code == 0L) {
    return(invisible(FALSE))
  }
  .why <- c(
    "the fit has no inner score for the polish",
    "an external likelihood contribution or subject penalty is present",
    "the fit is not covered (no etas, FO, mixture, no inner iterations or frozen ODE)",
    "FOCE+ keeps the inner's own refinement",
    "the ODE model cannot be pooled",
    "the model has no outer lhs",
    "the model's outputs are too wide for the polish",
    "censoring or limits are present"
  )[.code]
  .foceiDecline(ret, "etaPolish", .why, sprintf("etaPolish: %s; etas are not polished in the inner", .why))
}
