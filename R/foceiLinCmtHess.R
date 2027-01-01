#' Does the outer Hessian of this `linCmt()` fit take its third-order terms from one run over the solve's tape?
#'
#' rxode2lincmt's `linCmtThird` sums the concentration with the Hessian's own weights and returns the sums' derivatives
#' in the slots to the third order, so the call needs one solve of the second-order outer model instead of the
#' differences of that model along every eta.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtHessAsk <- function(ui) {
  .foceiUsesLinCmt(ui) &&
    .foceiOuterWantsHessian(ui) &&
    as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) <= 1L &&
    !identical(rxode2::rxGetControl(ui, "detHessian", "focei"), "conditional") &&
    isTRUE(unname(.rxode2Optional()["linCmtAdjSet"])) &&
    .foceiLinCmtThirdOk()
}

#' Has the installed rxode2lincmt `linCmtThird` with the argument layout nlmixr2est was built with?
#' @return logical
#' @noRd
.foceiLinCmtThirdOk <- function() {
  tryCatch(isTRUE(.Call(`_nlmixr2est_lincmtThirdOk`, PACKAGE = "nlmixr2est")), error = function(e) FALSE)
}

#' Why the outer model of a `linCmt()` fit cannot take its estimated dose parameters from the solve's tape
#'
#' The forward `linCmtB()` reads have no second order for an estimated `f()`, `rate()` or `dur()` (and for some lags).
#' `linCmtThird` has: with one sum per observation it gives the first and second derivatives of every prediction, and
#' with the Hessian's weights the third order, so the outer gradient and Hessian are those of any other model.
#' @param ui rxode2 ui, with the constant covariates noted ([.foceiNoteConstCovs()])
#' @param control the fit's control
#' @return `NULL` or a reason (character); `NA` when the model has no such parameter
#' @noRd
.foceiLinCmtTapeWhy <- function(ui, control) {
  if (!.foceiLinCmtDoseModeled(ui, c("f", "alag", "lag", "rate", "dur"))) {
    return(NA_character_)
  }
  if (!all(ui$predDf$distribution == "norm") || isTRUE(control$laplace) || isTRUE(as.integer(control$nAGQ) > 0L)) {
    return("only for the FOCEi and FOCE objective of a Gaussian endpoint")
  }
  .why <- .foceiLinCmtTapeSolveWhy(control)
  if (!is.null(.why)) {
    return(.why)
  }
  if (!.foceiLinCmtThirdOk()) {
    return("the installed rxode2lincmt has no third order with dose parameters")
  }
  if (!.foceiLinCmtInnerDoses()) {
    return("the inner problem has no sensitivity to every dose parameter")
  }
  # the directions of the outer model: a theta without an error type may be in the residual variance (one that is only
  # there beside its eta keeps the eta's direction)
  .ini <- ui$iniDf
  .th <- .ini$ntheta[!is.na(.ini$ntheta) & is.na(.ini$err) & !.ini$fix]
  .th <- setdiff(paste0("THETA_", .th, "_", recycle0 = TRUE), names(.foceiMuRefROnly(ui)))
  .sc <- tryCatch(
    .foceiLinCmtSlotScope(ui, ui$loadPruneSens, c(.foceiLinCmtEtaSyms(ui), .th)),
    error = function(e) conditionMessage(e)
  )
  if (is.character(.sc)) {
    return(.sc)
  }
  if (!any(.sc$used > 7L)) NA_character_
}

#' Does this fit take its dose parameters from the tape? (decided once, in `.foceiFamilyControl()`)
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLinCmtTapeDoses <- function(ui) isTRUE(rxode2::rxGetControl(ui, "linCmtTapeDoses", FALSE))

#' Say once per fit that a `linCmt()` outer Hessian comes from differences of the second-order solves, and why
#' @param where the model's ui, or the finished fit's environment
#' @param why the reason
#' @param of which subjects (text)
#' @noRd
.foceiLinCmtHessSay <- function(where, why, of = "") {
  .foceiDecline(
    where,
    "linCmtHessian",
    why,
    sprintf("linCmt() outer Hessian: %s; the third-order terms%s are finite-differenced", why, of),
    fun = .minfo
  )
}
