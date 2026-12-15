#' Warn when `linCmt()` observations sit on a compartment it does not predict
#'
#' A single-endpoint `linCmt()` model scores every observation against its
#' endpoint, so an observation with CMT on the depot or a peripheral
#' compartment silently fits the central prediction.  Mixed `linCmt()`/ODE
#' and multi-endpoint models are skipped; a missing or zero CMT is silent.
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the ui (unmodified; this hook only warns)
#' @noRd
.preProcessLinCmtObsCmtWarn <- function(ui, est, data, control) {
  if (
    !is.data.frame(data) ||
      isTRUE(est %in% c("rxSolve", "simulate", "simulation", "predict", "output"))
  ) {
    return(list(ui = ui))
  }
  .cmt <- .nlmixrDataCol(data, "cmt")
  if (is.null(.cmt)) {
    return(list(ui = ui))
  }
  .state <- tryCatch(as.character(ui$mvL$state), error = function(e) character(0))
  if (!("central" %in% .state) || .uiIsMixedLinCmtOde(ui)) {
    return(list(ui = ui))
  }
  .predDf <- tryCatch(ui$predDf, error = function(e) NULL)
  if (is.null(.predDf) || nrow(.predDf) != 1L) {
    return(list(ui = ui))
  }
  if (is.character(.cmt) || is.factor(.cmt)) {
    .name <- as.character(.cmt)
  } else {
    .num <- suppressWarnings(as.integer(.cmt))
    .name <- .state[ifelse(!is.na(.num) & .num >= 1L & .num <= length(.state), .num, NA_integer_)]
  }
  .bad <- setdiff(.state, c("central", as.character(.predDf$cond)))
  .name <- .name[.nlmixrDataObsRows(data) & .name %in% .bad]
  .end <- as.character(.predDf$cond)
  .end <- if (nchar(.end) <= 20L) paste0("endpoint '", .end, "'") else "the endpoint"
  for (.c in intersect(.bad, .name)) {
    warning(
      sum(.name == .c),
      " obs on CMT '",
      .c,
      "' scored as ",
      .end,
      call. = FALSE
    )
  }
  list(ui = ui)
}
preProcessHooksAdd(".preProcessLinCmtObsCmtWarn", .preProcessLinCmtObsCmtWarn)
