#' Does the installed rxode2 keep the `ar()` state of each endpoint?
#'
#' Older builds zero the previous residual of an `ar()` endpoint on the records
#' of the other endpoints and on doses.  Detected by feature, not version.
#'
#' @return logical
#' @noRd
.nlmixr2estRxode2HasArEndpoints <- function() {
  exists(".rxBranchErrLines", envir = asNamespace("rxode2"), inherits = FALSE)
}

#' Stop an `ar()` model with several endpoints that rxode2 would fit wrong
#'
#' @param ui rxode2 ui
#' @inheritParams nlmixr2
#' @return list with the ui (unmodified; this hook only checks)
#' @noRd
.preProcessAr <- function(ui, est, data, control) {
  .predDf <- tryCatch(ui$predDf, error = function(e) NULL)
  # saem keeps each endpoint's previous residual itself
  if (
    !identical(est, "saem") && NROW(.predDf) > 1L && isTRUE(rxode2::rxHasAr(ui)) && !.nlmixr2estRxode2HasArEndpoints()
  ) {
    stop(
      "this rxode2 drops the ar() correlation of a model with several endpoints; update rxode2",
      call. = FALSE
    )
  }
  list(ui = ui)
}
preProcessHooksAdd(".preProcessAr", .preProcessAr)
