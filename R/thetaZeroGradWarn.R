#' The parHistData rows that are not outer gradients
#' @noRd
.parHistNonGradTypes <- c("Scaled", "Unscaled", "Back-Transformed")

#' Is the zero-gradient warning on for a fit?
#'
#' @param fit the finalized fit
#' @return `FALSE` only when the control sets `zeroGradWarn = FALSE`
#' @noRd
.thetaZeroGradWarnOn <- function(fit) {
  .ctl <- tryCatch(fit$control, error = function(e) NULL)
  .v <- if (is.list(.ctl)) .ctl[["zeroGradWarn"]] else NULL
  !isFALSE(.v)
}

#' Estimated thetas whose last recorded outer gradient is exactly zero
#'
#' @param parHistData the fit's parameter history; only its gradient rows count
#' @param thetas names of the estimated thetas
#' @return the names of the thetas with a zero last gradient
#' @noRd
.thetaZeroGrad <- function(parHistData, thetas) {
  if (!is.data.frame(parHistData) || !("type" %in% names(parHistData))) {
    return(character(0))
  }
  .g <- parHistData[!(as.character(parHistData$type) %in% .parHistNonGradTypes), , drop = FALSE]
  .thetas <- intersect(thetas, names(.g))
  if (nrow(.g) == 0L || length(.thetas) == 0L) {
    return(character(0))
  }
  .last <- unlist(.g[nrow(.g), .thetas, drop = FALSE])
  .thetas[!is.na(.last) & .last == 0]
}

#' Warn when an estimated theta's last outer gradient is exactly zero
#'
#' The objective is then flat in that theta at the estimate, so the optimizer
#' did not determine it (#1505).  Only fits whose outer optimizer recorded a
#' gradient are checked.  Thetas the pre-fit check already reported as not
#' reaching the objective are left out.
#' @param fit the finalized fit
#' @return the names of the thetas with a zero gradient, invisibly
#' @noRd
.thetaZeroGradWarn <- function(fit) {
  if (!.thetaZeroGradWarnOn(fit)) {
    return(invisible(character(0)))
  }
  .iniDf <- tryCatch(fit$ui$iniDf, error = function(e) NULL)
  if (!is.data.frame(.iniDf)) {
    return(invisible(character(0)))
  }
  .thetas <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix]
  .zero <- .thetaZeroGrad(tryCatch(fit$parHistData, error = function(e) NULL), .thetas)
  if (length(.zero) > 0L) {
    .unused <- tryCatch(
      .unusedEstimatedParams(rxode2::rxUiDecompress(fit$ui), fit$control),
      error = function(e) character(0)
    )
    .zero <- setdiff(.zero, .unused)
  }
  if (length(.zero) > 0L) {
    warning(.runInfoNameMsg("zero final gradient: ", paste0("\"", .zero, "\"")), call. = FALSE)
  }
  invisible(.zero)
}
