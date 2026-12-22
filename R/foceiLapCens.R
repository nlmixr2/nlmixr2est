#' Can the ll() outer model carry censored (M2/M3/M4) rows?
#'
#' Every endpoint must be Gaussian (`norm`/`dnorm`) on the untransformed scale: a censored row then
#' replaces its log-density by the censored normal one in the prediction and the variance, which
#' `censNormalPartials()` differentiates to order 3.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLapCensOk <- function(ui) {
  .pd <- tryCatch(ui$predDfFocei, error = function(e) NULL)
  !is.null(.pd) &&
    nrow(.pd) > 0L &&
    all(as.character(.pd$distribution) %in% c("norm", "dnorm")) &&
    all(as.character(.pd$transform) == "untransformed")
}

#' Does this fit's ll() outer model carry the censoring arguments?
#'
#' Only when the data is censored (`foceiOuterCens`, set from the data before the build), so an
#' uncensored fit compiles no extra columns.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLapCensOn <- function(ui) {
  isTRUE(rxode2::rxGetControl(ui, "foceiOuterCens", FALSE)) && .foceiLapCensOk(ui)
}

#' The censoring arguments of an ll() outer model: the prediction `rx_pred_f_` and the variance `rx_rll_^2`
#' @param ui rxode2 ui
#' @param s symengine environment of the outer model
#' @return list(f, v) of symengine expressions, or `NULL` when the model does not carry them
#' @noRd
.foceiLapCensArgs <- function(ui, s) {
  if (!.foceiLapCensOn(ui) || !exists("rx_pred_f_", envir = s) || !exists("rx_rll_", envir = s)) {
    return(NULL)
  }
  list(f = symengine::S(get("rx_pred_f_", envir = s)), v = symengine::S(get("rx_rll_", envir = s))^2)
}

#' Add the censoring arguments to a split log-density
#'
#' A censored row's log-density is a function of the prediction `rx_pred_f_` and the variance
#' `rx_rll_^2` only, so both become two more arguments of `G` (which does not read them).  C++
#' replaces the partials of `G` on a censored row by the censored normal ones in these two.
#' @param sp result of [.foceiLapSplit()] or `NULL`
#' @param args `.foceiLapCensArgs()`, masked (`.foceiLlMaskAll()`)
#' @return `sp`, with `cens` the indices of the two arguments when they were added
#' @noRd
.foceiLapCensNodes <- function(sp, args) {
  if (is.null(sp) || !length(args)) {
    return(sp)
  }
  .n <- length(sp$syms)
  sp$nodes <- c(sp$nodes, unname(args))
  sp$syms <- c(sp$syms, paste0("rx_u", .n + 1:2, "_"))
  sp$cens <- .n + 1:2
  sp
}
