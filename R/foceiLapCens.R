#' Endpoint distributions whose censored (M2/M3/M4) rows the ll() outer model differentiates
#'
#' The inner problem scores a censored row of these through `doCensNormal1()`/`doCensT1()`;
#' any other distribution keeps its uncensored log-density there, and so here.
#' @noRd
.foceiLapCensDists <- c("norm", "dnorm", "t", "cauchy")

#' Can the ll() outer model carry censored (M2/M3/M4) rows?
#'
#' At least one endpoint must be Gaussian or Student-t/Cauchy, and the t/Cauchy ones must share
#' one df: a censored row of such an endpoint replaces its log-density by the censored one in the
#' prediction and the variance, which `censNormalPartials()` (untransformed Gaussian) or
#' `censTaylorPartials()` differentiate to order 3.  A row of any other endpoint stays uncensored.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLapCensOk <- function(ui) {
  .pd <- tryCatch(ui$predDfFocei, error = function(e) NULL)
  !is.null(.pd) &&
    nrow(.pd) > 0L &&
    any(as.character(.pd$distribution) %in% .foceiLapCensDists) &&
    !is.null(.foceiLapCensNu(ui))
}

#' The t degrees of freedom of the model's t()/cauchy() endpoints
#'
#' The df is the endpoint's `d` parameter (a theta, or a model variable once a fixed theta is
#' made literal), `"1"` for Cauchy, `"0"` when no endpoint is t or Cauchy.  `NULL` when the
#' endpoints do not share one df: a single column cannot carry several.
#' @param ui rxode2 ui
#' @return character, or `NULL`
#' @noRd
.foceiLapCensNu <- function(ui) {
  .pd <- ui$predDfFocei
  .d <- as.character(.pd$distribution)
  .w <- which(.d %in% c("t", "cauchy"))
  if (!length(.w)) {
    return("0")
  }
  .nu <- unique(ifelse(.d[.w] == "cauchy", "1", as.character(.pd$d[.w])))
  if (anyNA(.nu) || length(.nu) != 1L) NULL else .nu
}

#' The t degrees of freedom as an outer-model expression
#' @param nu result of [.foceiLapCensNu()]
#' @param ui rxode2 ui
#' @param s symengine environment of the outer model
#' @return symengine expression
#' @noRd
.foceiLapCensNuSym <- function(nu, ui, s) {
  if (exists(nu, envir = s, inherits = FALSE)) {
    return(symengine::S(get(nu, envir = s)))
  }
  .ie <- ui$iniDf
  .r <- which(.ie$name == nu & !is.na(.ie$ntheta))
  if (length(.r) == 1L) {
    return(symengine::S(paste0("THETA_", .ie$ntheta[.r], "_")))
  }
  symengine::S(nu)
}

#' Does the outer model need each row's endpoint code (distribution, transform, t df)?
#'
#' Not when every endpoint is an untransformed Gaussian: a censored row is then always the
#' censored normal one, so the model keeps the two censoring arguments only.
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.foceiLapCensAux <- function(ui) {
  .pd <- ui$predDfFocei
  !(all(as.character(.pd$distribution) %in% c("norm", "dnorm")) &&
    all(as.character(.pd$transform) == "untransformed"))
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

#' Add the censoring arguments to a split log-density
#'
#' A censored row's log-density is a function of the prediction `rx_pred_f_` and the variance
#' `rx_rll_^2` only, so both become two more arguments of `G` (which does not read them).  C++
#' replaces the partials of `G` on a censored row by the censored ones in these two.  Unless every
#' endpoint is an untransformed Gaussian, the row's endpoint code, transform and t degrees of
#' freedom ride along as value columns (`censAux`): C++ then applies the transform to the raw
#' prediction, the observation and the limit, and picks the censored normal or t density.
#' @param sp result of [.foceiLapSplit()] or `NULL`
#' @param ui rxode2 ui
#' @param s symengine environment of the outer model
#' @param act names of the states and of the direction symbols
#' @return `sp`, with `cens` the indices of the two arguments and `censAux` the named value
#'   columns when they were added.  A df or transform that moves with a state or direction is not
#'   a plain value, so then no censoring arguments are added and the fit takes the
#'   finite-difference gradient.
#' @noRd
.foceiLapCensNodes <- function(sp, ui, s, act = character(0)) {
  if (is.null(sp) || !.foceiLapCensOn(ui) || !exists("rx_pred_f_", envir = s) || !exists("rx_rll_", envir = s)) {
    return(sp)
  }
  .n <- length(sp$syms)
  .f <- symengine::S(get("rx_pred_f_", envir = s))
  .sd <- symengine::S(get("rx_rll_", envir = s))
  if (.foceiLapCensAux(ui)) {
    .aux <- .foceiLapCensAuxExprs(ui, s, act)
    if (is.null(.aux)) {
      return(sp)
    }
    sp$censAux <- .aux
  }
  sp$nodes <- c(sp$nodes, list(.f, .sd^2))
  sp$syms <- c(sp$syms, paste0("rx_u", .n + 1:2, "_"))
  sp$cens <- .n + 1:2
  sp
}

#' The value columns of a censored row's endpoint: code, transform and t degrees of freedom
#'
#' @param ui rxode2 ui
#' @param s symengine environment of the outer model
#' @param act names of the states and of the direction symbols
#' @return named list of symengine expressions (`rx_cyj_`, `rx_clam_`, `rx_clow_`, `rx_chi_`, `rx_cnu_`), or
#'   `NULL` when one of them moves with a state or direction (it is then not a plain value)
#' @noRd
.foceiLapCensAuxExprs <- function(ui, s, act = character(0)) {
  .g <- function(.v, .def) {
    symengine::S(if (exists(.v, envir = s, inherits = FALSE)) get(.v, envir = s) else .def)
  }
  .aux <- list(
    rx_cyj_ = .g("rx_yj_", 2),
    rx_clam_ = .g("rx_lambda_", 1),
    rx_clow_ = .g("rx_low_", 0),
    rx_chi_ = .g("rx_hi_", 1),
    rx_cnu_ = .foceiLapCensNuSym(.foceiLapCensNu(ui), ui, s)
  )
  .moves <- vapply(
    .aux,
    function(.e) any(vapply(symengine::free_symbols(.e), symengine::get_str, "") %in% act),
    logical(1)
  )
  if (any(.moves)) NULL else .aux
}
