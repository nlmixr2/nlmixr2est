# Power-law covariates outside exp(): `exp(tcl + eta.cl) * (WT/70)^b` equals
# `exp(tcl + eta.cl + b*log(WT/70))` for a positive base, which mu2 then
# mu-references (#1724).  The user's line is put back by `.uiMu2Restore()`.

#' Match a `(covariate expression)^theta` factor
#'
#' @param f factor
#' @param thetas candidate theta names
#' @param covs covariate names
#' @return `list(theta=, base=)` or `NULL`
#' @noRd
.muPowMatch <- function(f, thetas, covs) {
  while (is.call(f) && identical(f[[1]], quote(`(`))) {
    f <- f[[2]]
  }
  if (!is.call(f) || !identical(f[[1]], quote(`^`)) || length(f) != 3L || !is.name(f[[3]])) {
    return(NULL)
  }
  .th <- as.character(f[[3]])
  .v <- all.vars(f[[2]])
  if (!(.th %in% thetas) || length(.v) == 0L || !all(.v %in% covs)) {
    return(NULL)
  }
  list(theta = .th, base = f[[2]])
}

#' Is a covariate expression positive on every data row?
#'
#' @param base covariate expression
#' @param data estimation data
#' @return `TRUE` when `log(base)` is finite wherever `base` is defined
#' @noRd
.muPowPositive <- function(base, data) {
  if (!is.data.frame(data)) {
    return(FALSE)
  }
  .v <- tryCatch(eval(base, data, mu2env), error = function(e) NULL)
  if (!is.numeric(.v)) {
    return(FALSE)
  }
  .v <- .v[!is.na(.v)]
  length(.v) > 0L && all(is.finite(.v) & .v > 0)
}

#' Move one model line's `(cov)^theta` factors into its `exp()` factor
#'
#' @param expr model line
#' @param thetas candidate theta names
#' @param covs covariate names
#' @param etas eta names
#' @param data estimation data
#' @return list of `expr` (rewritten line) and `thetas`, or `NULL`
#' @noRd
.muPowLine <- function(expr, thetas, covs, etas, data) {
  if (!is.call(expr) || !(identical(expr[[1]], quote(`<-`)) || identical(expr[[1]], quote(`=`)))) {
    return(NULL)
  }
  .fac <- .mu5Factors(expr[[3]])
  if (length(.fac) < 2L) {
    return(NULL)
  }
  .isExp <- vapply(
    .fac,
    function(f) {
      is.call(f) && identical(f[[1]], quote(exp)) && length(f) == 2L && any(all.vars(f) %in% etas)
    },
    logical(1)
  )
  if (sum(.isExp) != 1L) {
    return(NULL)
  }
  .m <- lapply(.fac, .muPowMatch, thetas = thetas, covs = covs)
  .pow <- vapply(.m, function(m) !is.null(m) && .muPowPositive(m$base, data), logical(1))
  if (!any(.pow)) {
    return(NULL)
  }
  .arg <- .fac[[which(.isExp)]][[2]]
  for (.k in which(.pow)) {
    .arg <- bquote(.(.arg) + .(as.name(.m[[.k]]$theta)) * log(.(.m[[.k]]$base)))
  }
  .fac[[which(.isExp)]] <- bquote(exp(.(.arg)))
  .fac <- .fac[!.pow]
  .new <- expr
  .new[[3]] <- Reduce(function(a, b) bquote(.(a) * .(b)), .fac)
  list(expr = .new, thetas = vapply(.m[.pow], function(m) m$theta, character(1)))
}

#' Rewrite the selected model lines
#'
#' @param ui rxode2 ui
#' @param lines named list (by line index) of rewritten lines
#' @return rewritten ui
#' @noRd
.muPowUi <- function(ui, lines) {
  .lstExpr <- ui$lstExpr
  for (.i in names(lines)) {
    .lstExpr[[as.integer(.i)]] <- lines[[.i]]
  }
  .ui <- ui
  rxode2::model(.ui) <- rxode2::as.model(.lstExpr)
  rxode2::rxUiDecompress(.ui)
}

#' Mu-reference power-law covariates written outside `exp()`
#'
#' Registers each rewrite in `.muRefTrans$cur`, so the fit reports the user's
#' model.
#'
#' @param ui rxode2 ui (decompressed)
#' @param data estimation data
#' @param control estimation control
#' @return the rewritten ui, or `NULL` when nothing changes
#' @noRd
.uiApplyMuPow <- function(ui, data, control) {
  if (isFALSE(control$muRefCovAlg)) {
    return(NULL)
  }
  .iniDf <- ui$iniDf
  .thetas <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix & is.na(.iniDf$err)]
  .etas <- .iniDf$name[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2]
  .covs <- ui$allCovs
  if (length(.thetas) == 0L || length(.etas) == 0L || length(.covs) == 0L) {
    return(NULL)
  }
  .lstExpr <- ui$lstExpr
  .lines <- list()
  .cand <- character(0)
  for (.i in seq_along(.lstExpr)) {
    .r <- .muPowLine(.lstExpr[[.i]], .thetas, .covs, .etas, data)
    if (!is.null(.r)) {
      .lines[[as.character(.i)]] <- .r$expr
      .cand <- c(.cand, .r$thetas)
    }
  }
  if (length(.cand) == 0L) {
    return(NULL)
  }
  .newUi <- .muPowUi(ui, .lines)
  # keep only the exponents mu2 accepts as mu-referenced covariate coefficients
  .ok <- .cand %in% .newUi$mu2RefCovariateReplaceDataFrame$covariateParameter
  if (!all(.ok)) {
    .lines <- list()
    for (.i in seq_along(.lstExpr)) {
      .r <- .muPowLine(.lstExpr[[.i]], .cand[.ok], .covs, .etas, data)
      if (!is.null(.r)) {
        .lines[[as.character(.i)]] <- .r$expr
      }
    }
    if (length(.lines) == 0L) {
      return(NULL)
    }
    .newUi <- .muPowUi(ui, .lines)
  }
  for (.i in names(.lines)) {
    .muRefTrans$cur[[length(.muRefTrans$cur) + 1L]] <-
      list(old = .lstExpr[[as.integer(.i)]][[3]], new = .lines[[.i]][[3]])
  }
  for (.t in .cand[.ok]) {
    warning(sprintf("'%s' power covariate moved into exp(), mu-referenced", .t), call. = FALSE)
  }
  .newUi
}
