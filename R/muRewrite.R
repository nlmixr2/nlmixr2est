# Rewrites of a parameter line into a mu-referenced exp(), as in
# `exp(tcl + eta.cl) * (WT/70)^b` -> `exp(tcl + eta.cl + b*log(WT/70))` (mu6,
# #1724).  The line's factors are flattened (`*`, `/`, parentheses), its exp()
# factors merged, and each rule moves the factors it recognizes into the
# exponent.  A rewrite is kept only when rxode2 then classifies the theta as
# mu-referenced; the user's lines are put back after the fit.

#' Label of a mu-reference type, as the mu2/mu3/mu4 notes write it
#'
#' @param n mu-reference number
#' @return label
#' @noRd
.muLabel <- function(n) {
  if (use.utf()) {
    paste0("\u03BC", intToUtf8(0x2080 + n))
  } else {
    paste0("mu", n)
  }
}

#' Flatten a product into its factors
#'
#' @param e language object
#' @param inv `TRUE` for a factor of the denominator
#' @return list of `list(e=, inv=)`
#' @noRd
.muFlat <- function(e, inv = FALSE) {
  while (is.call(e) && identical(e[[1]], quote(`(`))) {
    e <- e[[2]]
  }
  if (is.call(e) && length(e) == 3L) {
    if (identical(e[[1]], quote(`*`))) {
      return(c(.muFlat(e[[2]], inv), .muFlat(e[[3]], inv)))
    }
    if (identical(e[[1]], quote(`/`))) {
      return(c(.muFlat(e[[2]], inv), .muFlat(e[[3]], !inv)))
    }
  }
  if (is.call(e) && length(e) == 2L && identical(e[[1]], quote(`-`))) {
    return(c(list(list(e = -1, inv = FALSE)), .muFlat(e[[2]], inv)))
  }
  list(list(e = e, inv = inv))
}

#' Product of factors
#'
#' @param x list of language objects
#' @return language object (`1` when empty)
#' @noRd
.muProd <- function(x) {
  if (length(x) == 0L) {
    return(1)
  }
  Reduce(function(a, b) bquote(.(a) * .(b)), x)
}

#' Sum of terms
#'
#' @param x list of language objects
#' @return language object
#' @noRd
.muSum <- function(x) {
  Reduce(function(a, b) bquote(.(a) + .(b)), x)
}

#' mu6: a `(covariate expression)^theta` factor
#'
#' A divided factor uses `log(1/base)`: rxode2 does not mu-reference a negative
#' coefficient.
#'
#' @param f factor from `.muFlat()`
#' @param ctx rewrite context
#' @return `list(theta=, term=, note=)` or `NULL`
#' @noRd
.muRule6 <- function(f, ctx) {
  .e <- f$e
  if (!is.call(.e) || !identical(.e[[1]], quote(`^`)) || length(.e) != 3L || !is.name(.e[[3]])) {
    return(NULL)
  }
  .th <- as.character(.e[[3]])
  .base <- .e[[2]]
  while (is.call(.base) && identical(.base[[1]], quote(`(`))) {
    .base <- .base[[2]]
  }
  .v <- all.vars(.base)
  if (!(.th %in% ctx$thetas) || length(.v) == 0L || any(.v %in% c(ctx$allThetas, ctx$etas))) {
    return(NULL)
  }
  if (f$inv) {
    .base <- bquote(1 / (.(.base)))
  }
  # data covariates, or covariate-only model variables (mu3/mu4, by symengine)
  .val <- tryCatch(
    suppressMessages(.mu2CovValue(ctx$datEnv, deparse1(.base))$value),
    error = function(e) NULL
  )
  if (!is.numeric(.val)) {
    return(NULL)
  }
  .val <- .val[!is.na(.val)]
  if (length(.val) == 0L || !all(is.finite(.val) & .val > 0)) {
    return(NULL)
  }
  list(
    theta = .th,
    term = bquote(.(as.name(.th)) * log(.(.base))),
    note = paste0(.muLabel(6), " item: ", deparse1(if (f$inv) bquote(1 / .(.e)) else .e))
  )
}

#' Rewrite one model line
#'
#' @param expr model line
#' @param ctx rewrite context
#' @return `list(expr=, hits=)` or `NULL` when no rule applies
#' @noRd
.muRewriteLine <- function(expr, ctx) {
  if (!is.call(expr) || !(identical(expr[[1]], quote(`<-`)) || identical(expr[[1]], quote(`=`)))) {
    return(NULL)
  }
  .fac <- .muFlat(expr[[3]])
  .isExp <- vapply(
    .fac,
    function(f) !f$inv && is.call(f$e) && identical(f$e[[1]], quote(exp)) && length(f$e) == 2L,
    logical(1)
  )
  if (!any(vapply(.fac[.isExp], function(f) any(all.vars(f$e) %in% ctx$etas), logical(1)))) {
    return(NULL)
  }
  .hits <- list()
  .used <- rep(FALSE, length(.fac))
  for (.k in which(!.isExp)) {
    for (.rule in ctx$rules) {
      .h <- .rule(.fac[[.k]], ctx)
      if (!is.null(.h) && !(.h$theta %in% ctx$reject)) {
        .hits[[length(.hits) + 1L]] <- .h
        .used[.k] <- TRUE
        break
      }
    }
  }
  if (length(.hits) == 0L) {
    return(NULL)
  }
  .lead <- lapply(Filter(function(h) isTRUE(h$lead), .hits), function(h) h$term)
  .rest <- lapply(Filter(function(h) !isTRUE(h$lead), .hits), function(h) h$term)
  .exp <- bquote(exp(.(.muSum(c(.lead, lapply(.fac[.isExp], function(f) f$e[[2]]), .rest)))))
  .keep <- .fac[!.isExp & !.used]
  .num <- .muProd(c(list(.exp), lapply(Filter(function(f) !f$inv, .keep), function(f) f$e)))
  .den <- lapply(Filter(function(f) f$inv, .keep), function(f) f$e)
  .new <- expr
  .new[[3]] <- if (length(.den) == 0L) .num else bquote(.(.num) / .(.muProd(.den)))
  list(expr = .new, hits = .hits)
}

#' Rewrite every line of a ui
#'
#' @param ui rxode2 ui
#' @param ctx rewrite context
#' @return `list(ui=, lines=, hits=)` or `NULL`
#' @noRd
.muRewriteUi <- function(ui, ctx) {
  .lstExpr <- ui$lstExpr
  .lines <- integer(0)
  .hits <- list()
  for (.i in seq_along(.lstExpr)) {
    .r <- .muRewriteLine(.lstExpr[[.i]], ctx)
    if (!is.null(.r)) {
      .lstExpr[[.i]] <- .r$expr
      .lines <- c(.lines, .i)
      .hits <- c(.hits, .r$hits)
    }
  }
  if (length(.hits) == 0L) {
    return(NULL)
  }
  .ui <- ui
  suppressMessages(rxode2::model(.ui) <- rxode2::as.model(.lstExpr))
  list(ui = rxode2::rxUiDecompress(.ui), lines = .lines, hits = .hits)
}

#' Convert the new covariate expressions to data columns (as mu2 does)
#'
#' @param ui rewritten ui
#' @param data estimation data
#' @param record register the conversion for the restore
#' @return `list(ui=, data=)`
#' @noRd
.muRewriteConvert <- function(ui, data, record) {
  if (length(ui$mu2RefCovariateReplaceDataFrame$covariate) == 0L) {
    return(list(ui = ui, data = data))
  }
  .n <- suppressWarnings(as.integer(sub(
    "^nlmixrMuDerCov",
    "",
    grep("^nlmixrMuDerCov[0-9]+$", names(data), value = TRUE)
  )))
  .off <- if (length(.n) == 0L) 0L else max(.n)
  .ret <- suppressMessages(.uiModifyForCovs(ui, data, offset = .off, note = FALSE, record = record))
  .ret$ui <- rxode2::rxUiDecompress(.ret$ui)
  .ret
}

#' Is a rewrite mu-referenced once converted?
#'
#' @param h rule hit
#' @param ui converted ui
#' @return logical
#' @noRd
.muRewriteAccepted <- function(h, ui) {
  h$theta %in% ui$muRefCovariateDataFrame$covariateParameter
}

#' Pre-processing hook: mu-reference covariate forms rxode2 does not
#'
#' For a mu-referenced method (`.isMuMethod()`, `muRefCovAlg` not `FALSE`, not
#' `fast=TRUE`, which reuses the eta direction for these thetas already).
#'
#' @param ui rxode2 ui
#' @param est estimation method
#' @param data estimation data
#' @param control estimation control
#' @return list with the rewritten ui and data, or `NULL` when nothing changes
#' @noRd
.uiApplyMuRewrite <- function(ui, est, data, control) {
  if (!.isMuMethod(est, control) || isFALSE(control$muRefCovAlg) || isTRUE(control$fast)) {
    return(NULL)
  }
  if (!is.data.frame(data)) {
    return(NULL)
  }
  ui <- rxode2::rxUiDecompress(ui)
  .iniDf <- ui$iniDf
  .allThetas <- .iniDf$name[!is.na(.iniDf$ntheta)]
  .free <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix & is.na(.iniDf$err)]
  .free <- .free[!grepl("^rxBoundedTr[.]", .free)]
  # a theta used anywhere else cannot move into the mu-referenced phi
  .free <- .free[.mu5Count(ui$lstExpr, .free) == 1L]
  .etas <- .iniDf$name[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2]
  if (length(.free) == 0L || length(.etas) == 0L) {
    return(NULL)
  }
  .ctx <- list(
    thetas = .free,
    allThetas = .allThetas,
    etas = .etas,
    datEnv = .mu2CovEnv(ui, data),
    rules = list(.muRule6),
    reject = character(0)
  )
  repeat {
    .r <- .muRewriteUi(ui, .ctx)
    if (is.null(.r)) {
      return(NULL)
    }
    .conv <- .muRewriteConvert(.r$ui, data, record = FALSE)
    .bad <- unlist(lapply(.r$hits, function(h) if (.muRewriteAccepted(h, .conv$ui)) NULL else h$theta))
    if (length(.bad) == 0L) {
      break
    }
    .ctx$reject <- c(.ctx$reject, .bad)
  }
  .conv <- .muRewriteConvert(.r$ui, data, record = TRUE)
  for (.i in .r$lines) {
    .muRefTrans$cur[[length(.muRefTrans$cur) + 1L]] <- list(
      lineOld = deparse1(ui$lstExpr[[.i]]),
      lineNew = deparse1(.conv$ui$lstExpr[[.i]])
    )
  }
  .tv <- tryCatch(
    .nlmixrTimeVaryingCovariates(.conv$data, .conv$ui, control$rxControl),
    error = function(e) character(0)
  )
  .nlmixrSetMuRefTimeVarying(.conv$ui, .tv)
  for (.h in .r$hits) {
    .minfo(.h$note)
    warning(.h$note, call. = FALSE)
  }
  list(ui = .conv$ui, data = .conv$data)
}

#' Put a rewritten model line back
#'
#' @param model `model({...})` call
#' @param lineNew deparsed rewritten line
#' @param lineOld deparsed user line
#' @return model call
#' @noRd
.muLineRestore <- function(model, lineNew, lineOld) {
  .body <- model[[2]]
  for (.k in seq_along(.body)[-1]) {
    if (identical(deparse1(.body[[.k]]), lineNew)) {
      .body[[.k]] <- str2lang(lineOld)
    }
  }
  model[[2]] <- .body
  model
}

preProcessHooksAdd(".uiApplyMuRewrite", .uiApplyMuRewrite)
