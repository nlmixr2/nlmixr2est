# Natural-scale typical values: `v <- tv * exp(eta.v)` keeps `tv` out of the
# mu-referenced phi.  For a positive `tv` it equals `exp(log(tv) + eta.v)`, so
# every mu-referenced method fits `exp(rxBoundedTr.tv + eta.v)` and `tv` is
# back-transformed by the bounded-transform machinery ("log", #1724).

#' Rewrite one model line's natural-scale typical value into its `exp()` factor
#'
#' @param expr model line
#' @param thetas candidate theta names
#' @param etas eta names
#' @return list of `expr` (rewritten line) and `theta`, or `NULL`
#' @noRd
.muNatLine <- function(expr, thetas, etas) {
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
  .arg <- .fac[[which(.isExp)]][[2]]
  # an exp() that already holds a theta is mu-referenced (or not) on its own
  if (any(all.vars(.arg) %in% thetas)) {
    return(NULL)
  }
  .isTh <- vapply(.fac, function(f) is.name(f) && as.character(f) %in% thetas, logical(1))
  if (sum(.isTh) != 1L) {
    return(NULL)
  }
  .th <- as.character(.fac[[which(.isTh)]])
  .fac[[which(.isExp)]] <- bquote(exp(.(as.name(paste0("rxBoundedTr.", .th))) + .(.arg)))
  .fac <- .fac[!.isTh]
  .new <- expr
  .new[[3]] <- if (length(.fac) == 1L) .fac[[1]] else Reduce(function(a, b) bquote(.(a) * .(b)), .fac)
  list(expr = .new, theta = .th)
}

#' Build the ui with the selected typical values on the log scale
#'
#' @param ui rxode2 ui
#' @param rew list of line rewrites (line index, theta)
#' @param thetas thetas to rewrite
#' @param etas eta names
#' @return rewritten ui carrying `boundedTransforms`
#' @noRd
.muNatUi <- function(ui, rew, thetas, etas) {
  .lstExpr <- ui$lstExpr
  .iniDf <- ui$iniDf
  .transforms <- list()
  for (.r in rew) {
    if (!(.r$theta %in% thetas)) {
      next
    }
    .line <- .muNatLine(.lstExpr[[.r$i]], .r$theta, etas)
    .w <- which(.iniDf$name == .r$theta)
    .transforms[[length(.transforms) + 1L]] <- list(
      name = .r$theta,
      internalName = paste0("rxBoundedTr.", .r$theta),
      type = "log",
      lower = .iniDf$lower[.w],
      upper = .iniDf$upper[.w],
      initTrans = log(.iniDf$est[.w]),
      initOrig = .iniDf$est[.w],
      # strings: the ui writes its meta into fun(), which would evaluate a call
      lineOrig = deparse1(.lstExpr[[.r$i]]),
      lineNew = deparse1(.line$expr)
    )
    .iniDf[.w, c("name", "lower", "upper", "est")] <-
      list(paste0("rxBoundedTr.", .r$theta), -Inf, Inf, log(.iniDf$est[.w]))
    .lstExpr[[.r$i]] <- .line$expr
  }
  .model <- str2lang(paste0("model({", paste(vapply(.lstExpr, deparse1, character(1)), collapse = "\n"), "})"))
  .ini <- as.expression(lotri::as.lotri(.iniDf))
  .ini[[1]] <- quote(`ini`)
  .fun <- .getUiFunFromIniAndModel(ui, .ini, .model)
  .newUi <- rxode2::rxUiDecompress(suppressWarnings(.fun()))
  assign("modelName", ui$modelName, envir = .newUi)
  .newUi$boundedTransforms <- c(ui$boundedTransforms, .transforms)
  .newUi
}

#' Pre-processing hook: fit `theta * exp(eta)` mu-referenced on the log scale
#'
#' For a mu-referenced method (`.isMuMethod()`, `muRefCovAlg` not `FALSE`, not
#' `fast=TRUE`), a free structural theta with a positive start, used nowhere
#' else, multiplying an `exp()` of etas (and covariates) with no theta.
#'
#' @param ui rxode2 ui
#' @param est estimation method
#' @param data estimation data
#' @param control estimation control
#' @return list with the rewritten ui, or `NULL` when nothing changes
#' @noRd
.uiApplyMuNat <- function(ui, est, data, control) {
  # fast=TRUE: the analytic outer gradient declines any bounded transform and
  # already reuses the eta direction for these thetas (muRefExt)
  if (!.isMuMethod(est, control) || isFALSE(control$muRefCovAlg) || isTRUE(control$fast)) {
    return(NULL)
  }
  ui <- rxode2::rxUiDecompress(ui)
  if (length(tryCatch(ui$nlmixr2LikPenalty, error = function(e) NULL)) > 0L) {
    return(NULL)
  }
  .iniDf <- ui$iniDf
  .th <- .iniDf[!is.na(.iniDf$ntheta) & !.iniDf$fix & is.na(.iniDf$err) & .iniDf$est > 0, , drop = FALSE]
  .thetas <- .th$name[!grepl("^rxBoundedTr[.]", .th$name)]
  .allThetas <- .iniDf$name[!is.na(.iniDf$ntheta)]
  .etas <- .iniDf$name[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2]
  if (length(.thetas) == 0L || length(.etas) == 0L) {
    return(NULL)
  }
  .lstExpr <- ui$lstExpr
  .rew <- list()
  for (.i in seq_along(.lstExpr)) {
    .r <- .muNatLine(.lstExpr[[.i]], .allThetas, .etas)
    if (!is.null(.r) && .r$theta %in% .thetas) {
      .rew[[length(.rew) + 1L]] <- list(i = .i, theta = .r$theta)
    }
  }
  if (length(.rew) == 0L) {
    return(NULL)
  }
  .cand <- vapply(.rew, function(r) r$theta, character(1))
  # a theta used anywhere else cannot move into the mu-referenced phi
  .cand <- .cand[.mu5Count(.lstExpr, .cand) == 1L]
  if (length(.cand) == 0L) {
    return(NULL)
  }
  .newUi <- .muNatUi(ui, .rew, .cand, .etas)
  .ok <- .cand[paste0("rxBoundedTr.", .cand) %in% .newUi$muRefDataFrame$theta]
  if (length(.ok) == 0L) {
    return(NULL)
  }
  if (length(.ok) < length(.cand)) {
    .newUi <- .muNatUi(ui, .rew, .ok, .etas)
  }
  for (.tr in .newUi$boundedTransforms) {
    if (!identical(.tr$type, "log")) {
      next
    }
    warning(sprintf("'%s' fit as log(%s), mu-referenced", .tr$name, .tr$name), call. = FALSE)
    if (.tr$lower > 0 || is.finite(.tr$upper)) {
      warning(sprintf("bounds of '%s' not enforced when mu-referenced", .tr$name), call. = FALSE)
    }
  }
  list(ui = .newUi)
}

preProcessHooksAdd(".uiApplyMuNat", .uiApplyMuNat)
