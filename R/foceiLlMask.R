#' Make the protected operands of a log-density constants where rxode2 freezes them (#2253)
#'
#' rxode2 evaluates `log(u)` at `u <= 0` and a division by, or negative power of, `u == 0` as a protected
#' constant, but symengine differentiates them as if they still moved.  Every such operand `N` that
#' reads a parameter or a state is written `g * N + c`: `g = 0` and `c` the protected constant where the
#' protection was hit, `g = 1` and `c = 0` elsewhere.  The value is the same and `g` and `c` are constants
#' to symengine, so any derivative of the result, of any order, is that of the value rxode2 computes: a
#' frozen term drops out and the terms beside it stay.
#' @param pred symengine log-density
#' @param moving names of the states (and lagged variables) that move
#' @param prefix prefix of the generated variables
#' @return list with `pred`, the masked log-density, and `nodes`, the operands for `.foceiLlMaskLines()`
#' @noRd
.foceiLlMask <- function(pred, moving, prefix = "rx_ll") {
  .env <- new.env(parent = emptyenv())
  .env$nodes <- list()
  # the masked form of operand `raw`, whose own operands are masked in `new`
  .mask <- function(raw, new, type, arg, pow = NULL, value) {
    .key <- paste(type, symengine::get_str(raw))
    .k <- match(.key, names(.env$nodes))
    if (is.na(.k)) {
      .k <- length(.env$nodes) + 1L
      .env$nodes[[.key]] <- list(
        type = type,
        arg = arg,
        pow = pow,
        value = min(value, .Machine$double.xmax),
        name = paste0(prefix, c("g_", "c_"), .k, "_")
      )
    }
    .n <- .env$nodes[[.k]]$name
    symengine::S(.n[1L]) * new + symengine::S(.n[2L])
  }
  # a linCmt() call of fixed parameters still moves with an eta in f() or alag()
  .moves <- function(e) .foceiLlFlatMoves(e, moving) || grepl("linCmt", symengine::get_str(e), fixed = TRUE)
  # a divisor of parameters alone is only 0 at a singular value of a parameter: it stays as it is, which
  # keeps `f = state / theta` recognizable to the builders
  .freezes <- function(e) {
    .moves(e) &&
      !all(grepl("^(THETA|ETA)_[0-9]+_$", vapply(symengine::free_symbols(e), symengine::get_str, "")))
  }
  .num <- function(e) symengine::get_type(e) %in% c("Integer", "RealDouble", "Rational")
  .val <- function(e) as.numeric(symengine::get_str(symengine::evalf(e)))
  .neg <- function(e) .num(e) && .val(e) < 0
  # a power rxode2 writes in the denominator of a product
  .isDen <- function(e) {
    symengine::get_type(e) == "Pow" &&
      symengine::get_type(symengine::get_args(e)[[2]]) %in% c("Integer", "Rational") &&
      .neg(symengine::get_args(e)[[2]])
  }
  .walkMul <- function(a) {
    .d <- vapply(a, .isDen, logical(1))
    .ret <- Reduce(`*`, lapply(a[!.d], .walk), symengine::S(1))
    if (!any(.d)) {
      return(.ret)
    }
    # the denominator is protected as one product
    .raw <- Reduce(`*`, a[.d])
    .new <- Reduce(`*`, lapply(a[.d], .walkPow, mask = FALSE))
    if (.freezes(.raw)) {
      .new <- .mask(.raw, .new, "div", 1 / .raw, value = 1 / .Machine$double.eps)
    }
    .ret * .new
  }
  # a number times one power is written as the power, not as a division, inside a sum
  .walkAdd <- function(e) {
    .a <- if (symengine::get_type(e) == "Mul") as.list(symengine::get_args(e)) else list()
    .n <- vapply(.a, .num, logical(1))
    if (length(.a) == 2L && sum(.n) == 1L && .isDen(.a[!.n][[1L]])) {
      return(.a[.n][[1L]] * .walkPow(.a[!.n][[1L]]))
    }
    .walk(e)
  }
  .walkPow <- function(e, mask = TRUE) {
    .a <- as.list(symengine::get_args(e))
    .b <- .walk(.a[[1]])
    .p <- .walk(.a[[2]])
    if (!mask || !.freezes(.a[[1]]) || (.num(.a[[2]]) && !.neg(.a[[2]]))) {
      return(.b^.p)
    }
    if (.num(.a[[2]])) {
      return(.mask(e, .b^.p, "pow", .a[[1]], value = .Machine$double.eps^.val(.p)))
    }
    # only the base is protected: the value still moves with the exponent
    .mask(e, .b, "base", .a[[1]], .a[[2]], .Machine$double.eps)^.p
  }
  # rebuilt node by node: subs() of one power also rewrites the other powers of its base
  .walk <- function(e) {
    .t <- symengine::get_type(e)
    if (.t %in% c("Symbol", "Integer", "RealDouble", "Rational", "Constant") || !.moves(e)) {
      return(e)
    }
    .a <- as.list(symengine::get_args(e))
    if (.t == "Add") {
      return(Reduce(`+`, lapply(.a, .walkAdd)))
    }
    if (.t == "Mul") {
      return(.walkMul(.a))
    }
    if (.t == "Pow") {
      return(.walkPow(e))
    }
    if (.t == "Log") {
      return(.mask(e, log(.walk(.a[[1]])), "log", .a[[1]], value = log(.Machine$double.eps)))
    }
    # a linCmt() or history call is read as it is
    .f <- sub("\\(.*$", "", symengine::get_str(e))
    if (.f %in% .foceiHistFn || startsWith(.f, "linCmt")) {
      return(e)
    }
    .new <- lapply(.a, .walk)
    if (identical(vapply(.a, symengine::get_str, ""), vapply(.new, symengine::get_str, ""))) {
      return(e)
    }
    if (.t == "FunctionSymbol") {
      return(symengine::FunctionSymbol(.f, .new))
    }
    # a function of symengine's own: its arguments go through symbols, the longest first (one can hold another)
    .sym <- lapply(seq_along(.a), function(.i) symengine::S(paste0(prefix, "a_", .i, "_")))
    for (.i in order(-nchar(vapply(.a, symengine::get_str, "")))) {
      e <- symengine::subs(e, .a[[.i]], .sym[[.i]])
    }
    for (.i in seq_along(.a)) {
      e <- symengine::subs(e, .sym[[.i]], .new[[.i]])
    }
    e
  }
  .pred <- .walk(symengine::S(pred))
  if (!length(.env$nodes)) {
    .pred <- pred
  }
  list(pred = .pred, nodes = unname(.env$nodes))
}

#' The suppressed `rx_llg_<k>_`/`rx_llc_<k>_` lines of the masked operands
#' @param nodes `nodes` of `.foceiLlMask()`
#' @param toRx converts a symengine expression to rxode2 text
#' @return character vector of lines, to come before the derivatives
#' @noRd
.foceiLlMaskLines <- function(nodes, toRx = function(e) rxode2::rxFromSE(e)) {
  unlist(lapply(nodes, function(.n) {
    if (.n$type == "log") {
      # log(1 + u), log(beta(a, b)), ... are written as log1p(u), lbeta(a, b), ..., which are not protected
      .log <- log(.n$arg)
      if (!startsWith(toRx(.log), "log(")) {
        return(paste0(.n$name, "~", c("1", "0")))
      }
    }
    .arg <- toRx(.n$arg)
    .hit <- if (.n$type == "log") paste0("(", .arg, "<=0)") else paste0("(", .arg, "==0)")
    if (!is.null(.n$pow)) {
      .hit <- paste0(.hit, "*(", toRx(.n$pow), "<0)")
    }
    .c <- sprintf("(1-%s)*(%.17g)", .n$name[1L], .n$value)
    paste0(.n$name, "~", c(paste0("1-", .hit), .c))
  }))
}

#' Mask the inner model's log-density in its symengine environment
#'
#' `rx_pred_` becomes the masked form for the derivatives; `.foceiLlUnmaskInner()` puts it back.
#' @param s symengine environment of the inner model
#' @param ui model UI
#' @return nothing, called for its side effects on `s`
#' @noRd
.foceiLlMaskInner <- function(s, ui) {
  s$..llMask <- NULL
  s$..llPredRaw <- NULL
  # rx_pred_ is a prediction, not a log-density, for a Gaussian-like endpoint built without llik
  s$..llMaskOn <- .foceiLlFlatOn(ui, TRUE, c("norm", "dnorm", "t", "cauchy")) &&
    !any(startsWith(as.character(s$..laggedVars), "rx_ar"))
  if (!s$..llMaskOn) {
    return(invisible())
  }
  .raw <- get("rx_pred_", envir = s)
  # the definitions name the snapshots of a reassigned lagged variable too
  .lagged <- unique(sub("=.*$", "", .foceiLagDefs(s)))
  .m <- .foceiLlMask(.raw, c(.rxode2stateOdeNoOutput(s), .lagged))
  if (length(.m$nodes)) {
    s$..llPredRaw <- .raw
    s$..llMask <- .m$nodes
    assign("rx_pred_", .m$pred, envir = s)
  }
  invisible()
}

#' Put the unmasked log-density back in the inner model's environment
#' @param s symengine environment of the inner model
#' @return nothing, called for its side effects on `s`
#' @noRd
.foceiLlUnmaskInner <- function(s) {
  if (!is.null(s$..llPredRaw)) {
    assign("rx_pred_", s$..llPredRaw, envir = s)
  }
  invisible()
}

#' An expression in masked operands, where the protection is not hit
#' @param e symengine expression
#' @param nodes `nodes` of `.foceiLlMask()`
#' @return `e` with every `g = 1` and `c = 0`
#' @noRd
.foceiLlMaskOff <- function(e, nodes) {
  for (.n in nodes) {
    e <- symengine::subs(e, symengine::S(.n$name[1L]), symengine::S(1))
    e <- symengine::subs(e, symengine::S(.n$name[2L]), symengine::S(0))
  }
  e
}
