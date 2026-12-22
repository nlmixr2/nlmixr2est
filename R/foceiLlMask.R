#' Make the protected operands of a log-density constants where rxode2 freezes them (#2253)
#'
#' rxode2 evaluates `log(u)` at `u <= 0` and a division by, or negative power of, `u == 0` as a protected
#' constant, but symengine differentiates them as if they still moved.  Every such operand `N` that
#' reads a parameter or a state is written `g * N + c` with `g = 0`, `c = N` where the protection was
#' hit and `g = 1`, `c = 0` elsewhere.  The value is the same, `g` and `c` are constants to symengine,
#' so any derivative of the result, of any order, is that of the value rxode2 computes: a frozen term
#' drops out and the terms beside it stay.
#' @param pred symengine log-density
#' @param moving names of the states (and lagged variables) that move
#' @param prefix prefix of the generated variables
#' @return list with `pred`, the masked log-density, and `nodes`, the operands for `.foceiLlMaskLines()`
#' @noRd
.foceiLlMask <- function(pred, moving, prefix = "rx_ll") {
  .env <- new.env(parent = emptyenv())
  .env$nodes <- list()
  # the masked form of operand `raw`, whose own operands are masked in `new`
  .mask <- function(raw, new, type, arg, pow = NULL) {
    .key <- paste(type, symengine::get_str(raw))
    .k <- match(.key, names(.env$nodes))
    if (is.na(.k)) {
      .k <- length(.env$nodes) + 1L
      .env$nodes[[.key]] <- list(
        raw = raw,
        type = type,
        arg = arg,
        pow = pow,
        name = paste0(prefix, c("g_", "c_"), .k, "_")
      )
    }
    .n <- .env$nodes[[.k]]$name
    symengine::S(.n[1L]) * new + symengine::S(.n[2L])
  }
  .num <- function(e) symengine::get_type(e) %in% c("Integer", "RealDouble", "Rational")
  .neg <- function(e) .num(e) && as.numeric(symengine::get_str(symengine::evalf(e))) < 0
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
    if (.foceiLlFlatMoves(.raw, moving)) {
      .new <- .mask(.raw, .new, "div", 1 / .raw)
    }
    .ret * .new
  }
  .walkPow <- function(e, mask = TRUE) {
    .a <- as.list(symengine::get_args(e))
    .b <- .walk(.a[[1]])
    .p <- .walk(.a[[2]])
    if (!mask || !.foceiLlFlatMoves(.a[[1]], moving) || (.num(.a[[2]]) && !.neg(.a[[2]]))) {
      return(.b^.p)
    }
    if (.num(.a[[2]])) {
      return(.mask(e, .b^.p, "pow", .a[[1]]))
    }
    # only the base is protected: the value still moves with the exponent
    .mask(e, .b, "base", .a[[1]], .a[[2]])^.p
  }
  # rebuilt node by node: subs() of one power also rewrites the other powers of its base
  .walk <- function(e) {
    .t <- symengine::get_type(e)
    if (.t %in% c("Symbol", "Integer", "RealDouble", "Rational", "Constant") || !.foceiLlFlatMoves(e, moving)) {
      return(e)
    }
    .a <- as.list(symengine::get_args(e))
    if (.t == "Add") {
      return(Reduce(`+`, lapply(.a, .walk)))
    }
    if (.t == "Mul") {
      return(.walkMul(.a))
    }
    if (.t == "Pow") {
      return(.walkPow(e))
    }
    if (.t == "Log") {
      return(.mask(e, log(.walk(.a[[1]])), "log", .a[[1]]))
    }
    # a linCmt() or history call is read as it is
    if (sub("\\(.*$", "", symengine::get_str(e)) %in% .foceiHistFn || startsWith(symengine::get_str(e), "linCmt")) {
      return(e)
    }
    for (.x in .a) {
      .y <- .walk(.x)
      if (!identical(symengine::get_str(.x), symengine::get_str(.y))) e <- symengine::subs(e, .x, .y)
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
    .arg <- toRx(.n$arg)
    .hit <- if (.n$type == "log") paste0("(", .arg, "<=0)") else paste0("(", .arg, "==0)")
    if (!is.null(.n$pow)) {
      .hit <- paste0(.hit, "*(", toRx(.n$pow), "<0)")
    }
    .val <- switch(.n$type, div = paste0("1/(", .arg, ")"), base = "2.220446049250313e-16", toRx(.n$raw))
    paste0(.n$name, "~", c(paste0("1-", .hit), paste0("(1-", .n$name[1L], ")*(", .val, ")")))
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
  .m <- .foceiLlMask(.raw, c(.rxode2stateOdeNoOutput(s), as.character(s$..laggedVars)))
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
