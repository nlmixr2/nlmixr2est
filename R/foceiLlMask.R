#' Make the protected operands of a prediction constants where rxode2 freezes them (#2253, #2435)
#'
#' rxode2 evaluates `log(u)` at `u <= 0` and a division by, or negative power of, `u == 0` as a protected
#' constant, but symengine differentiates them as if they still moved.  Every such operand `N` that
#' reads a parameter or a state is written `g * N + c`: `g = 0` and `c` the protected constant where the
#' protection was hit, `g = 1` and `c = 0` elsewhere.  The value is the same and `g` and `c` are constants
#' to symengine, so any derivative of the result, of any order, is that of the value rxode2 computes: a
#' frozen term drops out and the terms beside it stay.
#' @param pred symengine log-density, prediction or variance
#' @param moving names of the states (and lagged variables) that move
#' @param prefix prefix of the generated variables
#' @return list with `pred`, the masked expression, and `nodes`, the operands for `.foceiLlMaskLines()`
#' @noRd
.foceiLlMask <- function(pred, moving, prefix = "rx_ll") {
  .m <- .foceiLlMaskAll(list(pred), moving, prefix)
  list(pred = .m$exprs[[1L]], nodes = .m$nodes)
}

#' Mask several expressions of one model with shared operands
#' @param exprs list of symengine expressions
#' @inheritParams .foceiLlMask
#' @return list with `exprs`, the masked expressions (as given when nothing in them is masked), and `nodes`
#' @noRd
.foceiLlMaskAll <- function(exprs, moving, prefix = "rx_ll") {
  .ctx <- new.env(parent = emptyenv())
  .ctx$nodes <- list()
  .ctx$moving <- moving
  .ctx$prefix <- prefix
  .out <- lapply(exprs, function(.e) {
    .m <- .foceiLlMaskWalk(symengine::S(.e), .ctx)
    if (grepl(paste0(prefix, "g_"), symengine::get_str(.m), fixed = TRUE)) .m else .e
  })
  list(exprs = .out, nodes = unname(.ctx$nodes))
}

#' The masked form `g * new + c` of one operand
#' @param ctx environment of the walk: `nodes`, `moving` and `prefix`
#' @param raw the operand (its text and `type` identify it)
#' @param new the operand with its own operands masked
#' @param type `"log"`, `"div"` (the denominator of a product), `"pow"` or `"base"` (of a symbolic power)
#' @param arg the expression tested for the protection
#' @param value the protected constant
#' @param pow the symbolic exponent of a `"base"`
#' @return symengine expression
#' @noRd
.foceiLlMaskNode <- function(ctx, raw, new, type, arg, value, pow = NULL) {
  .key <- paste(type, symengine::get_str(raw))
  .k <- match(.key, names(ctx$nodes))
  if (is.na(.k)) {
    .k <- length(ctx$nodes) + 1L
    ctx$nodes[[.key]] <- list(
      type = type,
      arg = arg,
      pow = pow,
      value = min(value, .Machine$double.xmax),
      name = paste0(ctx$prefix, c("g_", "c_"), .k, "_")
    )
  }
  .n <- ctx$nodes[[.k]]$name
  symengine::S(.n[1L]) * new + symengine::S(.n[2L])
}

#' Does an expression move with a parameter or a state?
#'
#' A `linCmt()` call of fixed parameters still moves with an eta in `f()` or `alag()`.
#' @noRd
.foceiLlMaskMoves <- function(e, ctx) {
  .foceiLlFlatMoves(e, ctx$moving) || grepl("linCmt", symengine::get_str(e), fixed = TRUE)
}

#' Is a divisor (or the base of a power) masked?
#'
#' One of parameters alone is only 0 at a singular value of a parameter: it stays as it is, which keeps
#' `f = state / theta` recognizable to the builders.
#' @noRd
.foceiLlMaskFreezes <- function(e, ctx) {
  .foceiLlMaskMoves(e, ctx) &&
    !all(grepl("^(THETA|ETA)_[0-9]+_$", vapply(symengine::free_symbols(e), symengine::get_str, "")))
}

.foceiLlMaskIsNum <- function(e) symengine::get_type(e) %in% c("Integer", "RealDouble", "Rational")

.foceiLlMaskVal <- function(e) as.numeric(symengine::get_str(symengine::evalf(e)))

#' Is this a power rxode2 writes in the denominator of a product?
#' @noRd
.foceiLlMaskIsDen <- function(e) {
  if (symengine::get_type(e) != "Pow") {
    return(FALSE)
  }
  .p <- symengine::get_args(e)[[2]]
  symengine::get_type(.p) %in% c("Integer", "Rational") && .foceiLlMaskVal(.p) < 0
}

#' Mask the operands of a symengine expression
#'
#' The tree is rebuilt node by node: `subs()` of one power also rewrites the other powers of its base.
#' @param e symengine expression
#' @param ctx environment of the walk
#' @return masked expression
#' @noRd
.foceiLlMaskWalk <- function(e, ctx) {
  .t <- symengine::get_type(e)
  if (.t %in% c("Symbol", "Constant") || .foceiLlMaskIsNum(e) || !.foceiLlMaskMoves(e, ctx)) {
    return(e)
  }
  .a <- as.list(symengine::get_args(e))
  switch(
    .t,
    Add = Reduce(`+`, lapply(.a, .foceiLlMaskAddTerm, ctx = ctx)),
    Mul = .foceiLlMaskMul(.a, ctx),
    Pow = .foceiLlMaskPow(e, ctx),
    Log = .foceiLlMaskNode(
      ctx,
      e,
      log(.foceiLlMaskWalk(.a[[1]], ctx)),
      "log",
      .a[[1]],
      log(.Machine$double.eps)
    ),
    .foceiLlMaskFun(e, .a, ctx)
  )
}

#' Mask one term of a sum: a number times one power is written as the power, not as a division
#' @noRd
.foceiLlMaskAddTerm <- function(e, ctx) {
  .a <- if (symengine::get_type(e) == "Mul") as.list(symengine::get_args(e)) else list()
  .n <- vapply(.a, .foceiLlMaskIsNum, logical(1))
  if (length(.a) == 2L && sum(.n) == 1L && .foceiLlMaskIsDen(.a[!.n][[1L]])) {
    return(.a[.n][[1L]] * .foceiLlMaskPow(.a[!.n][[1L]], ctx))
  }
  .foceiLlMaskWalk(e, ctx)
}

#' Mask a product with factors `a`: its denominator is protected as one product
#' @noRd
.foceiLlMaskMul <- function(a, ctx) {
  .d <- vapply(a, .foceiLlMaskIsDen, logical(1))
  .ret <- Reduce(`*`, lapply(a[!.d], .foceiLlMaskWalk, ctx = ctx), symengine::S(1))
  if (!any(.d)) {
    return(.ret)
  }
  .raw <- Reduce(`*`, a[.d])
  .new <- Reduce(`*`, lapply(a[.d], .foceiLlMaskPow, ctx = ctx, mask = FALSE))
  if (.foceiLlMaskFreezes(.raw, ctx)) {
    .new <- .foceiLlMaskNode(ctx, .raw, .new, "div", 1 / .raw, 1 / .Machine$double.eps)
  }
  .ret * .new
}

#' Mask a power, or with `mask = FALSE` only the operands inside it
#' @noRd
.foceiLlMaskPow <- function(e, ctx, mask = TRUE) {
  .a <- as.list(symengine::get_args(e))
  .b <- .foceiLlMaskWalk(.a[[1]], ctx)
  .p <- .foceiLlMaskWalk(.a[[2]], ctx)
  if (!mask || !.foceiLlMaskFreezes(.a[[1]], ctx)) {
    return(.b^.p)
  }
  .eps <- .Machine$double.eps
  if (!.foceiLlMaskIsNum(.a[[2]])) {
    # only the base is protected: the value still moves with the exponent
    return(.foceiLlMaskNode(ctx, e, .b, "base", .a[[1]], .eps, .a[[2]])^.p)
  }
  .n <- .foceiLlMaskVal(.a[[2]])
  if (.n >= 0) {
    return(.b^.p)
  }
  .foceiLlMaskNode(ctx, e, .b^.p, "pow", .a[[1]], .eps^.n)
}

#' Mask the arguments `a` of a function call; a `linCmt()` or history call is read as it is
#' @noRd
.foceiLlMaskFun <- function(e, a, ctx) {
  .f <- sub("\\(.*$", "", symengine::get_str(e))
  if (.f %in% .foceiHistFn || startsWith(.f, "linCmt")) {
    return(e)
  }
  .new <- lapply(a, .foceiLlMaskWalk, ctx = ctx)
  .str <- vapply(a, symengine::get_str, "")
  if (identical(.str, vapply(.new, symengine::get_str, ""))) {
    return(e)
  }
  if (symengine::get_type(e) == "FunctionSymbol") {
    return(symengine::FunctionSymbol(.f, .new))
  }
  # a function of symengine's own: its arguments go through symbols, the longest first (one can hold another)
  .sym <- lapply(seq_along(a), function(.i) symengine::S(paste0(ctx$prefix, "a_", .i, "_")))
  for (.i in order(-nchar(.str))) {
    e <- symengine::subs(e, a[[.i]], .sym[[.i]])
  }
  for (.i in seq_along(a)) {
    e <- symengine::subs(e, .sym[[.i]], .new[[.i]])
  }
  e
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

#' Mask a model's prediction and variance in its symengine environment
#'
#' `rx_pred_` (a prediction or a log-density), `rx_r_` and `rx_pred_f_` become their masked forms for the
#' derivatives; `.foceiLlUnmaskInner()` puts them back.
#' @param s symengine environment of the inner or theta-sensitivity model
#' @param ui model UI
#' @return nothing, called for its side effects on `s`
#' @noRd
.foceiLlMaskInner <- function(s, ui) {
  s$..llMask <- NULL
  s$..llMaskRaw <- NULL
  # a log-density with an ar() residual is left as it is
  s$..llMaskOn <- !any(startsWith(as.character(s$..laggedVars), "rx_ar")) ||
    !.foceiLlFlatOn(ui, TRUE, c("norm", "dnorm", "t", "cauchy"))
  if (!s$..llMaskOn) {
    return(invisible())
  }
  .nm <- c("rx_pred_", "rx_r_", "rx_pred_f_")
  .nm <- .nm[vapply(.nm, exists, logical(1), envir = s, inherits = FALSE)]
  .raw <- mget(.nm, envir = s)
  # the definitions name the snapshots of a reassigned lagged variable too
  .lagged <- unique(sub("=.*$", "", .foceiLagDefs(s)))
  .m <- .foceiLlMaskAll(.raw, c(.rxode2stateOdeNoOutput(s), .lagged))
  if (length(.m$nodes)) {
    s$..llMaskRaw <- .raw
    s$..llMask <- .m$nodes
    list2env(.m$exprs, envir = s)
  }
  invisible()
}

#' The expression rxode2 evaluates for a variable `.foceiLlMaskInner()` may have masked
#' @param s symengine environment of the model
#' @param nm variable name
#' @return the unmasked expression
#' @noRd
.foceiLlRaw <- function(s, nm) {
  if (is.null(s$..llMaskRaw[[nm]])) get(nm, envir = s) else s$..llMaskRaw[[nm]]
}

#' Put the unmasked expressions back in the model's environment
#' @param s symengine environment of the inner model
#' @return nothing, called for its side effects on `s`
#' @noRd
.foceiLlUnmaskInner <- function(s) {
  if (!is.null(s$..llMaskRaw)) {
    list2env(s$..llMaskRaw, envir = s)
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
