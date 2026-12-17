# Rewrites of a parameter line into a mu-referenced exp(), as in
# `exp(tcl + eta.cl) * (WT/70)^b` -> `exp(tcl + eta.cl + b*log(WT/70))` (mu6)
# and `tv * exp(eta.v)` -> `exp(log(tv) + eta.v)` (mu7, #1724), along with
# `(1 + theta*SEX)` (mu5, #1315; also as an if/else, #1950).  A parameter is read as symengine loads the
# model (through its intermediates and if/else); its factors are flattened
# (`*`, `/`, parentheses), its exp() factors merged, and each rule moves the
# factors it recognizes into the exponent.  The intermediates it no longer
# needs are dropped.  A rewrite is kept only when rxode2 then classifies the
# theta as mu-referenced; the user's lines are put back after the fit.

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
  # symengine writes a divided power as x^(-b)
  if (is.call(e) && length(e) == 3L && identical(e[[1]], quote(`^`))) {
    .p <- e[[3]]
    while (is.call(.p) && identical(.p[[1]], quote(`(`))) {
      .p <- .p[[2]]
    }
    if (is.call(.p) && length(.p) == 2L && identical(.p[[1]], quote(`-`))) {
      return(.muFlat(bquote(.(e[[2]])^.(.p[[2]])), !inv))
    }
  }
  .c <- .muCommon(e)
  if (!is.null(.c)) {
    return(c(lapply(.c$common, function(f) list(e = f$e, inv = xor(f$inv, inv))), list(list(e = .c$rest, inv = inv))))
  }
  list(list(e = e, inv = inv))
}

#' Factors every branch of an `ifelse()`, or every term of a sum, shares
#'
#' symengine loads an if/else as `ifelse()` (or, with an older rxode2, as the
#' expanded `(cond)*a + (1-(cond))*b`); the typical value is read through it
#' once the shared factors are taken out.
#'
#' @param e expression
#' @return `list(common=, rest=)`, or `NULL` when nothing is shared
#' @noRd
.muCommon <- function(e) {
  .ife <- is.call(e) && identical(e[[1]], quote(ifelse)) && length(e) == 4L
  .parts <- if (.ife) {
    list(e[[3]], e[[4]])
  } else {
    lapply(.muTerms(e), function(t) if (t$neg) bquote(-.(t$e)) else t$e)
  }
  if (length(.parts) < 2L) {
    return(NULL)
  }
  .key <- function(f) paste0(f$inv, deparse1(f$e))
  .fac <- lapply(.parts, .muFlat)
  .common <- list()
  for (.f in .fac[[1]]) {
    if (is.numeric(.f$e)) {
      next
    }
    .at <- vapply(.fac, function(fl) match(.key(.f), vapply(fl, .key, character(1)), nomatch = 0L), integer(1))
    if (all(.at > 0L)) {
      .common[[length(.common) + 1L]] <- .f
      .fac <- Map(function(fl, k) fl[-k], .fac, .at)
    }
  }
  if (length(.common) == 0L) {
    return(NULL)
  }
  .side <- function(fl) {
    .num <- lapply(Filter(function(f) !f$inv, fl), function(f) f$e)
    .den <- lapply(Filter(function(f) f$inv, fl), function(f) f$e)
    if (length(.den) == 0L) .muProd(.num) else bquote(.(.muProd(.num)) / .(.muProd(.den)))
  }
  .sides <- lapply(.fac, .side)
  .rest <- if (.ife) {
    bquote(ifelse(.(e[[2]]), .(.sides[[1]]), .(.sides[[2]])))
  } else {
    Reduce(function(a, b) bquote(.(a) + .(b)), .sides)
  }
  list(common = .common, rest = .rest)
}

#' The parameter a model line assigns
#'
#' @param e model line: an assignment, or an `if`/`else` assigning one name
#' @return name, or `NULL`
#' @noRd
.muParamName <- function(e) {
  if (.muIsAssign(e)) {
    return(if (is.name(e[[2]])) as.character(e[[2]]) else NULL)
  }
  if (!is.call(e) || !identical(e[[1]], quote(`if`)) || .muAssignsOther(e)) {
    return(NULL)
  }
  .a <- .muAssigned(e)
  if (length(.a) == 1L) .a else NULL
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

#' Signed terms of a sum
#'
#' @param e language object
#' @param neg `TRUE` when the term is subtracted
#' @return list of `list(e=, neg=)`
#' @noRd
.muTerms <- function(e, neg = FALSE) {
  while (is.call(e) && identical(e[[1]], quote(`(`))) {
    e <- e[[2]]
  }
  if (is.call(e) && length(e) == 3L) {
    if (identical(e[[1]], quote(`+`))) {
      return(c(.muTerms(e[[2]], neg), .muTerms(e[[3]], neg)))
    }
    if (identical(e[[1]], quote(`-`))) {
      return(c(.muTerms(e[[2]], neg), .muTerms(e[[3]], !neg)))
    }
  }
  list(list(e = e, neg = neg))
}

#' Flat sum of expressions
#'
#' A nested sum (`a + (b + c)`) is not read as mu-referenced, so the terms are
#' joined at one level.
#'
#' @param x list of language objects
#' @return language object
#' @noRd
.muSum <- function(x) {
  .t <- unlist(lapply(x, .muTerms), recursive = FALSE)
  .ret <- if (.t[[1]]$neg) bquote(-.(.t[[1]]$e)) else .t[[1]]$e
  for (.k in seq_along(.t)[-1]) {
    .ret <- if (.t[[.k]]$neg) bquote(.(.ret) - .(.t[[.k]]$e)) else bquote(.(.ret) + .(.t[[.k]]$e))
  }
  .ret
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
    note = paste0(.muLabel(6), " item: ", deparse1(.muNoteText(if (f$inv) bquote(1 / .(.e)) else .e)))
  )
}

#' Sign of a natural-scale typical value, from its bounds and estimate
#'
#' Bounds on one side of 0 fix the sign; otherwise an open bound lets the
#' estimate pick it.  Finite bounds on both sides of 0, or a zero start (no
#' sign, no log), keep the model as written.
#'
#' @param lower,upper,est the theta's bounds and estimate
#' @return `1`, `-1`, or `NULL` when refused; attribute `forced` is `TRUE` when
#'   mu-referencing takes away the other sign
#' @noRd
.muNatSign <- function(lower, upper, est) {
  if (!is.finite(est) || est == 0) {
    return(NULL)
  }
  if (lower >= 0) {
    return(if (est > 0) 1 else NULL)
  }
  if (upper <= 0) {
    return(if (est < 0) -1 else NULL)
  }
  if (is.finite(lower) && is.finite(upper)) {
    return(NULL)
  }
  structure(sign(est), forced = TRUE)
}

#' Bounds of a mu7 theta on its log scale
#'
#' `lower <= tv <= upper` is `log(lower) <= log(tv) <= log(upper)`, and for a
#' negative one `log(-upper) <= log(-tv) <= log(-lower)`.
#'
#' @param lower,upper the theta's bounds
#' @param sign `.muNatSign()` result
#' @param bounded does the method enforce the bounds of a mu-referenced theta?
#' @return `c(lower, upper)` of the log-scale theta
#' @noRd
.muNatLogBounds <- function(lower, upper, sign, bounded) {
  if (!bounded) {
    return(c(-Inf, Inf))
  }
  log(pmax(sort(as.numeric(sign) * c(lower, upper)), 0))
}

#' mu7: a natural-scale typical value, `tv * exp(eta.v)`
#'
#' The theta is fit as `rxBoundedTr.tv = log(tv)` (`log(-tv)`, written
#' `-exp(...)`, for a negative one) and back-transformed after the fit.
#'
#' @param f factor from `.muFlat()`
#' @param ctx rewrite context
#' @return `list(theta=, term=, lead=TRUE, sign=, note=)` or `NULL`
#' @noRd
.muRule7 <- function(f, ctx) {
  if (f$inv || !is.name(f$e)) {
    return(NULL)
  }
  .th <- as.character(f$e)
  .sgn <- ctx$sign7[[.th]]
  if (!(.th %in% ctx$thetas) || is.null(.sgn)) {
    return(NULL)
  }
  list(
    theta = .th,
    internal = paste0("rxBoundedTr.", .th),
    type = if (.sgn < 0) "nlog" else "log",
    initTrans = log(.sgn * ctx$est[[.th]]),
    forced = isTRUE(attr(.sgn, "forced")),
    term = as.name(paste0("rxBoundedTr.", .th)),
    lead = TRUE,
    sign = .sgn,
    note = paste0(.muLabel(7), " item: log(", if (.sgn < 0) "-", .th, ")")
  )
}

#' mu5: a multiplicative 0/1 covariate effect, `(1 + theta*SEX)`
#'
#' For a 0/1 covariate `1 + theta*SEX == exp(log(1 + theta)*SEX)`; the theta is
#' fit as `rxBoundedTr.theta = log(1 + theta)` (#1315).
#'
#' @param f factor from `.muFlat()`
#' @param ctx rewrite context
#' @return `list(theta=, term=, ...)` or `NULL`
#' @noRd
.muRule5 <- function(f, ctx) {
  if (f$inv) {
    return(NULL)
  }
  .m <- .mu5Match(f$e, ctx$thetas, ctx$binCovs)
  .cov <- if (is.null(.m)) NULL else as.name(.m[["cov"]])
  if (is.null(.m)) {
    .m <- .mu5Levels(f$e, ctx)
    .cov <- .m$cov
  }
  if (is.null(.m) || !(ctx$est[[.m[["theta"]]]] > -1)) {
    return(NULL)
  }
  .th <- .m[["theta"]]
  .in <- paste0("rxBoundedTr.", .th)
  list(
    theta = .th,
    internal = .in,
    type = "log1p",
    initTrans = log1p(ctx$est[[.th]]),
    term = bquote(.(as.name(.in)) * .(.cov)),
    note = paste0(.muLabel(5), " item: log(1+", .th, ")")
  )
}

#' mu5 written as an if/else: `1` at one level of a 0/1 covariate, `1 + theta`
#' at the other
#'
#' symengine loads `if (SEX == 1) f <- 1 + s else f <- 1` as an `ifelse()` or
#' as the blend `(1 + s)*(SEX == 1) + (1 - (SEX == 1))`; either is read by its
#' values at both levels.  Only arithmetic and comparisons, with the theta read
#' once, are taken: at each level that is a ratio of linear functions of the
#' theta, so equal to `1 + theta` at three values means equal everywhere
#' (more are probed against a near pole).
#'
#' @param e factor
#' @param ctx rewrite context
#' @return `list(theta=, cov=)`, `cov` the covariate expression multiplying the
#'   theta (`SEX` or `(1 - SEX)`), or `NULL`
#' @noRd
.mu5Levels <- function(e, ctx) {
  .v <- all.vars(e)
  .th <- intersect(.v, ctx$thetas)
  .cv <- intersect(.v, ctx$binCovs)
  if (length(.v) != 2L || length(.th) != 1L || length(.cv) != 1L) {
    return(NULL)
  }
  .ops <- c("+", "-", "*", "/", "(", "ifelse", "==", "!=", "<", ">", "<=", ">=", "&", "|", "!")
  .n <- all.names(e)
  if (sum(.n == .th) != 1L || !all(.n %in% c(.ops, .v))) {
    return(NULL)
  }
  .at <- function(cv, th) {
    .env <- new.env(parent = mu2env)
    assign(.cv, cv, envir = .env)
    assign(.th, th, envir = .env)
    .r <- tryCatch(as.numeric(eval(e, .env)), error = function(e) NA_real_)
    if (length(.r) == 1L) .r else NA_real_
  }
  .s <- c(-0.9, -0.27, 0.13, 0.71, 7.3, 113)
  .lev <- vapply(.s, function(th) c(.at(0, th), .at(1, th)), numeric(2))
  .is <- function(x, y) all(is.finite(x)) && all(abs(x - y) < 1e-12 * pmax(1, abs(y)))
  .cov <- as.name(.cv)
  if (.is(.lev[1, ], 1) && .is(.lev[2, ], 1 + .s)) {
    return(list(theta = .th, cov = .cov))
  }
  if (.is(.lev[1, ], 1 + .s) && .is(.lev[2, ], 1)) {
    return(list(theta = .th, cov = bquote((1 - .(.cov)))))
  }
  NULL
}

#' Does an exp() argument hold its own typical value?
#'
#' A term with a theta and no covariate (`tcl` in `exp(tcl + eta.cl)`) is an
#' intercept; a second one from mu7 would leave the eta's theta ambiguous.
#'
#' @param args exp() arguments
#' @param ctx rewrite context
#' @return logical
#' @noRd
.muHasIntercept <- function(args, ctx) {
  .known <- c(ctx$allThetas, ctx$etas)
  any(vapply(
    unlist(lapply(args, .muTerms), recursive = FALSE),
    function(t) {
      .v <- all.vars(t$e)
      any(.v %in% ctx$allThetas) && all(.v %in% .known)
    },
    logical(1)
  ))
}

#' A parameter's value as the estimation loads the model
#'
#' The model is loaded into symengine once (`ui$loadPrune`, if/else pruned),
#' which reads a parameter through every line it is assigned from; `THETA[n]`
#' and `ETA[n]` are named back from the ini block.
#'
#' @param ui rxode2 ui
#' @return function of a parameter name giving its loaded right-hand side, or
#'   `NULL`
#' @noRd
.muSeReader <- function(ui) {
  .iniDf <- ui$iniDf
  .wt <- !is.na(.iniDf$ntheta)
  .theta <- stats::setNames(.iniDf$name[.wt], .iniDf$ntheta[.wt])
  .we <- !is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2
  .eta <- stats::setNames(.iniDf$name[.we], .iniDf$neta1[.we])
  .named <- function(e) {
    if (!is.call(e)) {
      return(e)
    }
    if (identical(e[[1]], quote(`[`)) && length(e) == 3L && is.name(e[[2]])) {
      .m <- switch(as.character(e[[2]]), THETA = .theta, ETA = .eta, NULL)
      .n <- if (is.null(.m)) NA_character_ else .m[as.character(e[[3]])]
      if (!is.na(.n)) {
        return(as.name(.n))
      }
    }
    for (.k in seq_along(e)[-1]) {
      e[[.k]] <- .named(e[[.k]])
    }
    e
  }
  .cache <- new.env(parent = emptyenv())
  function(name) {
    if (is.null(.cache$s)) {
      .cache$s <- tryCatch(suppressMessages(ui$loadPrune), error = function(e) FALSE)
    }
    .s <- .cache$s
    if (isFALSE(.s)) {
      return(NULL)
    }
    .v <- get0(name, envir = .s, inherits = FALSE)
    if (!inherits(.v, "Basic")) {
      return(NULL)
    }
    tryCatch(.named(str2lang(rxode2::rxFromSE(.v))), error = function(e) NULL)
  }
}

#' Model variables `linCmt()` reads without naming them
#'
#' @param ui rxode2 ui
#' @return names read by the expanded `linCmtA()`/`linCmtB()` call, or `NULL`
#'   when they cannot be told
#' @noRd
.muLinCmtReads <- function(ui) {
  if (!any(vapply(ui$lstExpr, function(e) "linCmt" %in% all.names(e), logical(1)))) {
    return(character(0))
  }
  .vars <- function(e) {
    if (!is.call(e)) {
      return(character(0))
    }
    if (identical(e[[1]], quote(linCmtA)) || identical(e[[1]], quote(linCmtB))) {
      return(all.vars(e))
    }
    unlist(lapply(as.list(e)[-1], .vars))
  }
  tryCatch(
    unique(.vars(str2lang(paste0("{\n", rxode2::rxGetLin(rxode2::rxNorm(ui$mv0)), "\n}")))),
    error = function(e) NULL
  )
}

#' Names a rewrite never drops
#'
#' @param ui rxode2 ui
#' @return what `linCmt()` reads, or every assigned name when that is unknown
#' @noRd
.muRewriteKeep <- function(ui) {
  .lc <- .muLinCmtReads(ui)
  if (is.null(.lc)) unique(unlist(lapply(ui$lstExpr, .muAssigned))) else .lc
}

#' A loaded expression as the user would write it
#'
#' symengine writes `WT/70` as `0.0142857142857143*WT`; a factor whose
#' reciprocal is a whole number goes back to a division.
#'
#' @param e expression
#' @return expression
#' @noRd
.muNoteText <- function(e) {
  if (!is.call(e)) {
    return(e)
  }
  e[-1] <- lapply(as.list(e)[-1], .muNoteText)
  if (identical(e[[1]], quote(`*`)) && length(e) == 3L) {
    for (.k in 2:3) {
      .c <- e[[.k]]
      if (is.numeric(.c) && length(.c) == 1L && .c > 0 && .c < 1) {
        .d <- round(1 / .c)
        if (abs(1 / .c - .d) < 1e-9 * .d) {
          return(bquote(.(e[[5L - .k]]) / .(.d)))
        }
      }
    }
  }
  e
}

#' Is a model line a plain assignment?
#'
#' @param e model line
#' @return logical
#' @noRd
.muIsAssign <- function(e) {
  is.call(e) && length(e) == 3L && (identical(e[[1]], quote(`<-`)) || identical(e[[1]], quote(`=`)))
}

#' Names a model line assigns (inside `if`/`else` too)
#'
#' @param e model line
#' @return character
#' @noRd
.muAssigned <- function(e) {
  if (!is.call(e)) {
    return(character(0))
  }
  .r <- if (.muIsAssign(e) && is.name(e[[2]])) as.character(e[[2]]) else character(0)
  unique(c(.r, unlist(lapply(as.list(e)[-1], .muAssigned))))
}

#' Does a model line assign anything but a name (`f(depot)`, `d/dt(x)`)?
#'
#' @param e model line
#' @return logical
#' @noRd
.muAssignsOther <- function(e) {
  if (!is.call(e)) {
    return(FALSE)
  }
  (.muIsAssign(e) && !is.name(e[[2]])) || any(vapply(as.list(e)[-1], .muAssignsOther, logical(1)))
}

#' Names a model line reads
#'
#' @param e model line
#' @return character
#' @noRd
.muReads <- function(e) {
  if (.muIsAssign(e)) {
    return(if (is.name(e[[2]])) all.vars(e[[3]]) else all.vars(e))
  }
  if (is.call(e) && (identical(e[[1]], quote(`if`)) || identical(e[[1]], quote(`{`)))) {
    return(unique(unlist(lapply(as.list(e)[-1], .muReads))))
  }
  all.vars(e)
}

#' Earlier lines a parameter line is assigned from, directly or not
#'
#' @param i parameter line
#' @param lstExpr model lines
#' @return names the line depends on
#' @noRd
.muDeps <- function(i, lstExpr) {
  .need <- .muReads(lstExpr[[i]])
  for (.j in rev(seq_len(i - 1L))) {
    if (any(.muAssigned(lstExpr[[.j]]) %in% .need)) {
      .need <- union(.need, .muReads(lstExpr[[.j]]))
    }
  }
  .need
}

#' Earlier lines a rewritten parameter line no longer needs
#'
#' A line goes when everything it assigns fed the parameter and nothing else
#' reads it any more.
#'
#' @param i parameter line
#' @param lstExpr model lines, the parameter line rewritten (`NULL` for a
#'   dropped line)
#' @param deps `.muDeps()` of the user's parameter line
#' @param keep names never dropped (read by `linCmt()`)
#' @return indices of the lines to drop
#' @noRd
.muDropDead <- function(i, lstExpr, deps, keep) {
  .live <- which(!vapply(lstExpr, is.null, logical(1)))
  .reads <- lapply(lstExpr, function(e) if (is.null(e)) character(0) else .muReads(e))
  .drop <- integer(0)
  repeat {
    .new <- integer(0)
    for (.j in setdiff(.live[.live < i], .drop)) {
      .a <- .muAssigned(lstExpr[[.j]])
      .others <- unlist(.reads[setdiff(.live, c(.drop, .j))])
      if (length(.a) > 0L && all(.a %in% deps) && !any(.a %in% c(.others, keep)) && !.muAssignsOther(lstExpr[[.j]])) {
        .new <- c(.new, .j)
      }
    }
    if (length(.new) == 0L) {
      return(sort(.drop))
    }
    .drop <- c(.drop, .new)
  }
}

#' Rewrite one parameter line
#'
#' The line is read as the estimation loads it (`.muSeReader()`) and replaced
#' by its mu-referenced form; the earlier lines it no longer needs are dropped
#' and come back with it after the fit.
#'
#' @param i parameter line
#' @param lstExpr0 user's model lines
#' @param lstExpr current model lines (`NULL` for a dropped line)
#' @param ctx rewrite context
#' @return `list(expr=, hits=, drop=)` or `NULL` when no rule applies
#' @noRd
.muRewriteLine <- function(i, lstExpr0, lstExpr, ctx) {
  .p <- .muParamName(lstExpr0[[i]])
  if (is.null(.p)) {
    return(NULL)
  }
  if (sum(vapply(lstExpr0, function(e) .p %in% .muAssigned(e), logical(1))) != 1L) {
    return(NULL)
  }
  .val <- ctx$read(.p)
  if (is.null(.val)) {
    return(NULL)
  }
  .fac <- .muFlat(.val)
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
        .h$k <- .k
        .hits[[length(.hits) + 1L]] <- .h
        .used[.k] <- TRUE
        break
      }
    }
  }
  .args <- lapply(.fac[.isExp], function(f) f$e[[2]])
  .isLead <- vapply(.hits, function(h) isTRUE(h$lead), logical(1))
  if (any(.isLead) && (sum(.isLead) > 1L || .muHasIntercept(.args, ctx))) {
    # the eta already has a typical value, or two would compete for it
    .drop <- vapply(.hits[.isLead], function(h) h$k, integer(1))
    .used[.drop] <- FALSE
    .hits <- .hits[!.isLead]
    .isLead <- .isLead[!.isLead]
  }
  if (length(.hits) == 0L) {
    return(NULL)
  }
  # a theta also read elsewhere in the value (an if condition, another branch)
  .names <- unlist(lapply(.fac, function(f) all.names(f$e)))
  if (any(vapply(.hits, function(h) sum(.names == h$theta) != 1L, logical(1)))) {
    return(NULL)
  }
  .lead <- lapply(.hits[.isLead], function(h) h$term)
  .rest <- lapply(.hits[!.isLead], function(h) h$term)
  .exp <- bquote(exp(.(.muSum(c(.lead, .args, .rest)))))
  if (any(.isLead) && .hits[.isLead][[1]]$sign < 0) {
    .exp <- bquote(-.(.exp))
  }
  .keep <- .fac[!.isExp & !.used]
  .num <- c(list(.exp), lapply(Filter(function(f) !f$inv, .keep), function(f) f$e))
  .den <- lapply(Filter(function(f) f$inv, .keep), function(f) f$e)
  .rhs <- if (length(.den) == 0L) .muProd(.num) else bquote(.(.muProd(.num)) / .(.muProd(.den)))
  # the loaded value reads data columns: the model must not assign over them
  # before the parameter line
  .internal <- vapply(.hits, function(h) if (is.null(h$internal)) "" else h$internal, character(1))
  .free <- setdiff(all.vars(.rhs), c(ctx$allThetas, ctx$etas, .internal))
  .before <- unique(unlist(lapply(lstExpr0[seq_len(i - 1L)], .muAssigned)))
  if (any(.free %in% .before)) {
    return(NULL)
  }
  .new <- bquote(.(as.name(.p)) <- .(.rhs))
  .cur <- lstExpr
  .cur[[i]] <- .new
  .drop <- .muDropDead(i, .cur, .muDeps(i, lstExpr0), ctx$keep)
  .cur[.drop] <- list(NULL)
  # a theta moved into the exponent must not be read anywhere else
  .rest <- unlist(lapply(.cur[-i], function(e) if (is.null(e)) NULL else all.vars(e)))
  if (any(vapply(.hits, function(h) h$theta %in% .rest, logical(1)))) {
    return(NULL)
  }
  if (!.muRewriteExact(.val, .rhs, .hits, ctx)) {
    return(NULL)
  }
  list(expr = .new, hits = .hits, drop = .drop)
}

#' Does a rewrite give the parameter its loaded value?
#'
#' Both are evaluated at data rows and fixed parameter values (transformed
#' thetas at their internal value); a rewrite that is not exact is refused.
#'
#' @param old loaded right-hand side
#' @param new rewritten right-hand side
#' @param hits rule hits
#' @param ctx rewrite context
#' @return logical
#' @noRd
.muRewriteExact <- function(old, new, hits, ctx) {
  .vars <- unique(c(all.vars(old), all.vars(new)))
  .val <- list()
  .k <- 0L
  for (.v in .vars) {
    .k <- .k + 1L
    .val[[.v]] <- if (.v %in% ctx$etas) 0.05 * .k else 0.4 + 0.1 * .k
  }
  for (.h in hits) {
    .th <- .val[[.h$theta]]
    if (is.null(.th)) {
      .th <- 0.5
    }
    if (identical(.h$type, "log1p")) {
      .th <- 0.1 + 0.01 * .k
    } else if (!is.null(.h$internal)) {
      .th <- .h$sign * abs(.th)
    }
    .val[[.h$theta]] <- .th
    if (!is.null(.h$internal)) {
      .val[[.h$internal]] <- if (identical(.h$type, "log1p")) log1p(.th) else log(.h$sign * .th)
    }
  }
  .cov <- intersect(.vars, names(ctx$data))
  .rows <- which(stats::complete.cases(ctx$data[, .cov, drop = FALSE]))
  .rows <- unique(.rows[round(seq(1, length(.rows), length.out = min(5L, length(.rows))))])
  if (length(.cov) > 0L && length(.rows) == 0L) {
    return(FALSE)
  }
  .run <- function(e, row) {
    .env <- new.env(parent = mu2env)
    for (.v in names(.val)) {
      assign(.v, .val[[.v]], envir = .env)
    }
    for (.c in .cov) {
      assign(.c, ctx$data[[.c]][row], envir = .env)
    }
    eval(e, .env)
  }
  for (.row in if (length(.rows) == 0L) 1L else .rows) {
    .a <- tryCatch(.run(old, .row), error = function(e) NA_real_)
    .b <- tryCatch(.run(new, .row), error = function(e) NA_real_)
    if (!is.finite(.a) || !is.finite(.b) || abs(.a - .b) > 1e-8 * max(1, abs(.a))) {
      return(FALSE)
    }
  }
  TRUE
}

#' A model line as text that parses back to it
#'
#' Unlike `deparse1()`, keeps a block's statements on their own lines; the
#' text round trip writes the parentheses a rewritten call implies.
#'
#' @param e model line
#' @return character
#' @noRd
.muDeparse <- function(e) {
  paste(deparse(e, width.cutoff = 500L), collapse = "\n")
}

#' Rewrite every parameter line of a ui
#'
#' Lines are read last to first, so a parameter takes the intermediates only
#' it reads with it.
#'
#' @param ui rxode2 ui
#' @param ctx rewrite context
#' @return `list(ui=, chains=, hits=)` or `NULL`; a chain is
#'   `list(line=, old=, at=)`: the parameter line, the user's lines it
#'   replaces (dropped lines first) and its index in the rewritten model
#' @noRd
.muRewriteUi <- function(ui, ctx) {
  .lstExpr0 <- ui$lstExpr
  .lstExpr <- .lstExpr0
  .chains <- list()
  .hits <- list()
  for (.i in rev(seq_along(.lstExpr0))) {
    if (is.null(.lstExpr[[.i]])) {
      next
    }
    .r <- .muRewriteLine(.i, .lstExpr0, .lstExpr, ctx)
    if (is.null(.r)) {
      next
    }
    .lstExpr[[.i]] <- .r$expr
    .lstExpr[.r$drop] <- list(NULL)
    .ch <- list(line = .i, old = vapply(.lstExpr0[c(.r$drop, .i)], .muDeparse, character(1)))
    .chains[[length(.chains) + 1L]] <- .ch
    .hits <- c(.hits, lapply(.r$hits, function(h) c(h, list(chain = length(.chains)))))
  }
  if (length(.hits) == 0L) {
    return(NULL)
  }
  .live <- !vapply(.lstExpr, is.null, logical(1))
  for (.c in seq_along(.chains)) {
    .chains[[.c]]$at <- sum(.live[seq_len(.chains[[.c]]$line)])
  }
  .lstExpr <- .lstExpr[.live]
  .iniDf <- ui$iniDf
  for (.h in .hits) {
    if (is.null(.h$internal)) {
      next
    }
    .w <- which(.iniDf$name == .h$theta)
    .bnd <- if (identical(.h$type, "log1p")) {
      c(-Inf, Inf)
    } else {
      .muNatLogBounds(.iniDf$lower[.w], .iniDf$upper[.w], .h$sign, ctx$bounded)
    }
    .iniDf[.w, c("name", "lower", "upper", "est")] <- list(.h$internal, .bnd[1], .bnd[2], .h$initTrans)
  }
  .model <- str2lang(paste0("model({", paste(vapply(.lstExpr, .muDeparse, character(1)), collapse = "\n"), "})"))
  .ini <- as.expression(lotri::as.lotri(.iniDf))
  .ini[[1]] <- quote(`ini`)
  .fun <- .getUiFunFromIniAndModel(ui, .ini, .model)
  .newUi <- rxode2::rxUiDecompress(suppressMessages(suppressWarnings(.fun())))
  assign("modelName", ui$modelName, envir = .newUi)
  .newUi$boundedTransforms <- ui$boundedTransforms
  list(ui = .newUi, chains = .chains, hits = .hits)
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
  if (isTRUE(h$lead)) {
    return(h$internal %in% ui$muRefDataFrame$theta)
  }
  (if (is.null(h$internal)) h$theta else h$internal) %in% ui$muRefCovariateDataFrame$covariateParameter
}

#' Log-scale thetas of the mu7 rewrites
#'
#' @param ui rxode2 ui carrying `boundedTransforms`
#' @return internal theta names (`rxBoundedTr.tv`)
#' @noRd
.mu7LogThetas <- function(ui) {
  .tr <- tryCatch(ui$boundedTransforms, error = function(e) NULL)
  as.character(unlist(lapply(.tr, function(tr) {
    if (tr$type %in% c("log", "nlog")) tr$internalName
  })))
}

#' Bounded-transform records of the mu5/mu7 rewrites
#'
#' The line pairs (a rewritten parameter line and the user's lines it
#' replaces, on its first transform) restore the user's lines after the fit,
#' before the thetas are renamed back.
#'
#' @param hits accepted rule hits
#' @param chains `.muRewriteUi()` chains
#' @param ui user ui
#' @param newUi rewritten (and converted) ui
#' @param ctx rewrite context
#' @return list of transforms
#' @noRd
.muRewriteTransforms <- function(hits, chains, ui, newUi, ctx) {
  .iniDf <- ui$iniDf
  .ret <- list()
  .done <- integer(0)
  for (.h in hits) {
    if (is.null(.h$internal)) {
      next
    }
    .w <- which(.iniDf$name == .h$theta)
    .first <- !(.h$chain %in% .done)
    .done <- c(.done, .h$chain)
    .ch <- chains[[.h$chain]]
    .ret[[length(.ret) + 1L]] <- list(
      name = .h$theta,
      internalName = .h$internal,
      type = .h$type,
      lower = .iniDf$lower[.w],
      upper = .iniDf$upper[.w],
      initTrans = .h$initTrans,
      initOrig = .iniDf$est[.w],
      forced = isTRUE(.h$forced),
      # only a mu7 typical value keeps its (log) bounds
      enforced = ctx$bounded && !identical(.h$type, "log1p"),
      # strings: the ui writes its meta into fun(), which would evaluate a call
      lineOrig = if (.first) paste(.ch$old, collapse = "\n") else character(0),
      lineNew = if (.first) deparse1(newUi$lstExpr[[.ch$at]]) else character(0)
    )
  }
  .ret
}

#' Fit notes of the accepted rewrites
#'
#' @param hits accepted rule hits
#' @param transforms their bounded-transform records
#' @return nothing; raises the notes collected into `$runInfo`
#' @noRd
.muRewriteNotes <- function(hits, transforms) {
  .notes <- vapply(hits, function(h) h$note, character(1))
  for (.tr in transforms) {
    .neg <- identical(.tr$type, "nlog")
    if (isTRUE(.tr$forced)) {
      .notes <- c(
        .notes,
        sprintf("mu-referencing forces '%s' to be %s", .tr$name, if (.neg) "negative" else "positive")
      )
    }
    .loose <- switch(
      .tr$type,
      log1p = .tr$lower > -1 || is.finite(.tr$upper),
      nlog = .tr$upper < 0 || is.finite(.tr$lower),
      .tr$lower > 0 || is.finite(.tr$upper)
    )
    .loose <- .loose && !isTRUE(.tr$enforced)
    if (.loose) {
      .notes <- c(.notes, sprintf("bounds of '%s' not enforced when mu-referenced", .tr$name))
    }
  }
  for (.n in unique(.muIovCollapsedNames(.notes))) {
    .minfo(.n)
    warning(.n, call. = FALSE)
  }
  invisible()
}

#' Name collapsed IOV's per-occasion thetas as the user's theta in notes
#'
#' The collapsed expansion (`.saemIovExpandUiCollapsed()`) fits one
#' `rx.<theta>.<level>` theta per occasion, which the rewrite then sees.
#'
#' @param notes character notes
#' @return the notes with each `rx.<theta>.<level>` read as `<theta>`
#' @noRd
.muIovCollapsedNames <- function(notes) {
  .info <- .uiIovEnv$iovCollapsed
  if (is.null(.info)) {
    return(notes)
  }
  for (.t in as.character(.info$pars$theta)) {
    .rx <- gsub(".", "[.]", paste0("rx.", .t, "."), fixed = TRUE)
    .re <- paste0("(?<![[:alnum:]._])", .rx, "(", paste(.info$levels, collapse = "|"), ")(?![[:alnum:]._])")
    notes <- gsub(.re, .t, notes, perl = TRUE)
  }
  notes
}

#' Signs of the candidate mu7 typical values
#'
#' @param iniDf ui iniDf
#' @param thetas candidate thetas
#' @return named list of `.muNatSign()` results (`NULL` for a refused theta)
#' @noRd
.muRewriteSigns <- function(iniDf, thetas) {
  .w <- match(thetas, iniDf$name)
  stats::setNames(
    lapply(.w, function(k) .muNatSign(iniDf$lower[k], iniDf$upper[k], iniDf$est[k])),
    thetas
  )
}

#' Does a method hold a mu-referenced theta inside its bounds?
#'
#' saem's M-step clamps a phi1 intercept; an "unbounded" method ignores bounds.
#' `boundedTransform = FALSE` only turns the transform off, so it is not asked.
#'
#' @param est estimation method
#' @param control estimation control
#' @return logical
#' @noRd
.muEnforcesBounds <- function(est, control) {
  control$boundedTransform <- NULL
  identical(est, "saem") || !.isUnboundedMethod(est, control)
}

#' The rewrites `.uiApplyMuRewrite()` would accept, recording nothing
#'
#' For a mu-referenced method (`.isMuMethod()`, `muRefCovAlg` not `FALSE`, not
#' `fast=TRUE`, which reuses the eta direction for these thetas already).
#'
#' @param ui rxode2 ui
#' @param est estimation method
#' @param data estimation data
#' @param control estimation control
#' @return `NULL` when nothing changes, else list(ui = decompressed user ui, r =
#'   `.muRewriteUi()` result, conv = its unrecorded conversion, ctx = rewrite
#'   context)
#' @noRd
.muRewritePlan <- function(ui, est, data, control) {
  if (!.isMuMethod(est, control) || isFALSE(control$muRefCovAlg) || isTRUE(control$fast)) {
    return(NULL)
  }
  if (!is.data.frame(data)) {
    return(NULL)
  }
  ui <- rxode2::rxUiDecompress(ui)
  # a penalty names the thetas that mu7 renames
  if (length(tryCatch(ui$nlmixr2LikPenalty, error = function(e) NULL)) > 0L) {
    return(NULL)
  }
  .iniDf <- ui$iniDf
  .allThetas <- .iniDf$name[!is.na(.iniDf$ntheta)]
  .free <- .iniDf$name[!is.na(.iniDf$ntheta) & !.iniDf$fix & is.na(.iniDf$err)]
  .free <- .free[!grepl("^rxBoundedTr[.]", .free)]
  .etas <- .iniDf$name[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2]
  if (length(.free) == 0L || length(.etas) == 0L) {
    return(NULL)
  }
  .ctx <- list(
    thetas = .free,
    allThetas = .allThetas,
    etas = .etas,
    datEnv = .mu2CovEnv(ui, data),
    data = data,
    est = stats::setNames(.iniDf$est, .iniDf$name),
    binCovs = Filter(function(cv) .mu5IsBinary(data, cv), ui$allCovs),
    sign7 = .muRewriteSigns(.iniDf, .free),
    rules = list(.muRule5, .muRule6, .muRule7),
    read = .muSeReader(ui),
    # linCmt() reads cl, v, ... without naming them; unknown -> drop nothing
    keep = .muRewriteKeep(ui),
    bounded = .muEnforcesBounds(est, control),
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
  list(ui = ui, r = .r, conv = .conv, ctx = .ctx)
}

#' Pre-processing hook: mu-reference covariate forms rxode2 does not
#'
#' @inheritParams .muRewritePlan
#' @return list with the rewritten ui and data, or `NULL` when nothing changes
#' @noRd
.uiApplyMuRewrite <- function(ui, est, data, control) {
  .p <- .muRewritePlan(ui, est, data, control)
  if (is.null(.p)) {
    return(NULL)
  }
  ui <- .p$ui
  .r <- .p$r
  .conv <- .muRewriteConvert(.r$ui, data, record = TRUE)
  .tr <- .muRewriteTransforms(.r$hits, .r$chains, ui, .conv$ui, .p$ctx)
  # a chain with a transform comes back with it; the others with the mu2 columns
  .trChains <- unlist(lapply(.r$hits, function(h) if (is.null(h$internal)) NULL else h$chain))
  for (.c in setdiff(seq_along(.r$chains), .trChains)) {
    .ch <- .r$chains[[.c]]
    .muRefTrans$cur[[length(.muRefTrans$cur) + 1L]] <- list(
      lineOld = paste(.ch$old, collapse = "\n"),
      lineNew = deparse1(.conv$ui$lstExpr[[.ch$at]])
    )
  }
  .conv$ui$boundedTransforms <- c(ui$boundedTransforms, .tr)
  .tv <- tryCatch(
    .nlmixrTimeVaryingCovariates(.conv$data, .conv$ui, control$rxControl),
    error = function(e) character(0)
  )
  .nlmixrSetMuRefTimeVarying(.conv$ui, .tv)
  .muRewriteNotes(.r$hits, .tr)
  list(ui = .conv$ui, data = .conv$data)
}

#' Put the rewritten lines without a transform back before the fit's tables
#'
#' Read through an intermediate, a rewrite moves the eta onto that line; the
#' tables must report the user's lines.  The bounded transform runs first.
#'
#' @param env fit environment
#' @return nothing
#' @noRd
.postEstimationMuRewrite <- function(env) {
  .lines <- Filter(function(x) !is.null(x$lineNew), .muRefTrans$cur)
  if (length(.lines) == 0L || is.null(env$ui)) {
    return(invisible())
  }
  .ui <- rxode2::rxUiDecompress(env$ui)
  .model0 <- rxode2::as.model(.ui)
  .model <- .model0
  for (.cur in rev(.lines)) {
    .model <- .muLineRestore(.model, .cur$lineNew, .cur$lineOld)
  }
  if (identical(.model, .model0)) {
    return(invisible())
  }
  suppressMessages(rxode2::model(.ui) <- .model)
  assign("ui", .ui, envir = env)
  .mu2FitModelsReset(env)
  .mu2FitDataReset(env)
  invisible()
}

#' Put a rewritten model line back
#'
#' @param model `model({...})` call
#' @param lineNew deparsed rewritten line
#' @param lineOld the deparsed user lines it replaces, newline separated
#' @return model call
#' @noRd
.muLineRestore <- function(model, lineNew, lineOld) {
  .body <- as.list(model[[2]])
  model[[2]] <- as.call(c(.body[1], .muLinesRestore(.body[-1], lineNew, lineOld)))
  model
}

#' Put a rewritten line back in a list of model lines
#'
#' @param lstExpr model lines
#' @param lineNew deparsed rewritten line
#' @param lineOld the deparsed user lines it replaces, newline separated
#' @return model lines
#' @noRd
.muLinesRestore <- function(lstExpr, lineNew, lineOld) {
  .old <- as.list(parse(text = lineOld, keep.source = FALSE))
  unlist(
    lapply(lstExpr, function(e) if (identical(deparse1(e), lineNew)) .old else list(e)),
    recursive = FALSE
  )
}

preProcessHooksAdd(".uiApplyMuRewrite", .uiApplyMuRewrite)
preFinalParTableHooksAdd(".postEstimationMuRewrite", .postEstimationMuRewrite)
