#' Split a log-density into its arguments u and the function of them (forward outer gradient)
#'
#' The log-density `L` of an ll() endpoint is written as `G(u_1, .., u_A)` where each `u_i` is a
#' largest subexpression that reads states, etas or thetas of `act` and not the observation
#' (`data`): the prediction and the scale of a Gaussian endpoint, the rate of a Poisson one, the
#' pieces of a free ll() expression.  Nodes that are functions of one another (`log(r)`, `1/r`
#' and `r`) are merged into the smaller node while that lowers the number of arguments.
#' The outer model then carries `u` and its derivatives and the partials of `G` in `u`, instead of
#' the derivatives of `L` itself.
#' @param pred symengine log-density
#' @param act names of the states and of the direction symbols
#' @param data names of the observation symbols
#' @param maxA most arguments accepted (none by default: the C++ chain rule takes any number)
#' @param preds optional list of symengine predictions, one per endpoint (second level, see
#'   [.foceiLapSplitPreds()]); they become the arguments when every one of them applies
#' @param states state names (needed with `preds`)
#' @param cmts compartment number of each endpoint, for `preds`
#' @return list(nodes, syms, G) or `NULL` when the log-density does not split
#' @noRd
.foceiLapSplit <- function(
  pred,
  act,
  data = c("DV", "CENS", "LIMIT", "cens", "limit"),
  maxA = Inf,
  preds = NULL,
  states = character(0),
  cmts = NULL
) {
  .L <- symengine::S(pred)
  # free_symbols() answers in symengine names
  states <- .foceiSEname(states)
  act <- .foceiSEname(act)
  if (length(preds)) {
    .r <- .foceiLapSplitPreds(.L, preds, states, act, cmts)
    if (!is.null(.r)) {
      return(.r)
    }
  }
  .sy <- function(.e) vapply(symengine::free_symbols(.e), symengine::get_str, "")
  .str <- function(.e) symengine::get_str(.e)
  .active <- function(.e) any(.sy(.e) %in% act)
  .find <- function(.e) {
    .s <- .sy(.e)
    if (!any(.s %in% act)) {
      return(list())
    }
    if (!any(.s %in% data)) {
      return(list(.e))
    }
    unlist(lapply(symengine::get_args(.e), .find), recursive = FALSE)
  }
  .uniq <- function(.l) .l[!duplicated(vapply(.l, .str, ""))]
  .U <- .uniq(.find(.L))
  .size <- function(.l) sum(nchar(vapply(.l, .str, "")))
  repeat {
    .did <- FALSE
    for (.k in seq_along(.U)) {
      .u <- .U[[.k]]
      .ch <- Filter(.active, as.list(symengine::get_args(.u)))
      if (!length(.ch)) {
        next
      }
      .U2 <- .uniq(c(.U[-.k], .ch))
      if (length(.U2) < length(.U) || (length(.U2) == length(.U) && .size(.U2) < .size(.U))) {
        .U <- .U2
        .did <- TRUE
        break
      }
    }
    if (!.did) break
  }
  if (!length(.U) || length(.U) > maxA) {
    return(NULL)
  }
  .G <- .L
  .syms <- paste0("rx_u", seq_along(.U), "_")
  for (.k in order(-nchar(vapply(.U, .str, "")))) {
    .G <- symengine::subs(.G, .U[[.k]], symengine::S(.syms[.k]))
  }
  if (any(.sy(.G) %in% act)) {
    return(NULL)
  }
  .in <- .syms %in% .sy(.G)
  if (!all(.in)) {
    .U <- .U[.in]
    .syms <- .syms[.in]
  }
  list(nodes = .U, syms = .syms, G = .G)
}

#' Second level of the split: the endpoints' predictions are the arguments of G
#'
#' Every endpoint's prediction `f_k` (what the CMT indicator multiplies) must be a single state
#' times a factor free of states, `f_k = a_k * s_k`, and no two endpoints may share a state.  The
#' state is then replaced by `u_k / a_k` in the log-density, so the derivatives of `f_k` through the
#' states are written once and the partials of G are short.  The rule is exact whatever `f_k`
#' stands for; it only needs `G` to read no state, eta or theta of `act` outside `u` (otherwise
#' `NULL` and the caller keeps the plain split).
#' @param L symengine log-density
#' @param preds list of symengine predictions, one per endpoint
#' @param states state names
#' @param act names of the states and of the direction symbols
#' @param cmts compartment (dvid) number of each endpoint, or `NULL`
#' @return list(nodes, syms, G) or `NULL`
#' @noRd
.foceiLapSplitPreds <- function(L, preds, states, act, cmts = NULL) {
  .sy <- function(.e) vapply(symengine::free_symbols(.e), symengine::get_str, "")
  .syms <- paste0("rx_u", seq_along(preds), "_")
  .own <- vapply(preds, function(.f) paste(intersect(.sy(.f), states), collapse = ","), "")
  # endpoints that read the same state are written one at a time, each from its own part of L
  .share <- anyDuplicated(.own) > 0L
  .parts <- if (.share) .foceiLapEndpointParts(L, cmts) else NULL
  if (.share && (is.null(.parts) || length(.parts$g) != length(preds))) {
    return(NULL)
  }
  .G <- if (.share) .parts$g else list(L)
  for (.k in seq_along(preds)) {
    .i <- if (.share) .k else 1L
    .g <- .foceiLapSubPred(.G[[.i]], preds[[.k]], states, .syms[.k], .k, .sy)
    if (is.null(.g)) {
      return(NULL)
    }
    .G[[.i]] <- .g
  }
  .G <- if (.share) .foceiLapSumParts(.parts, .G) else .G[[1L]]
  # a direction symbol G still reads (a residual-error theta) is a trivial argument of its own
  .rest <- intersect(act, .sy(.G))
  if (any(.rest %in% states)) {
    return(NULL)
  }
  .nodes <- preds
  for (.r in .rest) {
    .syms <- c(.syms, paste0("rx_u", length(.syms) + 1L, "_"))
    .nodes <- c(.nodes, list(symengine::S(.r)))
    .G <- symengine::subs(.G, symengine::S(.r), symengine::S(.syms[length(.syms)]))
  }
  if (!.share) {
    .G <- .foceiLapByEndpoint(.G, cmts)
  }
  .in <- .syms %in% .sy(.G)
  list(nodes = .nodes[.in], syms = .syms[.in], G = .G)
}

#' Replace the state of one endpoint's prediction in a log-density by the argument `u`
#'
#' `f = a * s` for a state `s` and a factor `a` free of states; `s` becomes `u / a` in `G` (see
#' [.foceiLapSplitPreds()]).
#' @param G symengine log-density (or its part for the endpoint)
#' @param f symengine prediction of the endpoint
#' @param states state names
#' @param sym name of the argument
#' @param k endpoint number (names the hidden factors)
#' @param sy function giving the symbol names of an expression
#' @return `G` with `s` replaced, or `NULL` when the endpoint does not have this form
#' @noRd
.foceiLapSubPred <- function(G, f, states, sym, k, sy) {
  .s <- intersect(sy(f), states)
  if (length(.s) != 1L) {
    return(NULL)
  }
  .a <- symengine::D(f, .foceiSEsym(.s))
  if (any(sy(.a) %in% states) || identical(symengine::get_str(.a), "0")) {
    return(NULL)
  }
  if (!identical(symengine::get_str(symengine::expand(f - .a * .foceiSEsym(.s))), "0")) {
    return(NULL)
  }
  # the factors of a are hidden behind symbols while s is replaced, so that a * (u / a)
  # cancels exactly (symengine does not merge exp(x) * exp(-x) when the exponents are sums)
  .fa <- if (symengine::get_type(.a) == "Mul") as.list(symengine::get_args(.a)) else list(.a)
  .fa <- Filter(function(.x) length(sy(.x)) > 0L, .fa)
  .hid <- paste0("rx_hid", k, "_", seq_along(.fa), "_")
  for (.i in seq_along(.fa)) {
    G <- symengine::subs(G, .fa[[.i]], symengine::S(.hid[.i]))
  }
  if (length(.fa) && !.foceiLapScaleInv(G, .s, .hid)) {
    return(NULL)
  }
  .ah <- .a
  for (.i in seq_along(.fa)) {
    .ah <- symengine::subs(.ah, .fa[[.i]], symengine::S(.hid[.i]))
  }
  G <- symengine::subs(G, .foceiSEsym(.s), symengine::S(sym) / .ah)
  for (.i in seq_along(.fa)) {
    G <- symengine::subs(G, symengine::S(.hid[.i]), .fa[[.i]])
  }
  G
}

#' The distinct `rxEq(...)` indicator terms of a log-density
#' @param G symengine expression
#' @return list of symengine expressions
#' @noRd
.foceiLapIndicators <- function(G) {
  .walk <- function(.e) {
    .t <- symengine::get_type(.e)
    if (.t == "FunctionSymbol" && startsWith(symengine::get_str(.e), "rxEq(")) {
      return(list(.e))
    }
    if (.t %in% c("Symbol", "Integer", "RealDouble", "Rational", "Constant")) {
      return(list())
    }
    unlist(lapply(symengine::get_args(.e), .walk), recursive = FALSE)
  }
  .eq <- .walk(G)
  .eq[!duplicated(vapply(.eq, symengine::get_str, ""))]
}

# rxode2's comparisons as symengine writes them (e.g. the residual zero guard, #1625), for
# evaluating a log-density at numbers
.foceiLapEvalEnv <- list(
  pi = pi,
  M_PI = pi,
  rxEq = function(a, b) as.numeric(a == b),
  rxNeq = function(a, b) as.numeric(a != b),
  rxLt = function(a, b) as.numeric(a < b),
  rxLeq = function(a, b) as.numeric(a <= b),
  rxGt = function(a, b) as.numeric(a > b),
  rxGeq = function(a, b) as.numeric(a >= b),
  rxAnd = function(a, b) as.numeric(a != 0 && b != 0),
  rxOr = function(a, b) as.numeric(a != 0 || b != 0),
  rxNot = function(a) as.numeric(a == 0)
)
# the scale check's ifelse() also carries the untaken branch (weighted), so neither branch escapes it
.foceiLapProbeEnv <- c(
  .foceiLapEvalEnv,
  list(ifelse = function(test, yes, no) {
    if (test != 0) yes + 1e-3 * no else no + 1e-3 * yes
  })
)

#' Are `G`'s comparisons and steps (other than the `rxEq(CMT, c)` indicators) unchanged by `s -> s/t`, `hid -> hid*t`?
#'
#' A two-point probe cannot see a comparison on the bare state whose threshold it does not cross, so
#' the comparisons are checked symbolically.
#' @inheritParams .foceiLapScaleInv
#' @return logical
#' @noRd
.foceiLapCmpInv <- function(G, s, hid) {
  .ops <- paste0(c("rxEq", "rxNeq", "rxLt", "rxLeq", "rxGt", "rxGeq", "round", "trunc"), "(")
  .num <- c("Integer", "RealDouble", "Rational")
  # rxEq(CMT, <number>): an endpoint indicator, set to 0 / 1 by the probe
  .isInd <- function(.e) {
    .a <- symengine::get_args(.e)
    length(.a) == 2L && identical(symengine::get_str(.a[[1]]), "CMT") && symengine::get_type(.a[[2]]) %in% .num
  }
  .walk <- function(.e) {
    .t <- symengine::get_type(.e)
    if (.t %in% c("Symbol", "Constant", .num)) {
      return(list())
    }
    .str <- symengine::get_str(.e)
    .step <- .t %in% c("Floor", "Ceiling", "Sign", "Max", "Min")
    .cmp <- .t == "FunctionSymbol" && any(startsWith(.str, .ops)) && !(startsWith(.str, "rxEq(") && .isInd(.e))
    if (.step || .cmp) {
      return(list(.e))
    }
    unlist(lapply(symengine::get_args(.e), .walk), recursive = FALSE)
  }
  .t <- symengine::S("rx_tscale_")
  for (.c in .walk(G)) {
    for (.a in as.list(symengine::get_args(.c))) {
      for (.h in hid) {
        .b <- symengine::subs(.a, symengine::S(s), symengine::S(s) / .t)
        .b <- symengine::subs(.b, symengine::S(.h), symengine::S(.h) * .t)
        if (!identical(symengine::get_str(symengine::expand(.b - .a)), "0")) {
          return(FALSE)
        }
      }
    }
  }
  TRUE
}

#' Does `G` read the state `s` only through the product `s * prod(hid)`?
#'
#' The second level replaces `s` by `u / a`.  That is only safe when every `a` that `G` reads comes with `s`
#' (the factors of `a` hidden behind the symbols `hid`): otherwise the lines divide by `a`, which is `NA` for a
#' subject or a row where `a` is 0 (a covariate switch, an if/else).  `G(s / t, hid * t)` must equal `G(s, hid)`,
#' checked at fixed numbers on the rows of every endpoint.
#' @param G symengine log-density with the factors of `a` hidden
#' @param s state name
#' @param hid names of the hidden factors
#' @return `TRUE` when the invariance holds for every factor, `FALSE` otherwise (also when it cannot be evaluated)
#' @noRd
.foceiLapScaleInv <- function(G, s, hid) {
  .ev <- function(.e, .v) {
    for (.n in names(.v)) {
      .e <- symengine::subs(.e, symengine::Symbol(.n), symengine::S(.v[[.n]]))
    }
    # a negative base to a real power leaves a rounding-size imaginary part (evalf then refuses)
    .t <- tryCatch(symengine::get_str(symengine::evalf(.e)), error = function(.x) {
      gsub(" [+-] *[0-9.e+-]+\\*im", "", symengine::get_str(symengine::expand(.e)))
    })
    tryCatch(
      suppressWarnings(as.numeric(eval(parse(text = .t), .foceiLapProbeEnv, baseenv()))),
      error = function(.x) NA_real_
    )
  }
  if (!.foceiLapCmpInv(G, s, hid)) {
    return(FALSE)
  }
  .eq <- .foceiLapIndicators(G)
  .cm <- suppressWarnings(as.numeric(vapply(.eq, function(.e) symengine::get_str(symengine::get_args(.e)[[2L]]), "")))
  .rows <- if (length(.eq)) unique(.cm) else NA_real_
  .sy <- vapply(symengine::free_symbols(G), symengine::get_str, "")
  for (.pt in 1:2) {
    .v <- as.list(0.55 + 0.9 * ((seq_along(.sy) * 0.6180339887 * .pt) %% 1))
    names(.v) <- .sy
    for (.r in .rows) {
      .g <- G
      for (.i in seq_along(.eq)) {
        .g <- symengine::subs(.g, .eq[[.i]], symengine::S(as.numeric(isTRUE(.cm[.i] == .r))))
      }
      .e0 <- .ev(.g, .v)
      for (.h in hid) {
        .g1 <- symengine::subs(.g, .foceiSEsym(s), .foceiSEsym(s) / symengine::S(1.7))
        .g1 <- symengine::subs(.g1, symengine::S(.h), symengine::S(.h) * symengine::S(1.7))
        .e1 <- .ev(.g1, .v)
        if (is.na(.e0) || is.na(.e1) || abs(.e1 - .e0) > 1e-8 * (1 + abs(.e0))) {
          return(FALSE)
        }
      }
    }
  }
  TRUE
}

#' Write the log-density as a sum over the endpoints, each with only its own arguments
#'
#' `G` selects its endpoint with `rxEq(CMT, c)` indicators inside blended expressions.  With
#' the endpoints' compartments `cmts`, `G_k` is `G` with the indicator of endpoint `k` set to 1 and
#' the others to 0, and the result is `sum_k rxEq(CMT, c_k) * G_k`: the same value on the rows of
#' the endpoints, and the partials of every `G_k` involve one endpoint's arguments only.
#' @param G symengine log-density in the arguments
#' @param cmts compartment number of each endpoint
#' @return `G`, or its sum form when every endpoint has its own indicator in `G` and every indicator is one
#'   of `cmts`
#' @noRd
.foceiLapByEndpoint <- function(G, cmts) {
  .p <- .foceiLapEndpointParts(G, cmts)
  if (is.null(.p)) {
    return(G)
  }
  .foceiLapSumParts(.p, .p$g)
}

#' The parts `G_k` of a log-density, one per endpoint (see [.foceiLapByEndpoint()])
#' @param G symengine log-density
#' @param cmts compartment number of each endpoint
#' @return list(eq, g): the indicator and the part of each endpoint (in the order of `cmts`), or `NULL`
#' @noRd
.foceiLapEndpointParts <- function(G, cmts) {
  if (length(cmts) < 1L) {
    return(NULL)
  }
  .eq <- .foceiLapIndicators(G)
  if (!length(.eq)) {
    return(NULL)
  }
  .num <- vapply(.eq, function(.e) suppressWarnings(as.numeric(symengine::get_str(symengine::get_args(.e)[[2L]]))), 0)
  .cmtArg <- vapply(.eq, function(.e) symengine::get_str(symengine::get_args(.e)[[1L]]), "")
  # every endpoint needs an indicator of its own (one without would be added on the rows of the others),
  # and every indicator must read CMT and name one of the endpoints
  if (
    anyNA(.num) ||
      !all(.cmtArg == "CMT") ||
      !all(.num %in% cmts) ||
      !all(cmts %in% .num) ||
      anyDuplicated(cmts) ||
      anyDuplicated(.num)
  ) {
    return(NULL)
  }
  .g <- lapply(seq_along(cmts), function(.k) {
    .x <- G
    for (.i in seq_along(.eq)) {
      .x <- symengine::subs(.x, .eq[[.i]], symengine::S(as.numeric(.num[.i] == cmts[.k])))
    }
    .x
  })
  list(eq = lapply(cmts, function(.c) .eq[[which(.num == .c)]]), g = .g)
}

#' `sum_k rxEq(CMT, c_k) * G_k` from the parts of [.foceiLapEndpointParts()]
#' @param parts result of [.foceiLapEndpointParts()]
#' @param g the (changed) part of each endpoint
#' @return symengine expression
#' @noRd
.foceiLapSumParts <- function(parts, g) {
  .sum <- symengine::S(0)
  for (.k in seq_along(g)) {
    .sum <- .sum + parts$eq[[.k]] * g[[.k]]
  }
  .sum
}

#' The endpoints' predictions as symengine expressions (one per endpoint of the model)
#'
#' Read from the endpoint list of the model (`ui$predDfFocei`, variable `var` of each row) in the
#' symengine environment `s`.  Empty (no second level) unless every endpoint is untransformed.
#' @param ui model UI
#' @param s symengine environment of the model
#' @return list of symengine expressions, or `NULL`
#' @noRd
.foceiEndpointPreds <- function(ui, s) {
  tryCatch(
    {
      .d <- ui$predDfFocei
      if (!nrow(.d) || any(as.character(.d$transform) != "untransformed")) {
        return(NULL)
      }
      .p <- lapply(as.character(.d$var), function(.v) symengine::S(get(.foceiSEname(.v), envir = s)))
      if (any(vapply(.p, function(.x) !inherits(.x, "Basic"), logical(1)))) NULL else .p
    },
    error = function(e) NULL
  )
}

#' The compartment numbers of the endpoints (`ui$predDfFocei$cmt`), or `NULL`
#' @param ui model UI
#' @return numeric vector
#' @noRd
.foceiEndpointCmts <- function(ui) {
  tryCatch(
    {
      .c <- suppressWarnings(as.numeric(as.character(ui$predDfFocei$cmt)))
      if (anyNA(.c)) NULL else .c
    },
    error = function(e) NULL
  )
}

# The innermost ifelse() of a symengine expression (none of its arguments holds another), or NULL
.foceiPwInner <- function(e) {
  .s <- symengine::get_str(e)
  if (!grepl("ifelse(", .s, fixed = TRUE)) {
    return(NULL)
  }
  if (
    symengine::get_type(e) == "FunctionSymbol" &&
      startsWith(.s, "ifelse(") &&
      length(gregexpr("ifelse(", .s, fixed = TRUE)[[1L]]) == 1L
  ) {
    return(e)
  }
  for (.a in as.list(symengine::get_args(e))) {
    .r <- .foceiPwInner(.a)
    if (!is.null(.r)) {
      return(.r)
    }
  }
  NULL
}

# The value of an ifelse() condition already taken on this branch, or of a constant one; NA otherwise
.foceiPwCond <- function(cond, known) {
  .k <- symengine::get_str(cond)
  if (!is.null(known[[.k]])) {
    return(known[[.k]])
  }
  if (!length(symengine::free_symbols(cond))) {
    .v <- tryCatch(
      suppressWarnings(as.numeric(eval(parse(text = rxode2::rxFromSE(cond)), baseenv()))),
      error = function(e) NA_real_
    )
    if (length(.v) == 1L && !is.na(.v)) {
      return(.v != 0)
    }
  }
  NA
}

#' An expression with ifelse() as a tree of ifelse()-free pieces
#'
#' A condition is a step function (locally constant), so a derivative of `ifelse(c, a, b)` is
#' `ifelse(c, a', b')`: the pieces are differentiated alone and the conditions put back in text
#' ([.foceiPwText()]).  symengine instead keeps `Subs(Derivative(ifelse(...)))` tuples that
#' rxode2 converts with a slow R walker.
#' @param e symengine expression
#' @param known conditions already taken on this branch, by text
#' @return list(e) for a piece, or list(cond, t, f)
#' @noRd
.foceiPwTree <- function(e, known = list(), budget = new.env()) {
  if (is.null(budget$n)) {
    budget$n <- 0L
  }
  .f <- .foceiPwInner(e)
  if (is.null(.f)) {
    budget$n <- budget$n + 1L
    if (budget$n > .foceiPwMaxPieces) {
      stop("too many ifelse() pieces", call. = FALSE)
    }
    return(list(e = e))
  }
  .a <- symengine::get_args(.f)
  .br <- function(.v) {
    known[[symengine::get_str(.a[[1L]])]] <- .v
    .foceiPwTree(symengine::subs(e, .f, .a[[if (.v) 2L else 3L]]), known, budget)
  }
  .c <- .foceiPwCond(.a[[1L]], known)
  if (!is.na(.c)) {
    return(.br(.c))
  }
  list(cond = .a[[1L]], t = .br(TRUE), f = .br(FALSE))
}

# independent ifelse() in one term multiply the pieces: past this many the term stays whole
.foceiPwMaxPieces <- 64L

#' A symengine expression as a sum of piece trees: one per term that holds an ifelse(), the rest as one
#' @param e symengine expression
#' @return list of trees (see [.foceiPwTree()])
#' @noRd
.foceiPw <- function(e) {
  e <- symengine::S(e)
  if (!grepl("ifelse(", symengine::get_str(e), fixed = TRUE)) {
    return(list(list(e = e)))
  }
  .t <- if (symengine::get_type(e) == "Add") as.list(symengine::get_args(e)) else list(e)
  .if <- vapply(.t, function(.x) grepl("ifelse(", symengine::get_str(.x), fixed = TRUE), logical(1))
  .r <- lapply(.t[.if], function(.x) tryCatch(.foceiPwTree(.x), error = function(e) list(e = .x)))
  if (any(!.if)) {
    .r <- c(list(list(e = Reduce(`+`, .t[!.if]))), .r)
  }
  .r
}

# `fn` applied to every piece of a sum of piece trees
.foceiPwMap <- function(pw, fn) {
  .m <- function(.tr) {
    if (is.null(.tr$cond)) list(e = fn(.tr$e)) else list(cond = .tr$cond, t = .m(.tr$t), f = .m(.tr$f))
  }
  lapply(pw, .m)
}

# rx text of a sum of piece trees
.foceiPwText <- function(pw, toRx) {
  .tx <- function(.tr) {
    if (is.null(.tr$cond)) {
      return(toRx(.tr$e))
    }
    .t <- .tx(.tr$t)
    .f <- .tx(.tr$f)
    if (identical(.t, .f)) .t else paste0("ifelse(", toRx(.tr$cond), ", ", .t, ", ", .f, ")")
  }
  .t <- vapply(pw, .tx, character(1))
  .t <- .t[.t != "0"]
  if (!length(.t)) {
    return("0")
  }
  if (length(.t) == 1L) .t else paste0("(", .t, ")", collapse = "+")
}

#' rx text of `fn(e)`, differentiated piece by piece when `e` holds an ifelse()
#' @param pw `e` as pieces, [.foceiPw()]
#' @param fn function of a symengine expression (a derivative)
#' @param toRx symengine to text
#' @noRd
.foceiPwApply <- function(pw, fn, toRx) {
  .foceiPwText(.foceiPwMap(pw, fn), toRx)
}

#' Partials of `G` in its arguments to order `order`, as rx text
#'
#' The partials of a log-density with a guarded error model repeat the same large factors; each one written out
#' by `toRx()` is thousands of characters.  With `rxode2::.rxSeShare()` they are written once on one shared graph,
#' the common sub-expressions as temporaries (`rx_expr_L<k>__`) that the caller puts before the lines
#' (`attr(, "defs")`); without it every partial is written out on its own.
#' @param sp result of [.foceiLapSplit()]
#' @param order 2 or 3
#' @param toRx symengine to text
#' @param moving optional logical vector, one per argument: `TRUE` when the argument moves along an eta.  The chain
#'   rule `foceiLapChain` reads a second partial only with at least one moving index and a third partial only with at
#'   least two (its A2 and A3 pair an eta with the other direction); the rest are not written.  `NULL` writes all.
#' @param share `FALSE` writes every partial out with `toRx()` (`foceiControl(outerShare = FALSE)`)
#' @return named character vector of lines, with the output names
#'   (`rx_Lp1_i_`, `rx_Lp2_i_j_`, `rx_Lp3_i_j_k_`; the trailing `_` keeps a
#'   constant an output column), and `attr(, "defs")`, the shared temporaries' lines (empty without sharing)
#' @noRd
.foceiLapPartials <- function(sp, order, toRx, moving = NULL, share = TRUE) {
  .n <- length(sp$syms)
  # an ifelse() guard in G (a residual-error floor) is differentiated piece by piece
  .D <- function(.e, .i) .foceiPwMap(.e, function(.x) symengine::D(.x, symengine::S(sp$syms[.i])))
  .G <- .foceiPw(sp$G)
  .pw <- list()
  for (.i in seq_len(.n)) {
    .d1 <- .D(.G, .i)
    .pw[[paste0("rx_Lp1_", .i, "_")]] <- .d1
    for (.j in .i:.n) {
      .d2 <- .D(.d1, .j)
      if (is.null(moving) || moving[.i] || moving[.j]) {
        .pw[[paste0("rx_Lp2_", .i, "_", .j, "_")]] <- .d2
      }
      if (order >= 3L) {
        for (.k in .j:.n) {
          if (is.null(moving) || sum(moving[c(.i, .j, .k)]) >= 2L) {
            .pw[[paste0("rx_Lp3_", .i, "_", .j, "_", .k, "_")]] <- .D(.d2, .k)
          }
        }
      }
    }
  }
  .out <- character(0)
  .defs <- character(0)
  if (share && .rxHasSeShare() && length(.pw)) {
    # every piece and condition on one shared graph; the texts are then assembled per partial
    .leaves <- function(.tr) {
      if (is.null(.tr$cond)) {
        return(list(.tr$e))
      }
      c(list(.tr$cond), .leaves(.tr$t), .leaves(.tr$f))
    }
    .lv <- list()
    for (.p in .pw) {
      for (.tr in .p) {
        .lv <- c(.lv, .leaves(.tr))
      }
    }
    .lv <- .lv[!duplicated(vapply(.lv, symengine::get_str, character(1)))]
    .sh <- get(".rxSeShare", envir = asNamespace("rxode2"))(unname(.lv), "rx_expr_L")
    .txt <- stats::setNames(.sh$text, vapply(.lv, symengine::get_str, character(1)))
    .defs <- .sh$defs
    .toShared <- function(.e) .txt[[symengine::get_str(.e)]]
    for (.nm in names(.pw)) {
      .t <- .foceiPwText(.pw[[.nm]], .toShared)
      if (!identical(.t, "0")) {
        .out[[.nm]] <- .t
      }
    }
  } else {
    for (.nm in names(.pw)) {
      .t <- .foceiPwText(.pw[[.nm]], toRx)
      if (!identical(.t, "0")) {
        .out[[.nm]] <- .t
      }
    }
  }
  attr(.out, "defs") <- .defs
  .out
}

.foceiLapPerms3 <- list(c(1L, 2L, 3L), c(1L, 3L, 2L), c(2L, 1L, 3L), c(2L, 3L, 1L), c(3L, 1L, 2L), c(3L, 2L, 1L))

#' The lhs column names of the chain rule: `A` slots of the partials and the u derivatives
#'
#' Index tables for the C++ chain rule `foceiLapChain`: every entry is the name of the output
#' column, or `""` for a derivative that is zero.  `L1[i]`, `L2[i, j]`, `L3[i, j, k]` are the
#' partials of G (symmetric, filled in every permutation); `U1[i, d]`, `U2[i, a, b]`,
#' `U3[i, a, b, c]` the derivatives of u_i along the directions `dirs` (U3 only for the two first
#' directions among the `neta` etas).
#' @noRd
.foceiLapCols <- function(nA, dirs, neta, P2, P3, have, lp, triv) {
  .nd <- length(dirs)
  .ix <- function(.nm) match(.nm, dirs)
  .L1 <- rep("", nA)
  .L2 <- rep("", nA * nA)
  .L3 <- if (!is.null(P3)) rep("", nA^3) else character(0)
  for (.i in seq_len(nA)) {
    .nm <- paste0("rx_Lp1_", .i, "_")
    if (.nm %in% lp) {
      .L1[.i] <- .nm
    }
    for (.j in .i:nA) {
      .nm <- paste0("rx_Lp2_", .i, "_", .j, "_")
      if (.nm %in% lp) {
        .L2[c((.i - 1L) * nA + .j, (.j - 1L) * nA + .i)] <- .nm
      }
      if (!is.null(P3)) {
        for (.k in .j:nA) {
          .nm <- paste0("rx_Lp3_", .i, "_", .j, "_", .k, "_")
          if (.nm %in% lp) {
            for (.p in .foceiLapPerms3) {
              .t <- c(.i, .j, .k)[.p]
              .L3[((.t[1L] - 1L) * nA + .t[2L] - 1L) * nA + .t[3L]] <- .nm
            }
          }
        }
      }
    }
  }
  .U1 <- rep("", nA * .nd)
  .U2 <- rep("", nA * .nd * .nd)
  .U3 <- if (!is.null(P3)) rep("", nA * neta * neta * .nd) else character(0)
  for (.i in seq_len(nA)) {
    for (.d in dirs) {
      .nm <- paste0("rx_u", .i, "f1_", .d)
      if (.nm %in% have) .U1[(.i - 1L) * .nd + .ix(.d)] <- .nm
    }
    if (!triv[.i]) {
      for (.r in seq_len(nrow(P2))) {
        .nm <- paste0("rx_u", .i, "f2_", P2$i[.r], "_", P2$j[.r])
        .a <- .ix(P2$i[.r])
        .b <- .ix(P2$j[.r])
        if (!(.nm %in% have)) {
          next
        }
        .U2[((.i - 1L) * .nd + .a - 1L) * .nd + .b] <- .nm
        .U2[((.i - 1L) * .nd + .b - 1L) * .nd + .a] <- .nm
      }
      for (.r in seq_len(if (is.null(P3)) 0L else nrow(P3))) {
        .nm <- paste0("rx_u", .i, "f3_", P3$i[.r], "_", P3$j[.r], "_", P3$k[.r])
        if (!(.nm %in% have)) {
          next
        }
        .t <- c(.ix(P3$i[.r]), .ix(P3$j[.r]), .ix(P3$k[.r]))
        for (.p in list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))) {
          .a <- .t[.p[1L]]
          .b <- .t[.p[2L]]
          .c <- .t[.p[3L]]
          if (.a <= neta && .b <= neta) {
            .U3[(((.i - 1L) * neta + .a - 1L) * neta + .b - 1L) * .nd + .c] <- .nm
          }
        }
      }
    }
  }
  list(nA = nA, L1 = .L1, L2 = .L2, L3 = .L3, U1 = .U1, U2 = .U2, U3 = .U3, neta = as.integer(neta))
}

#' Lines of the inner Hessian's `d2(log-density)/d(eta_i)d(eta_j)` by the chain rule over `u`
#'
#' The expanded second derivative of a log-density through the states is thousands of characters
#' per entry; with `L = G(u)` it is `sum_k G_k u_k,ij + sum_kl G_kl u_k,i u_l,j`, where the
#' derivatives of `u` and the partials of `G` are short.  Every helper line is a suppressed
#' temporary (`~`); the `rx__d2pred_i_j__` outputs come last, in the order of the plain build.
#' @param pred symengine log-density
#' @param st state names
#' @param etaVars eta symbols
#' @param g1 function(expr, dir) first derivative through the states
#' @param g2 function(expr, dir, dir) second derivative through the states
#' @param toRx symengine to text
#' @return character vector of lines, or `NULL` when the log-density does not split
#' @noRd
.foceiHdEta2Chain <- function(pred, st, etaVars, g1, g2, toRx) {
  .sp <- .foceiLapSplit(pred, c(st, etaVars))
  if (is.null(.sp)) {
    return(NULL)
  }
  .na <- length(.sp$syms)
  if (.na == 1L && identical(symengine::get_str(.sp$G), .sp$syms)) {
    return(NULL)
  }
  .ne <- length(etaVars)
  .lp <- .foceiLapPartials(.sp, 2L, toRx)
  .l1 <- paste0("rxh_u", seq_len(.na), "f1_")
  .l2 <- paste0("rxh_u", seq_len(.na), "f2_")
  .lines <- c(
    paste0(.sp$syms, " ~ ", vapply(.sp$nodes, toRx, "")),
    attr(.lp, "defs"),
    paste0(sub("^rx_", "rxh_", names(.lp)), " ~ ", .lp)
  )
  .pw <- lapply(.sp$nodes, .foceiPw)
  .d1 <- matrix("0", .na, .ne)
  .d2 <- array("0", c(.na, .ne, .ne))
  for (.k in seq_len(.na)) {
    for (.a in seq_len(.ne)) {
      .d1[.k, .a] <- .foceiPwApply(.pw[[.k]], function(.e) g1(.e, etaVars[.a]), toRx)
      for (.b in .a:.ne) {
        .d2[.k, .a, .b] <- .d2[.k, .b, .a] <- .foceiPwApply(
          .pw[[.k]],
          function(.e) g2(.e, etaVars[.a], etaVars[.b]),
          toRx
        )
      }
    }
  }
  .nm1 <- function(.k, .a) paste0(.l1[.k], .a, "_")
  .nm2 <- function(.k, .a, .b) paste0(.l2[.k], min(.a, .b), "_", max(.a, .b), "_")
  .def <- function(.nm, .e) if (length(.nm)) paste0(.nm, " ~ ", .e) else character(0)
  .lines <- c(
    .lines,
    unlist(lapply(seq_len(.na), function(.k) {
      .z <- which(.d1[.k, ] != "0")
      c(
        .def(.nm1(.k, .z)[seq_along(.z)], .d1[.k, .z]),
        unlist(lapply(seq_len(.ne), function(.a) {
          .y <- which(.d2[.k, .a, ] != "0" & seq_len(.ne) >= .a)
          .def(vapply(.y, function(.b) .nm2(.k, .a, .b), ""), .d2[.k, .a, .y])
        }))
      )
    }))
  )
  .have <- sub(" ~.*$", "", .lines)
  for (.j in seq_len(.ne)) {
    for (.i in seq_len(.j)) {
      .t <- character(0)
      for (.k in seq_len(.na)) {
        .a <- paste0("rxh_Lp1_", .k, "_")
        if (.a %in% .have && .d2[.k, .i, .j] != "0") {
          .t <- c(.t, paste0(.a, "*", .nm2(.k, .i, .j)))
        }
        for (.l in .k:.na) {
          .p <- paste0("rxh_Lp2_", .k, "_", .l, "_")
          .x <- c(
            if (.d1[.k, .i] != "0" && .d1[.l, .j] != "0") paste0(.nm1(.k, .i), "*", .nm1(.l, .j)),
            if (.l != .k && .d1[.l, .i] != "0" && .d1[.k, .j] != "0") paste0(.nm1(.l, .i), "*", .nm1(.k, .j))
          )
          if ((.p %in% .have) && length(.x)) {
            .t <- c(.t, paste0(.p, "*(", paste(.x, collapse = "+"), ")"))
          }
        }
      }
      .lines <- c(.lines, paste0("rx__d2pred_", .i, "_", .j, "__=", if (length(.t)) paste(.t, collapse = "+") else "0"))
    }
  }
  .lines
}
