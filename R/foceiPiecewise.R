# Derivatives of an expression with ifelse() guards: as a tree of ifelse()-free pieces, or with
# the ifelse() nodes hoisted, so no Subs(Derivative(ifelse(...))) reaches rxode2's slow translator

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

# independent ifelse() in one term double the pieces and the text; the hoisted text
# ([.foceiPwHoist()]) grows polynomially and is measured shorter from about 64 pieces on.  The tree
# stays the default below that: it differentiates each branch's value, so a branch at a singular
# point of an outer function (sqrt(0)) gives 0, where the hoisted chain rule gives 0/0
.foceiPwMaxPieces <- 64L

#' A term with ifelse() nodes hoisted into opaque functions of their free symbols
#'
#' symengine differentiates `rx_pwh<k>_(x, y)` to `Derivative(rx_pwh<k>_(x, y), x)` without the
#' `Subs()` tuples an inline ifelse() gives, and [.foceiPwHoistText()] writes each derivative back
#' as `ifelse(c, da, db)`.  Unlike the piece tree the text does not double with every condition.
#' @param e symengine expression
#' @return list(h, defs): `h` the term in the hoisted functions, `defs` their nodes by name
#' @noRd
.foceiPwHoist <- function(e) {
  .defs <- list()
  while (!is.null(.f <- .foceiPwInner(e))) {
    .nm <- paste0("rx_pwh", length(.defs) + 1L, "_")
    .a <- as.list(symengine::get_args(.f))
    .fs <- as.list(symengine::free_symbols(.f))
    .h <- if (length(.fs)) symengine::FunctionSymbol(.nm, .fs) else symengine::S(.nm)
    .defs[[.nm]] <- list(cond = .a[[1L]], t = .a[[2L]], f = .a[[3L]])
    e <- symengine::subs(e, .f, .h)
  }
  list(h = e, defs = .defs)
}

# the hoisted functions (and their derivatives) in a symengine expression, by text
.foceiPwHoistNodes <- function(e, defs, acc = list()) {
  .ty <- symengine::get_type(e)
  .a <- as.list(symengine::get_args(e))
  if (.ty %in% c("FunctionSymbol", "Symbol") && symengine::get_str(e) %in% names(defs)) {
    acc[[symengine::get_str(e)]] <- list(nm = symengine::get_str(e), v = character(0), e = e)
    return(acc)
  }
  if (.ty == "FunctionSymbol" && symengine::get_name(e) %in% names(defs)) {
    acc[[symengine::get_str(e)]] <- list(nm = symengine::get_name(e), v = character(0), e = e)
    return(acc)
  }
  if (.ty == "Derivative" && symengine::get_name(.a[[1L]]) %in% names(defs)) {
    acc[[symengine::get_str(e)]] <- list(
      nm = symengine::get_name(.a[[1L]]),
      v = vapply(.a[-1L], symengine::get_str, character(1)),
      e = e
    )
    return(acc)
  }
  for (.x in .a) {
    acc <- .foceiPwHoistNodes(.x, defs, acc)
  }
  acc
}

#' rx text of an expression in hoisted functions, each written back as ifelse()
#' @param e symengine expression
#' @param defs hoisted nodes, [.foceiPwHoist()]
#' @param toRx symengine to text
#' @noRd
.foceiPwHoistText <- function(e, defs, toRx) {
  .n <- .foceiPwHoistNodes(e, defs)
  if (!length(.n)) {
    return(toRx(e))
  }
  # longest text first: a derivative holds its function's text
  .n <- .n[order(-nchar(names(.n)))]
  .ph <- paste0("rx_pwp", seq_along(.n), "_")
  for (.i in seq_along(.n)) {
    e <- symengine::subs(e, .n[[.i]]$e, symengine::S(.ph[.i]))
  }
  .txt <- toRx(e)
  for (.i in seq_along(.n)) {
    .d <- defs[[.n[[.i]]$nm]]
    .D <- function(.x) Reduce(function(.y, .v) symengine::D(.y, symengine::S(.v)), .n[[.i]]$v, .x)
    .t <- .foceiPwHoistText(.D(.d$t), defs, toRx)
    .f <- .foceiPwHoistText(.D(.d$f), defs, toRx)
    .r <- if (identical(.t, .f)) {
      .t
    } else {
      paste0("ifelse(", .foceiPwHoistText(.d$cond, defs, toRx), ", ", .t, ", ", .f, ")")
    }
    .txt <- gsub(paste0("(?<![A-Za-z0-9_.])", .ph[.i], "(?![A-Za-z0-9_.])"), paste0("(", .r, ")"), .txt, perl = TRUE)
  }
  .txt
}

#' A symengine expression as a sum of piece trees: one per term that holds an ifelse(), the rest as one
#' @param e symengine expression
#' @return list of trees (see [.foceiPwTree()]), or hoisted terms (see [.foceiPwHoist()])
#' @noRd
.foceiPw <- function(e) {
  e <- symengine::S(e)
  if (!grepl("ifelse(", symengine::get_str(e), fixed = TRUE)) {
    return(list(list(e = e)))
  }
  .t <- if (symengine::get_type(e) == "Add") as.list(symengine::get_args(e)) else list(e)
  .if <- vapply(.t, function(.x) grepl("ifelse(", symengine::get_str(.x), fixed = TRUE), logical(1))
  .r <- lapply(.t[.if], function(.x) {
    tryCatch(.foceiPwTree(.x), error = function(e) {
      # the hoisted names must not be the model's own
      if (grepl("rx_pw[hp]", symengine::get_str(.x))) list(e = .x) else .foceiPwHoist(.x)
    })
  })
  if (any(!.if)) {
    .r <- c(list(list(e = Reduce(`+`, .t[!.if]))), .r)
  }
  .r
}

# `fn` applied to every piece of a sum of piece trees
.foceiPwMap <- function(pw, fn) {
  .m <- function(.tr) {
    if (!is.null(.tr$defs)) {
      return(list(h = fn(.tr$h), defs = .tr$defs))
    }
    if (is.null(.tr$cond)) list(e = fn(.tr$e)) else list(cond = .tr$cond, t = .m(.tr$t), f = .m(.tr$f))
  }
  lapply(pw, .m)
}

# rx text of a sum of piece trees
.foceiPwText <- function(pw, toRx) {
  .tx <- function(.tr) {
    if (!is.null(.tr$defs)) {
      return(.foceiPwHoistText(.tr$h, .tr$defs, toRx))
    }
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
