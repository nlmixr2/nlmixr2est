# Operation list for the jet evaluator (src/foceiJet.h; design: LAPLACE-COST.md, sections 1 and 6, step 2).
# Nothing in the estimation calls this yet.

# Codes of src/foceiJet.h (enum JetOp), in the same order: the operations, the same on plain operands (derivative
# lanes all zero, only the value is computed), and the arithmetic with one plain operand
.foceiJetBase <- c(
  "add",
  "sub",
  "mul",
  "div",
  "neg",
  "powi",
  "powr",
  "exp",
  "log",
  "sqrt",
  "abs",
  "lgamma",
  "psi",
  "expit",
  "logit",
  "lt",
  "le",
  "gt",
  "ge",
  "eq",
  "ne",
  "and",
  "or",
  "not",
  "min",
  "max"
)
.foceiJetOps <- c(.foceiJetBase, paste0("p_", .foceiJetBase), "add_s", "sub_s", "rsub_s", "mul_s", "div_s", "rdiv_s")
.foceiJetUnary <- c("neg", "powi", "exp", "log", "sqrt", "abs", "lgamma", "psi", "expit", "logit", "not")
.foceiJetFun1 <- c(
  exp = "exp",
  log = "log",
  sqrt = "sqrt",
  abs = "abs",
  lgamma = "lgamma",
  lgammafn = "lgamma",
  loggamma = "lgamma",
  expit = "expit",
  logit = "logit"
)
.foceiJetCmp <- c(
  "<" = "lt",
  "<=" = "le",
  ">" = "gt",
  ">=" = "ge",
  "==" = "eq",
  "!=" = "ne",
  "&&" = "and",
  "&" = "and",
  "||" = "or",
  "|" = "or"
)
.foceiJetConst <- c(
  pi = pi,
  M_PI = pi,
  M_E = exp(1),
  M_LN2 = log(2),
  M_LN10 = log(10),
  M_SQRT2 = sqrt(2),
  "TRUE" = 1,
  "FALSE" = 0
)

#' Turn model lines (after `rxode2::rxOptExpr()`) into a flat operation list for the jet evaluator
#'
#' @param text model text: `name = expr`, `name ~ expr` or `name <- expr` lines, one per line or separated by `;`
#' @param inputs names of the input variables (one jet slot each, in this order)
#' @param outputs names of the variables to return; default every left-hand side except the `rx_expr_*` ones
#' @param plain names of inputs whose derivative lanes are always zero (thetas without an eta): operations on them
#'   compute the value only, and a jet times a plain number touches the lanes only
#' @param foldSigns leave a negated output negated: `sign` (-1 or 1 per output) then says so, and the consumer folds it
#'   into its own arithmetic (saves one operation per negated output)
#' @return a list (`op`, `a`, `b`, `const`, `nIn`, `out`, `sign`, `inputs`, `outputs`; slot k of `a`/`b` counts from 0:
#'   inputs, constants, then one slot per operation), or `NULL` with the reason noted by `.foceiAnalyticNote()`
#'   when a construct is not covered (named in the reason)
#' @noRd
.foceiJetCompile <- function(text, inputs, outputs = NULL, plain = character(0), foldSigns = FALSE) {
  nIn <- length(inputs)
  big <- 1e9 # temporaries are numbered from `big` until the constants are counted
  ops <- integer(0)
  pa <- numeric(0)
  pb <- numeric(0)
  cst <- numeric(0)
  env <- new.env(parent = emptyenv())
  for (i in seq_len(nIn)) {
    assign(inputs[i], c(i - 1, 1), envir = env)
  }
  seen <- new.env(parent = emptyenv()) # (op, a, b) -> reference: shared sub-expressions are computed once
  decline <- function(what) {
    stop(structure(class = c("foceiJetDecline", "error", "condition"), list(message = what, call = NULL)))
  }
  isC <- function(r) r >= nIn && r < big
  cval <- function(r) cst[r - nIn + 1]
  const <- function(v) {
    j <- match(v, cst)
    if (is.na(j)) {
      cst <<- c(cst, v)
      j <- length(cst)
    }
    nIn + j - 1
  }
  plainIn <- inputs %in% plain
  tplain <- logical(0)
  isP <- function(r) {
    if (r >= big) {
      tplain[r - big + 1]
    } else if (r < nIn) {
      plainIn[r + 1]
    } else {
      TRUE
    }
  }
  put <- function(op, a, b, pl) {
    key <- paste(op, a, b)
    r <- seen[[key]]
    if (is.null(r)) {
      ops <<- c(ops, match(op, .foceiJetOps) - 1L)
      pa <<- c(pa, a)
      pb <<- c(pb, b)
      tplain <<- c(tplain, pl)
      r <- big + length(ops) - 1
      seen[[key]] <- r
    }
    r
  }
  # the operation, in its variant for plain operands (lanes zero) where there is one
  emit <- function(op, a, b = 0) {
    pa1 <- isP(a)
    pb1 <- if (op %in% .foceiJetUnary) TRUE else isP(b)
    if (op %in% c("lt", "le", "gt", "ge", "eq", "ne", "and", "or", "not") || (pa1 && pb1)) {
      return(put(paste0("p_", op), a, b, TRUE))
    }
    switch(
      op,
      add = if (pa1) {
        put("add_s", b, a, FALSE)
      } else if (pb1) {
        put("add_s", a, b, FALSE)
      } else {
        put(op, a, b, FALSE)
      },
      sub = if (pb1) {
        put("sub_s", a, b, FALSE)
      } else if (pa1) {
        put("rsub_s", a, b, FALSE)
      } else {
        put(op, a, b, FALSE)
      },
      mul = if (pa1) {
        put("mul_s", b, a, FALSE)
      } else if (pb1) {
        put("mul_s", a, b, FALSE)
      } else {
        put(op, a, b, FALSE)
      },
      div = if (pb1) {
        put("div_s", a, b, FALSE)
      } else if (pa1) {
        put("rdiv_s", a, b, FALSE)
      } else {
        put(op, a, b, FALSE)
      },
      put(op, a, b, FALSE)
    )
  }
  num <- list(
    add = `+`,
    sub = `-`,
    mul = `*`,
    div = `/`,
    neg = `-`,
    exp = exp,
    log = log,
    sqrt = sqrt,
    abs = abs,
    lgamma = lgamma,
    expit = stats::plogis,
    logit = stats::qlogis
  )
  node <- function(op, a, b = NULL) {
    # fold when every operand is a constant
    if (is.null(b) && op %in% names(num) && isC(a)) {
      return(const(num[[op]](cval(a))))
    }
    if (!is.null(b) && op %in% c("add", "sub", "mul", "div") && isC(a) && isC(b)) {
      return(const(num[[op]](cval(a), cval(b))))
    }
    emit(op, a, if (is.null(b)) 0 else b)
  }
  power <- function(a, e) {
    if (!isC(e)) {
      decline("a power with a variable exponent")
    }
    e <- cval(e)
    if (isC(a)) {
      return(const(cval(a)^e))
    }
    if (e == 0) {
      return(const(1))
    }
    if (e == 1) {
      return(a)
    }
    if (e == round(e) && abs(e) <= 64) {
      return(emit("powi", a, as.integer(e)))
    }
    emit("powr", a, const(e))
  }
  # values are (reference, sign) pairs: a negation travels with the value and is folded into the next + - * /
  pr <- function(r, s) if (s < 0 && isC(r)) c(const(-cval(r)), 1) else c(r, s)
  mat <- function(u) if (u[2] > 0) u[1] else node("neg", u[1])
  nsg <- function(u) pr(u[1], -u[2])
  evs <- function(x) {
    if (is.call(x)) {
      f <- as.character(x[[1]])
      args <- as.list(x)[-1]
      if (f == "(") {
        return(evs(args[[1]]))
      }
      if (f %in% c("+", "-") && length(args) == 1) {
        return(if (f == "-") nsg(evs(args[[1]])) else evs(args[[1]]))
      }
      if (f %in% c("+", "-", "*", "/") && length(args) == 2) {
        u <- evs(args[[1]])
        v <- evs(args[[2]])
        if (f %in% c("*", "/")) {
          return(pr(node(if (f == "*") "mul" else "div", u[1], v[1]), u[2] * v[2]))
        }
        if (f == "-") {
          v <- nsg(v)
        }
        if (isC(u[1]) && isC(v[1])) {
          return(c(const(cval(u[1]) + cval(v[1])), 1))
        }
        if (u[2] == v[2]) {
          return(pr(node("add", u[1], v[1]), u[2]))
        }
        return(if (u[2] > 0) c(node("sub", u[1], v[1]), 1) else c(node("sub", v[1], u[1]), 1))
      }
    }
    if (is.name(x) && !is.null(env[[as.character(x)]])) {
      return(env[[as.character(x)]])
    }
    c(ev(x), 1)
  }
  ev <- function(x) {
    if (is.numeric(x)) {
      return(const(as.numeric(x)))
    }
    if (is.logical(x)) {
      return(const(as.numeric(x)))
    }
    if (is.name(x)) {
      nm <- as.character(x)
      r <- env[[nm]]
      if (!is.null(r)) {
        return(mat(r))
      }
      if (nm %in% names(.foceiJetConst)) {
        return(const(.foceiJetConst[[nm]]))
      }
      decline(paste0("the undefined variable '", nm, "'"))
    }
    if (as.character(x[[1]]) %in% c("(", "+", "-", "*", "/") && length(x) <= 3) {
      return(mat(evs(x)))
    }
    f <- as.character(x[[1]])
    args <- as.list(x)[-1]
    if (f == "!") {
      return(emit("not", ev(args[[1]])))
    }
    if (f == "^") {
      return(power(ev(args[[1]]), ev(args[[2]])))
    }
    if (f %in% names(.foceiJetCmp)) {
      return(emit(.foceiJetCmp[[f]], ev(args[[1]]), ev(args[[2]])))
    }
    if (f %in% c("min", "max")) {
      r <- Reduce(function(u, v) emit(f, u, v), lapply(args, ev))
      return(r)
    }
    if (f == "sqrt") {
      return(emit("sqrt", ev(args[[1]])))
    }
    if (f == "digamma" || f == "trigamma") {
      return(emit("psi", ev(args[[1]]), as.integer(f == "trigamma")))
    }
    if (f == "psigamma") {
      n <- ev(args[[2]])
      if (!isC(n) || cval(n) != round(cval(n)) || cval(n) < 0) {
        decline("psigamma with an order that is not a constant integer")
      }
      return(emit("psi", ev(args[[1]]), as.integer(cval(n))))
    }
    if (f == "expit" && length(args) == 3) {
      # low + (high - low) * expit(x)
      lo <- ev(args[[2]])
      hi <- ev(args[[3]])
      return(node("add", lo, node("mul", node("sub", hi, lo), emit("expit", ev(args[[1]])))))
    }
    if (f == "logit" && length(args) == 3) {
      lo <- ev(args[[2]])
      hi <- ev(args[[3]])
      return(emit("logit", node("div", node("sub", ev(args[[1]]), lo), node("sub", hi, lo))))
    }
    if (f %in% names(.foceiJetFun1) && length(args) == 1) {
      return(node(.foceiJetFun1[[f]], ev(args[[1]])))
    }
    decline(paste0("the function '", f, "'"))
  }
  stm <- unlist(strsplit(unlist(strsplit(text, "\n", fixed = TRUE)), ";", fixed = TRUE))
  stm <- trimws(sub("#.*$", "", stm))
  stm <- stm[nzchar(stm)]
  lhs <- character(0)
  res <- tryCatch(
    {
      for (s in stm) {
        if (grepl("^(if|else|while|for)\\b|^[{}]|^\\}", s)) {
          decline(paste0("the control flow '", sub("[ ({].*$", "", s), "'"))
        }
        m <- regmatches(
          s,
          regexec(
            "^([A-Za-z_.][A-Za-z0-9_.]*|[A-Za-z_.][A-Za-z0-9_.]*/[A-Za-z]+\\([A-Za-z0-9_.]+\\))\\s*(<-|~|=)\\s*([^=].*)$",
            s
          )
        )[[1]]
        if (length(m) != 4) {
          decline(paste0("the statement '", s, "'"))
        }
        v <- evs(parse(text = m[4], keep.source = FALSE)[[1]])
        assign(m[2], v, envir = env)
        lhs <- c(lhs, m[2])
      }
      NULL
    },
    foceiJetDecline = function(e) conditionMessage(e),
    error = function(e) paste0("an expression that does not parse (", conditionMessage(e), ")")
  )
  if (is.character(res)) {
    return(.foceiAnalyticNote(paste0("the jet operation list does not cover ", res)))
  }
  if (is.null(outputs)) {
    outputs <- unique(lhs[!grepl("^rx_expr_", lhs)])
  }
  miss <- setdiff(outputs, c(lhs, inputs))
  if (length(miss)) {
    return(.foceiAnalyticNote(paste0("the jet operation list has no variable '", miss[1], "'")))
  }
  outRef <- lapply(outputs, function(o) if (foldSigns) env[[o]] else c(mat(env[[o]]), 1))
  nC <- length(cst)
  slot <- function(r) as.integer(ifelse(r >= big, nIn + nC + (r - big), r))
  out <- vapply(outRef, function(u) slot(u[1]), 0L)
  bIsInt <- .foceiJetOps[ops + 1L] %in% c(.foceiJetUnary, paste0("p_", .foceiJetUnary))
  list(
    op = as.integer(ops),
    a = slot(pa),
    b = ifelse(bIsInt, as.integer(pb), slot(pb)),
    const = cst,
    nIn = nIn,
    out = unname(out),
    sign = vapply(outRef, function(u) u[2], 0),
    inputs = inputs,
    outputs = outputs
  )
}

#' Evaluate an operation list on jets at nPts points
#' @param X array (q + 2, nIn, nPts): value, q derivative lanes, the weighted second derivative of every input
#' @return array (q + 2, nOut, nPts)
#' @noRd
.foceiJetEval <- function(prog, X, guards = c(1L, 1L, 1L), threads = 1L) {
  d <- dim(X)
  r <- foceiJetEval_(
    prog$op,
    prog$a,
    prog$b,
    prog$const,
    prog$nIn,
    prog$out,
    as.double(X),
    d[1] - 2L,
    d[3],
    as.integer(guards),
    as.integer(threads)
  )
  array(r, c(d[1], length(prog$out), d[3]), list(NULL, prog$outputs, NULL))
}

#' The same list on plain numbers; `X` is nIn x nPts
#' @noRd
.foceiJetEvalPlain <- function(prog, X, guards = c(1L, 1L, 1L)) {
  r <- foceiJetEvalPlain_(
    prog$op,
    prog$a,
    prog$b,
    prog$const,
    prog$nIn,
    prog$out,
    as.double(X),
    ncol(X),
    as.integer(guards)
  )
  matrix(r, length(prog$out), ncol(X), dimnames = list(prog$outputs, NULL))
}
