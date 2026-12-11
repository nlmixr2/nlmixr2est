# Operation list for the jet evaluator (src/foceiJet.h; design: LAPLACE-COST.md, sections 1 and 6, step 2).
# The Laplace adjoint gradient's Jacobian companion is such a list (.foceiLapJetComp()).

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
  M_SQRT1_2 = sqrt(0.5),
  M_SQRT_3 = sqrt(3),
  M_2PI = 2 * pi,
  M_PI_2 = pi / 2,
  M_PI_4 = pi / 4,
  M_1_PI = 1 / pi,
  M_2_PI = 2 / pi,
  M_2_SQRTPI = 2 / sqrt(pi),
  M_SQRT_2dPI = sqrt(2 / pi),
  M_1_SQRT_2PI = 1 / sqrt(2 * pi),
  M_LN_2PI = log(2 * pi),
  M_LN_SQRT_PI = log(sqrt(pi)),
  M_LN_SQRT_2PI = log(sqrt(2 * pi)),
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
  acc <- new.env(parent = emptyenv()) # what the helpers below collect
  acc$ops <- integer(0)
  acc$pa <- numeric(0)
  acc$pb <- numeric(0)
  acc$cst <- numeric(0)
  env <- new.env(parent = emptyenv())
  for (i in seq_len(nIn)) {
    assign(inputs[i], c(i - 1, 1), envir = env)
  }
  seen <- new.env(parent = emptyenv()) # (op, a, b) -> reference: shared sub-expressions are computed once
  decline <- function(what) {
    stop(structure(class = c("foceiJetDecline", "error", "condition"), list(message = what, call = NULL)))
  }
  isC <- function(r) r >= nIn && r < big
  cval <- function(r) acc$cst[r - nIn + 1]
  const <- function(v) {
    j <- match(v, acc$cst)
    if (is.na(j)) {
      acc$cst <- c(acc$cst, v)
      j <- length(acc$cst)
    }
    nIn + j - 1
  }
  plainIn <- inputs %in% plain
  acc$tplain <- logical(0)
  isP <- function(r) {
    if (r >= big) {
      acc$tplain[r - big + 1]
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
      acc$ops <- c(acc$ops, match(op, .foceiJetOps) - 1L)
      acc$pa <- c(acc$pa, a)
      acc$pb <- c(acc$pb, b)
      acc$tplain <- c(acc$tplain, pl)
      r <- big + length(acc$ops) - 1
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
    if (f %in% c("^", "Rx_pow", "Rx_pow_di")) {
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
    if (f == "lgamma1p" && length(args) == 1) {
      # (rxode2 writes lgamma(x + 1) so)
      return(node("lgamma", node("add", const(1), ev(args[[1]]))))
    }
    if (f == "log1p" && length(args) == 1) {
      # (the t and Cauchy log-densities of rxode2 are written with it)
      return(node("log", node("add", const(1), ev(args[[1]]))))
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
            paste0(
              "^([A-Za-z_.][A-Za-z0-9_.]*|[A-Za-z_.][A-Za-z0-9_.]*/[A-Za-z]+\\([A-Za-z0-9_.]+\\))",
              "\\s*(<-|~|=)\\s*([^=].*)$"
            ),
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
  nC <- length(acc$cst)
  slot <- function(r) as.integer(ifelse(r >= big, nIn + nC + (r - big), r))
  out <- vapply(outRef, function(u) slot(u[1]), 0L)
  bIsInt <- .foceiJetOps[acc$ops + 1L] %in% c(.foceiJetUnary, paste0("p_", .foceiJetUnary))
  list(
    op = as.integer(acc$ops),
    a = slot(acc$pa),
    b = ifelse(bIsInt, as.integer(acc$pb), slot(acc$pb)),
    const = acc$cst,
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

#' Is the Laplace adjoint gradient's Jacobian companion evaluated on jets?
#'
#' `options(nlmixr2est.laplaceJet = FALSE)`: always expand and compile it (the tests compare the two).
#' @noRd
.foceiLapJetOn <- function() {
  isTRUE(getOption("nlmixr2est.laplaceJet", TRUE)) && !is.null(.nmRxFun(".rxAdjointHoist"))
}

#' Order an operation list in three groups: of parameters alone, read by the first outputs, the rest
#'
#' @param prog list of `.foceiJetCompile()`
#' @param late names of the inputs that change within a parameter vector (states, time, `DV`, `CMT`)
#' @param nFirst the first `nFirst` outputs are read by every call, the others on request
#' @return `prog` with its slots renumbered and the group ends `nPre`, `nEq` (operation counts)
#' @noRd
.foceiJetOrder <- function(prog, late, nFirst) {
  .n <- length(prog$op)
  .b0 <- prog$nIn + length(prog$const)
  .code <- .foceiJetOps[prog$op + 1L]
  .slotB <- !(.code %in% c(.foceiJetUnary, paste0("p_", .foceiJetUnary)))
  .late <- c(prog$inputs %in% late, logical(length(prog$const) + .n))
  for (.k in seq_len(.n)) {
    .late[.b0 + .k] <- .late[prog$a[.k] + 1L] || (.slotB[.k] && .late[prog$b[.k] + 1L])
  }
  .need <- logical(.b0 + .n)
  .need[prog$out[seq_len(nFirst)] + 1L] <- TRUE
  for (.k in rev(seq_len(.n))) {
    if (.need[.b0 + .k]) {
      .need[prog$a[.k] + 1L] <- TRUE
      if (.slotB[.k]) .need[prog$b[.k] + 1L] <- TRUE
    }
  }
  .i <- .b0 + seq_len(.n)
  .grp <- ifelse(!.late[.i], 1L, ifelse(.need[.i], 2L, 3L))
  .ord <- order(.grp, seq_len(.n))
  .map <- c(seq_len(.b0), .b0 + order(.ord)) - 1L
  prog$a <- .map[prog$a + 1L][.ord]
  prog$b <- ifelse(.slotB, .map[ifelse(.slotB, prog$b, 0L) + 1L], prog$b)[.ord]
  prog$op <- prog$op[.ord]
  prog$out <- .map[prog$out + 1L]
  prog$nPre <- sum(.grp == 1L)
  prog$nEq <- sum(.grp <= 2L)
  prog
}

#' The Jacobian companion of the contracted Laplace model as an operation list, evaluated on jets
#'
#' The companion of E = (x, S = dx/deta, sigma) holds derivatives of f, of the outputs and of the initial values up to
#' the third order.  All of them are lanes of the FIRST derivatives F_v (v a state or a swept parameter) along the
#' solution's own jets: the row of x has F_v, the row of S_k its derivative along eta_k, the row of sigma its weighted
#' second derivative.  Only the F_v are differentiated; `lapJetDydt()` (src/foceiJet.cpp) forms the entries.
#' @param f,ic,mods named lists by state (symengine): equations; initial values; dosing modifiers by kind (`f`, `lag`,
#'   `rate`, `dur`)
#' @param outs list of outputs, each `list(ex, v, d, l)`: the expression and the positions (from 1) of its value, its
#'   eta derivatives and its W-contraction among the seeded outputs
#' @param base the contracted model's states, in order
#' @param st,eta,cs the model's states, its etas, the sweep's quadrature parameters
#' @param params parameters of the contracted model
#' @param wNames the weight parameters
#' @param dirs the sweep Hessian's companion (`NULL`: the gradient's): its directions (etas, then thetas).  The second
#'   table then holds the second derivatives over (base states, directions) of the equations, of the outputs and of the
#'   initial values, and the outputs' gradients over the base states, in the rows `.rxAdjointHvpText()` gives them;
#'   every one is a lane of a second derivative F_vw (v, w a state or a direction)
#' @param vals list of expressions (symengine) whose own jets the callback reads at the observations: the log-density
#'   (not with censoring or `dirs`); the list `jet` has their slots in `val`
#' @return the companion's tables (`row`, `col`, `val`, `h2`, `h2dim`, as rxode2's `jacComp`) with the list in `jet`, or
#'   `NULL` with the reason in `.foceiAnalyticWhy$detail`
#' @noRd
.foceiLapJetComp <- function(f, ic, mods, outs, base, st, eta, cs, params, wNames, dirs = NULL, vals = list()) {
  .q <- length(eta)
  if (.q > 8L) {
    return(.foceiAnalyticNote("the jet evaluator covers up to 8 etas"))
  }
  .nB <- length(base)
  .ixS <- rbind(
    match(st, base),
    matrix(vapply(eta, function(.p) match(paste0("rx_as_", st, "_", .p), base), integer(length(st))), .q, byrow = TRUE),
    match(paste0("rx_sg_", st), base)
  ) -
    1L
  .vars <- c(st, cs)
  .acc <- new.env(parent = emptyenv()) # what the helpers below collect
  .acc$.txt <- character(0)
  .hess <- !is.null(dirs)
  .nOut <- if (.hess) length(unlist(lapply(outs, `[`, c("v", "d", "l")))) else 0L
  .nbH <- if (.hess) .nB else 0L
  # the slots of the first derivatives of `ex`: one line each; `lanes`: the etas it moves along, itself or
  # through a state's sensitivity
  .first <- function(ex, v, keep = TRUE) {
    .r <- list()
    if (is.null(ex)) {
      return(.r)
    }
    .ex <- symengine::S(ex)
    for (.v in v) {
      .d <- symengine::D(.ex, symengine::S(.v)) # (rxFromSE() evaluates no call)
      .t <- .foceiUnbracket(rxode2::rxFromSE(.d))
      if (.t %in% c("0", "0.0", "")) {
        next
      }
      if (keep && !.t %in% .acc$.txt) {
        .acc$.txt <- c(.acc$.txt, .t)
      }
      .a <- all.vars(str2lang(.t))
      .x <- .ixS[1L + seq_len(.q), st %in% .a, drop = FALSE]
      .r[[length(.r) + 1L]] <- list(
        v = .v,
        o = match(.t, .acc$.txt),
        lanes = eta %in% .a | rowSums(!is.na(.x)) > 0,
        ex = .d
      )
    }
    .r
  }
  # an entry: table (0 Jacobian, 1 to 4 dose and initial-value rows, 5 rows read at observations and at the window's
  # start, 6 the equations' second derivatives), row, column(s), slot, kind, k
  .put <- function(tab, row, u, r, o, kind, k = 0L) {
    if (!anyNA(c(row, u, r)) && row >= 0L) {
      .acc$.ent[[length(.acc$.ent) + 1L]] <- c(tab, row, min(u, r), o, kind, k, max(u, r))
    }
  }
  # the second derivatives of one function over `v`; `rows` as in .rowsOf.  Row S_k holds the derivative of F_vw along
  # eta_k and F_vw itself at (S_vk, w); row sigma holds L F_vw, F_vw at (sigma_v, w), 2 sum_l W_kl D_l F_vw at (S_vk, w)
  # and 2 W_kl F_vw at (S_vk, S_wl)
  .second <- function(tab, ex, v, rows) {
    .id <- function(.v) if (.v %in% st) .ixS[, match(.v, st)] else c(.nB + match(.v, dirs) - 1L, rep(NA, .q + 1L))
    for (.x in .first(ex, v, FALSE)) {
      for (.y in .first(.x$ex, v[match(.x$v, v):length(v)])) {
        .u <- .id(.x$v)
        .r <- .id(.y$v)
        .sides <- if (.x$v == .y$v) list(list(.u, .r)) else list(list(.u, .r), list(.r, .u))
        .put(tab, rows[1L], .u[1L], .r[1L], .y$o, 0L)
        .w <- rows[.q + 2L]
        for (.k in seq_len(.q)) {
          if (.y$lanes[.k]) {
            .put(tab, rows[1L + .k], .u[1L], .r[1L], .y$o, 1L, .k - 1L)
          }
          for (.s in .sides) {
            .put(tab, rows[1L + .k], .s[[1L]][1L + .k], .s[[2L]][1L], .y$o, 0L)
            if (any(.y$lanes)) {
              .put(tab, .w, .s[[1L]][1L + .k], .s[[2L]][1L], .y$o, 2L, .k - 1L)
            }
          }
          for (.l in if (.x$v == .y$v) .k:.q else seq_len(.q)) {
            .a <- max(.k, .l)
            .put(tab, .w, .u[1L + .k], .r[1L + .l], .y$o, 4L, (.a * (.a - 1L)) %/% 2L + min(.k, .l) - 1L)
          }
        }
        if (any(.y$lanes)) {
          .put(tab, .w, .u[1L], .r[1L], .y$o, 3L)
        }
        for (.s in .sides) {
          .put(tab, .w, .s[[1L]][.q + 2L], .s[[2L]][1L], .y$o, 0L)
        }
      }
    }
  }
  .acc$.ent <- list()
  # entries of one function: `rows` = the rows of its value, eta derivatives and W-contraction (-1: none)
  .rowsOf <- function(tab, fv, rows) {
    for (.x in fv) {
      .j <- match(.x$v, st)
      .add <- function(row, col, kind, k = 0L) {
        .put(tab, row, col, col, .x$o, kind, k)
      }
      .k <- which(.x$lanes)
      .any <- length(.k) > 0L
      if (is.na(.j)) {
        .p <- .nB + match(.x$v, cs) - 1L
        .add(rows[1L], .p, 0L)
        for (.l in .k) {
          .add(rows[1L + .l], .p, 1L, .l - 1L)
        }
        if (.any) {
          .add(rows[.q + 2L], .p, 3L)
        }
        next
      }
      .c <- .ixS[, .j]
      for (.l in seq_len(.q + 2L)) {
        .add(rows[.l], .c[.l], 0L)
      }
      for (.l in .k) {
        .add(rows[1L + .l], .c[1L], 1L, .l - 1L)
      }
      if (.any) {
        for (.l in seq_len(.q)) {
          .add(rows[.q + 2L], .c[1L + .l], 2L, .l - 1L)
        }
        .add(rows[.q + 2L], .c[1L], 3L)
      }
    }
  }
  for (.x in if (.hess) st[!vapply(ic[st], is.null, NA)]) {
    .d <- ic[[.x]]
    if (any(all.vars(str2lang(.foceiUnbracket(rxode2::rxFromSE(.d)))) %in% st)) {
      return(.foceiAnalyticNote("an initial value that reads a state is not in the jet companion"))
    }
  }
  for (.i in seq_along(st)) {
    .rowsOf(0L, .first(f[[st[.i]]], .vars), .ixS[, .i])
  }
  if (.hess) {
    for (.x in st) {
      .second(6L, f[[.x]], c(st, dirs), .ixS[, match(.x, st)])
    }
  }
  # dose and initial-condition rows: kinds 0 f, 1 lag, 2 rate (1 / dur), 3 initial value; parameters alone
  for (.i in if (.hess) integer(0) else seq_along(st)) {
    .x <- st[.i]
    .m <- list(mods$f[[.x]], mods$lag[[.x]], mods$rate[[.x]])
    if (is.null(.m[[3L]]) && !is.null(mods$dur[[.x]])) {
      .m[[3L]] <- 1 / symengine::S(mods$dur[[.x]])
    }
    for (.kd in seq_along(.m)) {
      .rowsOf(.kd, .first(.m[[.kd]], cs), c(.ixS[1L, .i], rep(-1L, .q + 1L)))
    }
    if (!is.null(ic[[.x]])) {
      .d <- ic[[.x]]
      if (any(all.vars(str2lang(.foceiUnbracket(rxode2::rxFromSE(.d)))) %in% st)) {
        return(.foceiAnalyticNote("an initial value that reads a state is not in the jet companion"))
      }
      .rowsOf(4L, .first(ic[[.x]], cs), .ixS[, .i])
    }
  }
  .nFirst <- length(.acc$.txt)
  for (.o in outs) {
    .rw <- .nbH + c(.o$v, .o$d, .o$l) - 1L
    if (.hess) {
      .second(5L, .o$ex, c(st, dirs), .rw)
    }
    .rowsOf(5L, .first(.o$ex, .vars), .nbH + .nOut + .rw)
  }
  if (.hess) {
    for (.x in names(ic)) {
      .second(5L, ic[[.x]], dirs, .nB + .nOut + .ixS[, match(.x, st)])
    }
  }
  .vi <- vapply(
    vals,
    function(.v) {
      .t <- .foceiUnbracket(rxode2::rxFromSE(.v))
      if (!.t %in% .acc$.txt) {
        .acc$.txt <- c(.acc$.txt, .t)
      }
      match(.t, .acc$.txt)
    },
    1L
  )
  .e <- do.call(rbind, .acc$.ent)
  if (is.null(.e) || !any(.e[, 1L] == 0L)) {
    return(.foceiAnalyticNote("the jet companion has no Jacobian entry"))
  }
  .nm <- sprintf("rx_jt_%d_", seq_along(.acc$.txt))
  .lines <- paste0(.nm, "=", .acc$.txt)
  .late <- c("t", "time", "DV", "CMT")
  .plain <- setdiff(unique(unlist(lapply(.acc$.txt, function(.t) all.vars(str2lang(.t))))), c(st, eta))
  .plain <- .plain[.plain %in% c(params, "t", "time")]
  .in <- c(st, eta, .plain)
  # no rxOptExpr() pass: .foceiJetCompile() computes a repeated sub-expression once, and parsing the text again for the
  # optimiser cost more than the whole list's compile
  .prog <- .foceiJetCompile(.lines, .in, .nm, .plain)
  if (is.null(.prog)) {
    return(NULL)
  }
  .prog <- .foceiJetOrder(.prog, c(st, .late), .nFirst)
  # the companion's states: the base states, one per distinct Jacobian value, one per distinct value of the second
  # table (the rows every call reads first)
  .id <- paste(.e[, 4L], .e[, 5L], .e[, 6L])
  .isJ <- .e[, 1L] == 0L
  .val <- integer(nrow(.e))
  .uj <- unique(.id[.isJ])
  .hid <- paste(.e[, 1L] == 5L, .id)
  .uh <- unique(.hid[!.isJ])
  .val[.isJ] <- match(.id[.isJ], .uj) - 1L
  .val[!.isJ] <- match(.hid[!.isJ], .uh) - 1L
  .dst <- .nB + ifelse(.isJ, 0L, length(.uj)) + .val
  .one <- !duplicated(.dst)
  .ung <- .one & .e[, 1L] != 5L
  # the second table by row: an output's row is its position, a first derivative repeats its variable
  .h <- .e[!.isJ, , drop = FALSE]
  .out <- .h[, 1L] >= 5L
  .doseRow <- get(".rxAdjDoseRow", envir = asNamespace("rxode2"))
  .h <- rbind(
    ifelse(.out, .h[, 2L], .doseRow + .h[, 1L] - 1L),
    ifelse(.out, .h[, 3L], .h[, 2L]),
    .h[, 7L],
    .val[!.isJ]
  )
  list(
    row = .e[.isJ, 2L],
    col = .e[.isJ, 3L],
    val = .val[.isJ],
    h2 = as.integer(.h[, if (.hess) order(.h[1L, ], .h[2L, ], .h[3L, ]) else order(.h[1L, ]), drop = FALSE]),
    h2dim = as.integer(c(.nbH, length(dirs), .nOut)),
    # which blocks of the second table the model has: 1 bioavailability, 2 lag, 4 rate / duration, 8 initial values
    mask = sum(
      c(1L, 2L, 4L, 8L)[c(
        any(.e[, 1L] == 1L),
        !all(vapply(mods$lag, is.null, NA)),
        !all(vapply(c(mods$rate, mods$dur), is.null, NA)),
        any(.e[, 1L] == 4L)
      )]
    ),
    jet = list(
      q = .q,
      nB = .nB,
      n = .nB + length(.uj) + length(.uh),
      nIn = .prog$nIn,
      op = .prog$op,
      a = .prog$a,
      b = .prog$b,
      const = .prog$const,
      out = .prog$out,
      nPre = .prog$nPre,
      nEq = .prog$nEq,
      xS = as.integer(ifelse(is.na(.ixS), -1L, .ixS)),
      etaN = eta,
      wtN = wNames,
      plainN = .plain,
      late = .plain %in% .late,
      val = as.integer(.prog$out[.vi]),
      gate = if (any(.e[, 1L] == 5L)) as.integer(min(.dst[.e[, 1L] == 5L])) else -1L,
      nEntEq = sum(.ung),
      dst = as.integer(c(.dst[.ung], .dst[.one & !.ung])),
      slot = as.integer(.prog$out[c(.e[.ung, 4L], .e[.one & !.ung, 4L])]),
      kind = as.integer(c(.e[.ung, 5L], .e[.one & !.ung, 5L])),
      k = as.integer(c(.e[.ung, 6L], .e[.one & !.ung, 6L]))
    )
  )
}

#' The parameter positions of a jet companion's list in the model it stands beside
#' @param jet `jet` of `.foceiLapJetComp()`
#' @param params the model's parameters, in order
#' @return the list for `lapJetLoad()`, or `NULL` when the model lacks one of them
#' @noRd
.foceiLapJetBind <- function(jet, params) {
  .time <- jet$plainN %in% c("t", "time")
  .pos <- match(jet$plainN, params) - 1L
  .pos[.time] <- -1L
  .slot <- length(jet$xS) / (jet$q + 2L) + jet$q + seq_along(jet$plainN) - 1L
  jet$eta <- match(jet$etaN, params) - 1L
  jet$wt <- match(jet$wtN, params) - 1L
  jet$cIn <- as.integer(.slot[!jet$late])
  jet$cPar <- .pos[!jet$late]
  jet$vIn <- as.integer(.slot[jet$late])
  jet$vPar <- .pos[jet$late]
  if (anyNA(c(jet$eta, jet$wt, .pos))) NULL else jet
}

#' The exact eta Hessian of the log-density as an operation list of the model's states (run-time jets)
#'
#' The second-order inner model carries the states x, S_i = dx/deta_i and S2_ij = d2x/deta_i deta_j.  Its output
#' `rx__d2pred_i_j__` = d2 L / deta_i deta_j is a function of them, the etas and the parameters of L alone: the callback
#' of the engine (`hessJetObs()`, src/foceiJet.cpp) evaluates L on jets along b = e_i and e_i + e_j.
#' @param s symengine environment of the build
#' @param pred the log-density (symengine)
#' @param st the model states
#' @param neta number of etas
#' @param s2 the second-order sensitivity ODE lines
#' @return list (`prog`, the names of the inputs) or `NULL` when the list does not cover L
#' @noRd
.foceiHessJet <- function(s, pred, st, neta, s2) {
  .t <- .foceiUnbracket(rxode2::rxFromSE(pred))
  .eta <- paste0("ETA_", seq_len(neta), "_")
  .vars <- all.vars(str2lang(.t))
  .plain <- setdiff(.vars, c(st, .eta, names(.foceiJetConst)))
  .prog <- .foceiJetCompile(paste0("rx_hv_=", .t), c(st, .eta, .plain), "rx_hv_", .plain)
  if (is.null(.prog)) {
    return(NULL)
  }
  .have <- sub(
    "^\\s*d/dt\\(\\s*([^) ]+)\\s*\\).*$",
    "\\1",
    grep("^\\s*d/dt\\(", c(s$..sens, s2), value = TRUE)
  )
  .pairs <- do.call(rbind, lapply(seq_len(neta), function(.j) cbind(i = seq_len(.j), j = .j)))
  .nm <- function(.x) {
    .n <- c(
      .x,
      paste0("rx__sens_", .x, "_BY_", .eta, "__"),
      paste0("rx__sens_", .x, "_BY_", .eta[.pairs[, "i"]], "_BY_", .eta[.pairs[, "j"]], "__")
    )
    .z <- .n %in% s$..sensZero
    if (any(!.z & !.n %in% c(.have, st))) {
      return(NULL)
    }
    ifelse(.z, NA_character_, .n)
  }
  .xs <- lapply(st, .nm)
  if (any(vapply(.xs, is.null, NA))) {
    return(.foceiAnalyticNote("a sensitivity state of the second-order model is not in its equations"))
  }
  list(
    prog = .prog,
    st = st,
    eta = .eta,
    plain = .plain,
    xS = do.call(rbind, .xs),
    pairs = .pairs
  )
}

#' The list of `.foceiHessJet()` for the compiled second-order model
#' @param jet list of `.foceiHessJet()`
#' @param mod the compiled model
#' @return the list for `hessJetLoad()`
#' @noRd
.foceiHessJetBind <- function(jet, mod) {
  .mv <- rxode2::rxModelVars(mod)
  .stt <- .mv$state
  .par <- .foceiUnbracket(.mv$params)
  .xs <- matrix(match(jet$xS, .stt) - 1L, nrow(jet$xS))
  .xs[is.na(jet$xS)] <- -1L
  .pos <- match(jet$plain, .par) - 1L
  .pos[jet$plain %in% c("t", "time")] <- -1L
  .eta <- match(jet$eta, .par) - 1L
  if (anyNA(c(.xs, .pos, .eta))) {
    stop("the second-order model lacks a state or parameter of its Hessian jets", call. = FALSE)
  }
  .p <- jet$prog
  .nS <- length(jet$st)
  list(
    q = length(jet$eta),
    nSt = .nS,
    nIn = .p$nIn,
    op = .p$op,
    a = .p$a,
    b = .p$b,
    const = .p$const,
    out = .p$out,
    xS = as.integer(t(.xs)),
    eta = as.integer(.eta),
    plPar = as.integer(.pos),
    cmt = if ("CMT" %in% .par) match("CMT", .par) - 1L else -1L,
    nPhys = .nS,
    nSens = length(.mv$sens)
  )
}

#' Does the second-order inner model leave its Hessian columns to the engine's jets?
#' @param ui model UI
#' @noRd
.foceiHessJetOn <- function(ui) {
  .foceiLapJetOn() &&
    !identical(getOption("nlmixr2est.laplaceHessJet", TRUE), FALSE) &&
    isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))
}
