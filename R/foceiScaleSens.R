# Sensitivity directions that follow from the others by a scale symmetry of the model.
#
# If the model's equations keep their form when some parameters and states are multiplied by powers of one
# factor c, the derivative at c = 1 gives, for every state x with degree D_x (x becomes c^D_x x),
#   sum_i e_i v_i dx/dp_i = D_x x,
# with v_i = 1 for a parameter that enters as exp(p_i + ...) and v_i = p_i for one that enters as a factor.
# Differentiating once more along b gives the same relation for the second order, less e_b for a factor b, and so
# on.  Every step of a solver keeps it, so one direction per relation needs no equations of its own.

#' Sum of two degrees (named numeric vectors, name = "<unknown>|<invariant coefficient>")
#' @noRd
.scaleAdd <- function(a, b) {
  .n <- union(names(a), names(b))
  .g <- function(x) {
    .v <- x[.n]
    .v[is.na(.v)] <- 0
    .v
  }
  .r <- stats::setNames(as.numeric(.g(a) + .g(b)), .n)
  .r[abs(.r) > 1e-12]
}

#' A degree times an invariant coefficient (text)
#' @noRd
.scaleShift <- function(a, by) {
  if (length(a) == 0L || by == "") {
    return(a)
  }
  .p <- regmatches(names(a), regexpr("|", names(a), fixed = TRUE), invert = TRUE)
  names(a) <- vapply(.p, function(.x) paste0(.x[1L], "|", if (.x[2L] == "") by else paste0(.x[2L], "*", by)), "")
  a
}

#' Collects the equations between the unknown degrees of a model's expressions
#'
#' Unknowns: `a:<p>` (parameter p is shifted, it enters as exp(p)), `g:<p>` (a theta is multiplied), `d:<x>`
#' (state x).  `deg(e)` returns the degree of a symengine expression, `NULL` for zero (any degree); `zero(d)`
#' requires a degree to be 0; `eqs()` returns the equations.
#' @param state state names
#' @return list of functions
#' @noRd
.scaleDegrees <- function(state) {
  .stSe <- stats::setNames(state, vapply(state, function(.s) rxode2::rxToSE(.s), ""))
  .eq <- list()
  .none <- stats::setNames(numeric(0), character(0))
  .one <- function(n, k = 1) stats::setNames(k, paste0(n, "|"))
  .zero <- function(d) {
    if (length(d) > 0L) {
      .co <- sub("^[^|]*\\|", "", names(d))
      # the coefficients are invariant, so it is enough that the sum in front of each one vanishes
      for (.c in unique(.co)) {
        .w <- d[.co == .c]
        .eq[[length(.eq) + 1L]] <<- stats::setNames(as.numeric(.w), sub("\\|.*$", "", names(.w)))
      }
    }
    invisible(NULL)
  }
  .same <- function(l) {
    l <- Filter(Negate(is.null), l)
    for (.d in l[-1L]) {
      .zero(.scaleAdd(.d, -l[[1L]]))
    }
    if (length(l) > 0L) l[[1L]]
  }
  .isPar <- function(e) symengine::get_type(e) == "Symbol" && grepl("^(THETA|ETA)_[0-9]+_$", as.character(e))
  # value of a constant; NA for anything else, and for a constant without one (rxode2 writes dosenum() as dosenum(NaN))
  .const <- function(e) length(symengine::free_symbols(e)) == 0L && length(symengine::function_symbols(e)) == 0L
  .num <- function(e) {
    if (.const(e)) tryCatch(as.numeric(symengine::evalf(e)), error = function(e) NA_real_) else NA_real_
  }
  .inv <- function(e) .zero(.deg(e))
  # degree of exp(e)
  .expo <- function(e) {
    if (.const(e)) {
      return(.none)
    }
    .a <- as.list(symengine::get_args(e))
    switch(
      symengine::get_type(e),
      Symbol = if (.isPar(e)) {
        if (startsWith(as.character(e), "THETA")) {
          .zero(.one(paste0("g:", e)))
        }
        return(.one(paste0("a:", e)))
      },
      Log = {
        .d <- .deg(.a[[1L]])
        return(if (is.null(.d)) .none else .d)
      },
      Add = return(Reduce(.scaleAdd, lapply(.a, .expo))),
      Mul = {
        .n <- vapply(.a, .num, 0)
        .k <- prod(.n[!is.na(.n)])
        .a <- .a[is.na(.n)]
        .r <- vapply(
          .a,
          function(.x) {
            if (.isPar(.x)) {
              if (startsWith(as.character(.x), "ETA")) 4 else 2
            } else {
              c(Log = 3, Add = 1)[symengine::get_type(.x)]
            }
          },
          0
        )
        .w <- which.max(.r)
        if (length(.w) == 1L) {
          lapply(.a[-.w], .inv)
          .by <- paste(sort(vapply(.a[-.w], as.character, "")), collapse = "*")
          return(.scaleShift(.k * .expo(.a[[.w]]), .by))
        }
      }
    )
    .inv(e)
    .none
  }
  .deg <- function(e) {
    e <- symengine::S(e)
    if (.const(e)) {
      return(if (identical(.num(e), 0)) NULL else .none)
    }
    .a <- as.list(symengine::get_args(e))
    .ty <- symengine::get_type(e)
    if (.ty == "Symbol") {
      .n <- as.character(e)
      if (.n %in% names(.stSe)) {
        return(.one(paste0("d:", .stSe[[.n]])))
      }
      if (.isPar(e)) {
        .zero(.one(paste0("a:", .n)))
        if (startsWith(.n, "THETA")) return(.one(paste0("g:", .n)))
      }
      return(.none)
    }
    if (.ty == "Add" || .ty == "Max" || .ty == "Min") {
      return(.same(lapply(.a, .deg)))
    }
    if (.ty == "Abs") {
      return(.deg(.a[[1L]]))
    }
    if (.ty == "Mul") {
      .d <- lapply(.a, .deg)
      return(if (any(vapply(.d, is.null, NA))) NULL else Reduce(.scaleAdd, .d))
    }
    if (.ty == "Pow") {
      if (as.character(.a[[1L]]) %in% c("E", "exp(1)")) {
        return(.expo(.a[[2L]]))
      }
      .n <- .num(.a[[2L]])
      .d <- .deg(.a[[1L]])
      if (!is.na(.n)) {
        return(if (is.null(.d)) NULL else .n * .d)
      }
      .inv(.a[[2L]])
      return(if (is.null(.d)) NULL else .scaleShift(.d, as.character(.a[[2L]])))
    }
    if (length(.a) == 0L) {
      stop("scale symmetry: unknown expression ", .ty, call. = FALSE)
    }
    # a comparison only needs both sides to scale alike; any other function needs arguments that do not scale
    .d <- lapply(.a, .deg)
    if (.ty == "FunctionSymbol" && grepl("^rx(Eq|Neq|Lt|Leq|Gt|Geq)\\(", as.character(e))) {
      .same(.d)
    } else {
      lapply(.d, .zero)
    }
    .none
  }
  list(deg = .deg, zero = .zero, same = .same, state = function(x) .one(paste0("d:", x)), eqs = function() .eq)
}

#' Reduced row echelon form
#' @noRd
.scaleRref <- function(m) {
  .r <- 1L
  .piv <- integer(0)
  for (.j in seq_len(ncol(m))) {
    if (.r > nrow(m)) {
      break
    }
    .k <- .r - 1L + which.max(abs(m[.r:nrow(m), .j]))
    if (abs(m[.k, .j]) < 1e-9) {
      next
    }
    m[c(.r, .k), ] <- m[c(.k, .r), ]
    m[.r, ] <- m[.r, ] / m[.r, .j]
    for (.i in setdiff(seq_len(nrow(m)), .r)) {
      m[.i, ] <- m[.i, ] - m[.i, .j] * m[.r, ]
    }
    m[abs(m) < 1e-9] <- 0
    .piv <- c(.piv, .j)
    .r <- .r + 1L
  }
  list(m = m[seq_along(.piv), , drop = FALSE], piv = .piv)
}

#' The equations between the degrees of a loaded model
#' @param s symengine environment of `rxUiGet.loadPruneSens()`
#' @param state ODE states
#' @param dosed states that may receive a dose (amounts in the data do not scale)
#' @param rate infusions with a rate in the data: then f() changes their duration, so it cannot scale
#' @return list of named coefficient vectors
#' @noRd
.scaleEquations <- function(s, state, dosed = state, rate = TRUE) {
  .g <- .scaleDegrees(state)
  .get <- function(...) get0(paste0(...), envir = s, inherits = FALSE)
  .none <- stats::setNames(numeric(0), character(0))
  for (.x in state) {
    .d <- .g$state(.x)
    .g$same(list(.d, .g$deg(.get("rx__d_dt_", .x, "__"))))
    .ic <- .get("rx_", .x, "_ini_0__")
    if (!is.null(.ic)) {
      .g$same(list(.d, .g$deg(.ic)))
    }
    if (.x %in% dosed) {
      .f <- .get("rx_f_", .x, "_")
      .f <- if (is.null(.f)) .none else .g$deg(.f)
      .g$same(list(.d, .f))
      if (rate) {
        .g$zero(.d)
      }
      # a modeled rate is an amount per time; times do not scale
      .r <- .get("rx_rate_", .x, "_")
      if (!is.null(.r)) .g$same(list(.d, .g$deg(.r)))
    }
    for (.m in c("lag", "alag", "dur")) {
      .e <- .get("rx_", .m, "_", .x, "_")
      if (!is.null(.e)) .g$zero(.g$deg(.e))
    }
  }
  .g$eqs()
}

#' The scale relations among a set of directions
#'
#' @param eqs `.scaleEquations()`
#' @param state ODE states
#' @param vars directions (`ETA_i_`, `THETA_j_`)
#' @param weight how much a dropped direction saves (named by `vars`); the largest is dropped first
#' @param positive thetas that are never 0 (needed to drop one that enters as a factor)
#' @return list of relations: `drop` (direction), `e` (exponents of the other directions, the dropped one has 1),
#'   `D` (degrees of the states), `factor` (directions that enter as a factor)
#' @noRd
.scaleRelations <- function(eqs, state, vars, weight = NULL, positive = character(0)) {
  .u <- unique(unlist(lapply(eqs, names)))
  .fac <- vars[paste0("g:", vars) %in% .u & startsWith(vars, "THETA")]
  # a theta that is written both ways has both unknowns at 0
  .fac <- setdiff(
    .fac,
    vars[vapply(
      vars,
      function(.v) {
        any(vapply(eqs, function(.q) identical(names(.q), paste0("g:", .v)), NA))
      },
      NA
    )]
  )
  .un <- stats::setNames(paste0(ifelse(vars %in% .fac, "g:", "a:"), vars), vars)
  .un <- .un[.un %in% .u]
  if (length(.un) == 0L) {
    return(list())
  }
  .isT <- startsWith(names(.un), "THETA")
  .w <- if (is.null(weight)) rep(0, length(.un)) else -weight[names(.un)]
  # thetas first (the second-order grid has no theta-theta pairs), those that cannot be dropped before the etas
  .un <- .un[order(!.isT, names(.un) %in% setdiff(.fac, positive), .w)]
  .ds <- paste0("d:", state)
  .col <- c(unname(.un), .ds)
  .a <- matrix(0, length(eqs), length(.col), dimnames = list(NULL, .col))
  for (.i in seq_along(eqs)) {
    .q <- tapply(eqs[[.i]], names(eqs[[.i]]), sum)
    .q <- .q[names(.q) %in% .col]
    .a[.i, names(.q)] <- .q
  }
  .k <- .scaleRref(.a)
  .free <- setdiff(seq_along(.col), .k$piv)
  if (length(.free) == 0L) {
    return(list())
  }
  .n <- matrix(0, length(.free), length(.col), dimnames = list(NULL, .col))
  .n[cbind(seq_along(.free), .free)] <- 1
  .n[, .k$piv] <- -t(.k$m[, .free, drop = FALSE])
  .n <- .scaleRref(.n)
  .ret <- list()
  for (.i in seq_along(.n$piv)) {
    .p <- .n$piv[.i]
    if (.p > length(.un) || names(.un)[.p] %in% setdiff(.fac, positive)) {
      next
    }
    .e <- stats::setNames(.n$m[.i, seq_along(.un)], names(.un))
    .ret[[length(.ret) + 1L]] <- list(
      drop = names(.un)[.p],
      e = .e[.e != 0 & names(.e) != names(.un)[.p]],
      D = stats::setNames(.n$m[.i, .ds], state),
      factor = .fac
    )
  }
  .ret
}

#' Which states the data doses, and whether by an infusion with a rate
#' @param ui rxode2 ui
#' @param data fit data
#' @return list of `cmt` and `rate`, `NULL` when it cannot be told (then every state may be dosed)
#' @noRd
.scaleSensDosed <- function(ui, data) {
  .d <- as.data.frame(data)
  names(.d) <- toupper(names(.d))
  if (is.null(.d$AMT)) {
    return(NULL)
  }
  .evid <- if (is.null(.d$EVID)) as.integer(!is.na(.d$AMT) & .d$AMT != 0) else .d$EVID
  if (!is.numeric(.evid) || anyNA(.evid) || !all(.evid %in% 0:4)) {
    return(NULL)
  }
  .d <- .d[.evid %in% c(1, 4), , drop = FALSE]
  .st <- rxode2::rxModelVars(ui)$state
  .cmt <- if (is.null(.d$CMT)) {
    .st[1L]
  } else if (is.numeric(.d$CMT)) {
    .st[unique(.d$CMT)]
  } else {
    unique(as.character(.d$CMT))
  }
  if (anyNA(.cmt) || !all(.cmt %in% .st)) {
    return(NULL)
  }
  list(cmt = .cmt, rate = any(unlist(.d[intersect(names(.d), c("RATE", "DUR"))]) != 0, na.rm = TRUE))
}

#' What a fit's sensitivity builds need to find its scale relations, `NULL` when `sensScale` is off
#'
#' Rides on the pruning decision: what cannot be pruned (events, matExp(), linCmt(), lagged variables) keeps every
#' direction too.
#' @param s symengine environment of `rxUiGet.loadPruneSens()`
#' @param ui rxode2 ui
#' @noRd
.scaleSensSetup <- function(s, ui) {
  if (!isTRUE(s$..nmSensPrune) || !isTRUE(rxode2::rxGetControl(ui, "sensScale", FALSE))) {
    return(NULL)
  }
  # the sensitivities of a delay() carry their own histories, a moving mtime() its own jumps; evid_() doses from the
  # model
  .no <- function(why) {
    .foceiDecline(ui, "sensScale", why, paste0("sensScale: ", why, "; integrating every sensitivity"))
    NULL
  }
  if (
    length(s$..delayedStates) ||
      length(s$..mtimeOrd) ||
      length(s$..mtimeVars) ||
      any(grepl("\\bevid_\\(", vapply(ui$lstExpr, function(.e) paste(deparse(.e), collapse = ""), "")))
  ) {
    return(.no("a model with delay(), mtime() or evid_() is not covered"))
  }
  .st <- rxode2::rxStateOde(s)
  if (length(.st) == 0L) {
    return(NULL)
  }
  .dosed <- rxode2::rxGetControl(ui, "sensScaleDosed", NULL)
  if (is.null(.dosed)) {
    .dosed <- list(cmt = .st, rate = TRUE)
  }
  .ini <- ui$iniDf
  .pos <- .ini$ntheta[!is.na(.ini$ntheta) & .ini$lower >= 0]
  .eqs <- tryCatch(
    .scaleEquations(s, .st, intersect(.st, .dosed$cmt), .dosed$rate),
    error = function(e) conditionMessage(e)
  )
  if (is.character(.eqs)) {
    return(.no(.eqs))
  }
  list(
    eqs = .eqs,
    state = .st,
    positive = paste0("THETA_", .pos, "_")
  )
}

#' The relations used by one set of directions; decided at the first order and kept for the higher ones
#' @noRd
.scaleSensRel <- function(s, vars) {
  .sc <- s$..scaleSens
  if (is.null(.sc)) {
    return(list())
  }
  if (is.null(s$..scaleRel)) {
    # a direction that moves more states saves more when it is dropped
    .st <- .sc$state
    .fs <- lapply(.st, function(.x) {
      .e <- lapply(paste0("rx_", c("_d_dt_", ""), .x, c("__", "_ini_0__")), get0, envir = s, inherits = FALSE)
      unlist(lapply(Filter(Negate(is.null), .e), function(.i) {
        as.character(symengine::free_symbols(symengine::S(.i)))
      }))
    })
    .stSe <- vapply(.st, function(.x) rxode2::rxToSE(.x), "")
    .w <- vapply(
      vars,
      function(.v) {
        .nz <- vapply(.fs, function(.f) .v %in% .f, NA)
        repeat {
          .new <- .nz | vapply(.fs, function(.f) any(.stSe[.nz] %in% .f), NA)
          if (all(.new == .nz)) {
            break
          }
          .nz <- .new
        }
        sum(.nz)
      },
      0
    )
    s$..scaleRel <- .scaleRelations(.sc$eqs, .st, vars, .w, .sc$positive)
    s$..scaleKey <- character(0)
  }
  s$..scaleRel
}

#' Lines that define the sensitivities of the dropped directions from the integrated ones
#'
#' @param s symengine environment
#' @param rel `.scaleSensRel()`
#' @param dirs list of the directions asked for, one vector per order
#' @param lines what `rxode2::.rxSens()` returned for the kept directions
#' @param symmetric each unordered pair (triple) is asked for once
#' @return `lines` followed by the definitions
#' @noRd
.scaleSensLines <- function(s, rel, dirs, lines, symmetric) {
  .drop <- vapply(rel, `[[`, "", "drop")
  names(rel) <- .drop
  .g <- do.call(expand.grid, c(rev(dirs), list(stringsAsFactors = FALSE)))
  .g <- as.matrix(.g[, rev(seq_along(dirs)), drop = FALSE])
  if (symmetric && ncol(.g) > 1L) {
    # as rxode2 stores them: a direction outside the second set first, the others in order
    .o <- matrix(match(.g, dirs[[2L]]), nrow(.g))
    .o[is.na(.o)] <- 0L
    .g <- .g[apply(.o, 1L, function(.x) !is.unsorted(.x)), , drop = FALSE]
  }
  .has <- regmatches(lines, gregexpr("(?<=d/dt\\()rx__sens_[^)]*(?=\\))", lines, perl = TRUE))
  .has <- c(unlist(.has), s$..sensZero)
  .key <- function(x, b) paste(c(x, sort(b)), collapse = "|")
  .nm <- function(x, b) paste0("rx__sens_", x, "_BY_", paste(b, collapse = "_BY_"), "__")
  .known <- s$..scaleKey
  .st <- s$..scaleSens$state
  .nd <- rowSums(matrix(.g %in% .drop, nrow(.g)))
  for (.i in which(.nd == 0)) {
    for (.x in .st) {
      .n <- .nm(.x, .g[.i, ])
      if (.n %in% .has) .known[.key(.x, .g[.i, ])] <- if (.n %in% s$..sensZero) "0" else .n
    }
  }
  .val <- function(x, b) {
    .v <- if (length(b) == 0L) x else .known[.key(x, b)]
    if (is.na(.v)) {
      stop("scale symmetry: no sensitivity ", .nm(x, b), call. = FALSE)
    }
    .v
  }
  .term <- function(k, v) if (k == 0 || v == "0") NULL else sprintf("%+.17g*%s", k, v)
  .txt <- function(p) sub("^THETA_([0-9]+)_$", "THETA[\\1]", p)
  .def <- character(0)
  # fewest dropped directions first: each line reads only what is defined before it
  for (.i in which(.nd > 0)[order(.nd[.nd > 0])]) {
    .b <- .g[.i, ]
    .r <- rel[[.b[match(TRUE, .b %in% .drop)]]]
    .rest <- .b[-match(.r$drop, .b)]
    # differentiating v_b = p_b along b takes its exponent off the degree
    .e <- c(.r$e, stats::setNames(1, .r$drop))
    .off <- sum(.e[intersect(names(.e), .r$factor)][.rest], na.rm = TRUE)
    for (.x in .st) {
      .t <- c(
        .term(.r$D[[.x]] - .off, .val(.x, .rest)),
        unlist(lapply(names(.r$e), function(.p) {
          .v <- .val(.x, c(.p, .rest))
          .term(-.r$e[[.p]], if (.v != "0" && .p %in% .r$factor) paste0(.txt(.p), "*", .v) else .v)
        }))
      )
      .n <- .nm(.x, .b)
      .known[.key(.x, .b)] <- if (length(.t) == 0L) "0" else .n
      .t <- if (length(.t) == 0L) "0" else paste(.t, collapse = "")
      if (.r$drop %in% .r$factor) {
        .t <- paste0("(", .t, ")/", .txt(.r$drop))
      }
      .def <- c(.def, paste0(.n, "~", .t))
      assign(.n, symengine::Symbol(.n), envir = s)
    }
  }
  assign("..scaleKey", .known, envir = s)
  assign("..scaleDef", c(s$..scaleDef, sub("~.*$", "", .def)), envir = s)
  c(lines, .def)
}
