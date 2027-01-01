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
  .a <- .g(a)
  .b <- .g(b)
  .r <- stats::setNames(as.numeric(.a + .b), .n)
  # 0 is what cancels to round-off of its terms, whatever their size
  .r[abs(.r) > 1e-14 * (abs(.a) + abs(.b))]
}

#' A degree times an invariant coefficient (text, each factor in brackets)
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
  .acc <- new.env(parent = emptyenv())
  .acc$eqs <- list()
  .none <- stats::setNames(numeric(0), character(0))
  .one <- function(n, k = 1) stats::setNames(k, paste0(n, "|"))
  .zero <- function(d) {
    if (length(d) > 0L) {
      .co <- sub("^[^|]*\\|", "", names(d))
      # the coefficients are invariant, so it is enough that the sum in front of each one vanishes
      for (.c in unique(.co)) {
        .w <- d[.co == .c]
        .acc$eqs[[length(.acc$eqs) + 1L]] <- stats::setNames(as.numeric(.w), sub("\\|.*$", "", names(.w)))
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
          .by <- vapply(.a[-.w], function(.x) paste0("(", as.character(.x), ")"), "")
          .by <- paste(sort(.by), collapse = "*")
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
    if (.ty == "Add") {
      return(.same(lapply(.a, .deg)))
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
      return(if (is.null(.d)) NULL else .scaleShift(.d, paste0("(", as.character(.a[[2L]]), ")")))
    }
    if (length(.a) == 0L) {
      stop("scale symmetry: unknown expression ", .ty, call. = FALSE)
    }
    # Any other function needs arguments that do not scale.  A comparison too, though it does not change when both
    # sides scale alike: rxode2 differentiates it as a smoothed step of their difference.
    lapply(.a, .inv)
    .none
  }
  list(deg = .deg, zero = .zero, same = .same, state = function(x) .one(paste0("d:", x)), eqs = function() .acc$eqs)
}

#' Whole numbers that a double still holds exactly
#' @noRd
.scaleFit <- function(v) {
  if (any(abs(v) >= 2^53)) {
    stop("exponents of too different size", call. = FALSE)
  }
  v
}

#' The whole numbers in the same proportion as the elements of `x`, without a common divisor
#'
#' Each element is taken as the fraction it is the double of (0.75, 1/3, 1e-10), so what follows is exact.
#' @noRd
.scaleWhole <- function(x) {
  .gcd <- function(a, b) {
    while (b != 0) {
      .t <- a %% b
      a <- b
      b <- .t
    }
    a
  }
  .den <- function(v) {
    .q <- c(0, 1)
    .y <- v
    repeat {
      # .q[2] is the denominator of the continued fraction so far
      .p <- round(v * .q[2L])
      if (abs(v - .p / .q[2L]) <= 1e-14 * abs(v)) {
        return(.q[2L])
      }
      .y <- 1 / (.y - round(.y))
      .q <- .scaleFit(c(.q[2L], round(.y) * .q[2L] + .q[1L]))
    }
  }
  .nz <- x[x != 0]
  if (length(.nz) == 0L) {
    return(x)
  }
  .w <- .nz
  if (any(.w != round(.w))) {
    .q <- abs(vapply(.w, .den, 0))
    .w <- .scaleFit(round(.w * .q) * (Reduce(function(a, b) .scaleFit(a / .gcd(a, b) * b), .q) / .q))
  }
  x[x != 0] <- .scaleFit(.w) / Reduce(.gcd, abs(.w))
  x
}

#' Reduced row echelon form, exact: the rows are kept in whole numbers
#' @noRd
.scaleRref <- function(m) {
  for (.i in seq_len(nrow(m))) {
    m[.i, ] <- .scaleWhole(m[.i, ])
  }
  .r <- 1L
  .piv <- integer(0)
  for (.j in seq_len(ncol(m))) {
    .k <- which(m[, .j] != 0)
    .k <- .k[.k >= .r]
    if (length(.k) == 0L) {
      next
    }
    .k <- .k[which.min(abs(m[.k, .j]))]
    m[c(.r, .k), ] <- m[c(.k, .r), ]
    for (.i in setdiff(which(m[, .j] != 0), .r)) {
      .n <- .scaleWhole(c(m[.i, .j], m[.r, .j]))
      m[.i, ] <- .scaleWhole(.scaleFit(m[.i, ] * .n[2L]) - .scaleFit(m[.r, ] * .n[1L]))
    }
    .piv <- c(.piv, .j)
    .r <- .r + 1L
  }
  m <- m[seq_along(.piv), , drop = FALSE]
  list(m = m / m[cbind(seq_along(.piv), .piv)], piv = .piv)
}

#' What has to scale, and how
#' @param s symengine environment of `rxUiGet.loadPruneSens()`
#' @param state ODE states
#' @param dosed states that may receive a dose (amounts in the data do not scale)
#' @param rate states with an infusion whose rate is in the data (their `f()` changes its duration)
#' @return list of `state` (whose degree the expression needs, `NA`: degree 0) and `expr` (symengine)
#' @noRd
.scaleTerms <- function(s, state, dosed = state, rate = state) {
  .term <- function(x, e) if (!is.null(e)) list(list(state = x, expr = symengine::S(e)))
  .get <- function(...) get0(paste0(...), envir = s, inherits = FALSE)
  .one <- function(x) {
    .f <- .get("rx_f_", x, "_")
    c(
      .term(x, .get("rx__d_dt_", x, "__")),
      .term(x, .get("rx_", x, "_ini_0__")),
      if (x %in% dosed) {
        # a modeled rate is an amount per time: with f() of the same degree the infusion ends at the same time
        c(.term(x, if (is.null(.f)) 1 else .f), .term(x, .get("rx_rate_", x, "_")))
      },
      if (x %in% rate) .term(x, 1),
      .term(NA_character_, .get("rx_lag_", x, "_")),
      .term(NA_character_, .get("rx_alag_", x, "_")),
      .term(NA_character_, .get("rx_dur_", x, "_"))
    )
  }
  # (the last ones: times at which a condition changes)
  c(
    unlist(lapply(state, .one), recursive = FALSE),
    unlist(lapply(s$..tswVal, .term, x = NA_character_), recursive = FALSE)
  )
}

#' The equations between the degrees of a loaded model
#' @param terms `.scaleTerms()`
#' @param state ODE states
#' @return list of named coefficient vectors
#' @noRd
.scaleEquations <- function(terms, state) {
  .g <- .scaleDegrees(state)
  for (.t in terms) {
    .d <- .g$deg(.t$expr)
    if (is.na(.t$state)) {
      .g$zero(.d)
    } else {
      .g$same(list(.g$state(.t$state), .d))
    }
  }
  .g$eqs()
}

#' Does a relation hold for the model's own expressions?
#'
#' The parameters and states are multiplied as the relation says, at a few points, and every expression must follow.
#' This knows nothing of how the relation was found.  A function that is not arithmetic is replaced by one that
#' changes whenever an argument does, so a comparison has to keep both sides (`.scaleDegrees()`).
#' @param rel one relation of `.scaleRelations()`
#' @param terms `.scaleTerms()`
#' @return logical
#' @noRd
.scaleHolds <- function(rel, terms) {
  # (rxode2 writes a function of the dose record without an argument as f(NaN))
  .ex <- lapply(terms, function(.t) str2lang(gsub("\\bNaN\\b", "0", as.character(.t$expr))))
  .all <- unique(unlist(lapply(.ex, all.names)))
  .var <- unique(unlist(lapply(.ex, all.vars)))
  .math <- c("+", "-", "*", "/", "^", "(", "exp", "log", "sqrt")
  .fun <- mget(.math, envir = baseenv())
  for (.f in setdiff(.all, c(.math, .var))) {
    .fun[[.f]] <- function(...) {
      .i <- seq_len(...length())
      2 + sum(sin(c(...) * (1 + 0.3141592653589793 * .i) + .i))
    }
  }
  .c <- 1.3
  .e <- c(rel$e, stats::setNames(1, rel$drop))
  .stSe <- vapply(names(rel$D), function(.x) rxode2::rxToSE(.x), "")
  .deg <- vapply(terms, function(.t) if (is.na(.t$state)) 0 else rel$D[[.t$state]], 0)
  .ok <- rep(NA, length(terms))
  for (.k in 1:4) {
    # (spread points that leave the random numbers of the session alone)
    .v <- 0.3 + 1.4 * ((seq_along(.var) * 0.6180339887498949 + .k * 0.7548776662466927) %% 1)
    # (states and covariates over some orders of magnitude, so that a small coefficient shows)
    .big <- !grepl("^(THETA|ETA)_[0-9]+_$", .var)
    .v[.big] <- .v[.big] * c(1, 1e2, 1e-2, 1e4)[.k]
    .v <- stats::setNames(as.list(.v), .var)
    .w <- .v
    for (.p in intersect(names(.e), .var)) {
      .w[[.p]] <- if (.p %in% rel$factor) .v[[.p]] * .c^.e[[.p]] else .v[[.p]] + .e[[.p]] * log(.c)
    }
    for (.x in which(.stSe %in% .var)) {
      .w[[.stSe[[.x]]]] <- .v[[.stSe[[.x]]]] * .c^rel$D[[.x]]
    }
    .at <- function(v) {
      .env <- list2env(c(.fun, v), parent = emptyenv())
      vapply(.ex, function(.i) suppressWarnings(as.numeric(eval(.i, .env))), 0)
    }
    .a <- .at(.v) * .c^.deg
    .b <- .at(.w)
    .n <- is.finite(.a) & is.finite(.b)
    .ok[.n] <- !(.ok[.n] %in% FALSE) & abs(.a[.n] - .b[.n]) <= 1e-10 * abs(.a[.n])
  }
  all(.ok %in% TRUE)
}

#' The scale relations among a set of directions
#'
#' @param eqs `.scaleEquations()`
#' @param state ODE states
#' @param vars directions (`ETA_i_`, `THETA_j_`)
#' @param weight how much a dropped direction saves (named by `vars`); the largest is dropped first
#' @param positive thetas with a lower bound above 0 (to drop one that enters as a factor is to divide by it)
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
  # thetas first (the second-order grid has no theta-theta pairs): those that need no division, then factors, those
  # that may be 0 last
  .un <- .un[order(!.isT, names(.un) %in% setdiff(.fac, positive), names(.un) %in% .fac, .w)]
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

#' Which states the fit's data dose, and which by an infusion with a rate
#'
#' Read from the records the solve gets (`etTrans()` with the model of the fit's own translation), so every way to
#' write a dose is what rxode2 makes of it.
#' @param ui rxode2 ui
#' @param data fit data
#' @param rateKind kinds of infusion in `rate` (1: fixed rate, 2: fixed duration)
#' @return list of `cmt` and `rate` (names of states; `NA`: a compartment that is no state), `NULL` when the data
#'   could not be translated (then every state may be dosed with a rate)
#' @noRd
.scaleSensDosed <- function(ui, data, rateKind = 1:2) {
  .ev <- tryCatch(
    suppressWarnings(suppressMessages({
      .in <- .foceiTransInput(ui, as.data.frame(data))
      unique(as.data.frame(rxode2::etTrans(.in$data, .in$mod, addCmt = TRUE, dropUnits = TRUE, allTimeVar = TRUE))$EVID)
    })),
    error = function(e) NULL
  )
  if (is.null(.ev) || anyNA(.ev) || any(.ev < 0)) {
    return(NULL)
  }
  # classic codes: compartment (hundreds and 1e5), kind of infusion (1e4)
  .ev <- .ev[.ev >= 100]
  .st <- rxode2::rxModelVars(ui)$state
  .cmt <- .st[(.ev %/% 100) %% 100 + 100 * (.ev %/% 1e5)]
  # (kind 0 with 40 at the end: a constant infusion at steady state, its rate in AMT)
  .inf <- (.ev %/% 1e4) %% 10
  list(cmt = unique(.cmt), rate = unique(.cmt[.inf %in% rateKind | (.inf == 0 & .ev %% 100 == 40)]))
}

#' Thetas with a lower bound above 0
#' @noRd
.scaleSensPositive <- function(ui) {
  .ini <- ui$iniDf
  .w <- which(!is.na(.ini$ntheta) & .ini$lower > 0)
  if (length(.w)) paste0("THETA_", .ini$ntheta[.w], "_")
}

#' What decides the relations besides the model: part of the model digest
#' @noRd
.scaleSensDigest <- function(ui) {
  if (isTRUE(rxode2::rxGetControl(ui, "sensScale", FALSE))) {
    .d <- rxode2::rxGetControl(ui, "sensScaleDosed", NULL)
    c("sensScale", is.null(.d), paste("dose", .d$cmt), paste("rate", .d$rate), .scaleSensPositive(ui))
  }
}

#' Does the fit difference parameters whose sensitivity states miss the dose jumps (`eventSens = "fd"`)?
#'
#' Those states are integrated but not read, so no other direction may be computed from them.
#' @param s symengine environment of `rxUiGet.loadPruneSens()`
#' @param ui rxode2 ui
#' @return logical
#' @noRd
.scaleSensDifferenced <- function(s, ui) {
  if (identical(rxode2::rxGetControl(ui, "eventSens", "jump"), "jump")) {
    return(FALSE)
  }
  .read <- unlist(lapply(.foceiAnalyticDoseVars(s), function(.v) {
    as.character(symengine::free_symbols(symengine::S(get(.v, envir = s))))
  }))
  any(grepl("^(THETA|ETA)_[0-9]+_$", .read))
}

#' Did `sensScale` leave an inner model no sensitivity to integrate (so it needs no dose jumps)?
#' @param model the inner model
#' @param control fit control
#' @return logical
#' @noRd
.scaleSensNoneLeft <- function(model, control) {
  isTRUE(control$sensScale) && !any(startsWith(rxode2::rxModelVars(model)$state, "rx__sens_"))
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
  # the sensitivities of a delay() carry their own histories, a time that moves with a parameter (mtime() or a
  # comparison with t) its own jumps; evid_() doses from the model
  .no <- function(why, then = "integrating every sensitivity") {
    .foceiDecline(ui, "sensScale", why, paste0("sensScale: ", why, "; ", then))
    NULL
  }
  if (
    length(s$..delayedStates) ||
      length(s$..mtimeOrd) ||
      length(s$..mtimeVars) ||
      any(grepl("^(THETA|ETA)_", unlist(lapply(s$..tswVal, function(.e) as.character(symengine::free_symbols(.e)))))) ||
      .modelDoseOwn(ui)
  ) {
    return(.no("a model with delay(), mtime(), evid_() or a condition at an estimated time is not covered"))
  }
  if (.scaleSensDifferenced(s, ui)) {
    return(.no("parameters of f(), alag(), rate() or dur() are finite-differenced in this fit"))
  }
  .st <- rxode2::rxStateOde(s)
  if (length(.st) == 0L) {
    return(NULL)
  }
  .dosed <- rxode2::rxGetControl(ui, "sensScaleDosed", NULL)
  if (is.null(.dosed)) {
    .dosed <- list(cmt = .st, rate = .st)
  }
  if (anyNA(.dosed$cmt)) {
    return(.no("a dose goes to a compartment without an equation"))
  }
  .terms <- .scaleTerms(s, .st, .dosed$cmt, .dosed$rate)
  .eqs <- tryCatch(.scaleEquations(.terms, .st), error = function(e) conditionMessage(e))
  if (is.character(.eqs)) {
    return(.no(.eqs))
  }
  list(
    eqs = .eqs,
    terms = .terms,
    state = .st,
    positive = .scaleSensPositive(ui),
    decline = .no
  )
}

#' The relations used by one set of directions (the same set at every order of a model)
#' @noRd
.scaleSensRel <- function(s, vars) {
  .sc <- s$..scaleSens
  if (is.null(.sc)) {
    return(list())
  }
  .key <- paste(sort(vars), collapse = " ")
  if (is.null(s$..scaleRel[[.key]])) {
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
    .rel <- tryCatch(.scaleRelations(.sc$eqs, .st, vars, .w, .sc$positive), error = function(e) conditionMessage(e))
    if (is.character(.rel)) {
      .sc$decline(.rel)
      .rel <- list()
    }
    .ok <- vapply(.rel, function(.r) tryCatch(.scaleHolds(.r, .sc$terms), error = function(e) FALSE), NA)
    if (!all(.ok)) {
      .sc$decline("a relation did not hold in the test of the model's equations", "it is not used")
    }
    s$..scaleRel <- c(s$..scaleRel, stats::setNames(list(.rel[.ok]), .key))
  }
  s$..scaleRel[[.key]]
}

#' Directions along which the data may not tell the thetas apart
#'
#' A scale relation read from the model (see the head of this file) is only a suspicion: priors, penalties, `ar()`,
#' other endpoints and events are not looked at.  The covariance step tests each direction on its objective.
#' @param ui rxode2 ui
#' @param data fit data
#' @param vars numbers (`ntheta`) of the thetas in the covariance
#' @return list of directions, each the two ways `up` and `down` along it, `mult` and `shift`
#'   (`theta * mult + shift`, in the order of `vars`); empty when none is read from the model, `NULL` when interrupted
#' @noRd
.scaleUnidentified <- function(ui, data, vars) {
  .find <- function() {
    s <- ui$loadPruneSens
    .st <- rxode2::rxStateOde(s)
    if (length(.st) == 0L) {
      return(list())
    }
    # (a fixed-duration infusion scales with f(), only a fixed rate does not)
    .dosed <- .scaleSensDosed(ui, data, rateKind = 1L)
    if (is.null(.dosed)) {
      .dosed <- list(cmt = .st, rate = .st)
    }
    # the prediction and the variance must not scale
    .out <- lapply(c("rx_pred_", "rx_r_"), function(.n) list(state = NA_character_, expr = get(.n, envir = s)))
    .terms <- c(.scaleTerms(s, .st, .dosed$cmt, .dosed$rate), .out)
    .vars <- paste0("THETA_", vars, "_")
    # (nothing is divided by here, so every factor counts as positive)
    .rel <- .scaleRelations(.scaleEquations(.terms, .st), .st, .vars, positive = .vars)
    lapply(.rel, function(.r) {
      .e <- c(.r$e, stats::setNames(1, .r$drop))[.vars]
      .e[is.na(.e)] <- 0
      .fac <- .vars %in% .r$factor
      .way <- function(c) list(mult = unname(ifelse(.fac, c^.e, 1)), shift = unname(ifelse(.fac, 0, .e * log(c))))
      list(up = .way(1.1), down = .way(1 / 1.1))
    })
  }
  # what cannot be read is not suspected
  # (an interrupt is handed to the covariance step, which would take the unwinding for a failure)
  tryCatch(suppressMessages(.find()), error = function(e) list(), interrupt = function(e) NULL)
}

#' The warning of a covariance that is left out because thetas cannot be told apart
#' @param names the thetas
#' @return nothing
#' @noRd
.foceiCovUnidentifiedWarn <- function(names) {
  .covWarn(paste0("no covariance: ", .covSingularWhy(list(kind = "collinear", names = names))))
  invisible()
}

#' The warning for thetas held out of a covariance because they move nothing
#' @param names the thetas
#' @return nothing
#' @noRd
.foceiCovFlatWarn <- function(names) {
  .s <- paste(utils::head(names, 3L), collapse = ", ")
  if (length(names) > 3L) {
    .s <- paste0(.s, ", +", length(names) - 3L)
  }
  .does <- if (length(names) == 1L) "does" else "do"
  .covWarn(paste0("no standard error: ", .s, " ", .does, " not change the objective"))
  invisible()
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
