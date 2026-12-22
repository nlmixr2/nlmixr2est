#' The `rx_llflat_<dir>_` guards of a log-density (#2228)
#'
#' rxode2 evaluates `log(0)`, `x/0` and `0^-n` with a protected constant, so on a row that hits one
#' the value can stop moving with the parameters while its generated derivatives do not (symengine
#' cancels factors that the protection freezes).  The guard of direction `p` is nonzero on such a row
#' when the value does not move along `p` either: evaluated again at `p + h`, `h = 1e-4 (1 + |p|)` (and the
#' states at `s + h ds/dp`), it is unchanged.  The estimation then takes every derivative along `p` as zero.
#' A row whose value still moves (another term, or a coefficient of the protected one) keeps its
#' generated derivatives, from which `.foceiLlMask()` leaves out the frozen operands (#2253).  A log-density
#' with a `linCmt()` call gets no guards, only that mask.  A lagged value
#' (`lag()`, a `tte()` endpoint's carried hazard) steps along its sensitivity, guarded the same way.
#' @param pred symengine log-density
#' @param value name of the model's output holding `pred` (`rx_pred_`, `rx_predf_`)
#' @param dirs direction symbols (`ETA_1_`, `THETA_2_`, ...)
#' @param states names of the model's states
#' @param sens function(state, dir) giving the symengine sensitivity of the state along the direction
#' @param toRx converts a symengine expression to rxode2 text
#' @param lag the model's `.foceiLagSens()` list, or `NULL` when no value is lagged
#' @return the guard lines (the lagged variables' own, a suppressed `rx_llhit_`, then one `rx_llflat_<dir>_`
#'   per direction), or
#'   `character(0)` when no operand can hit the protection
#' @noRd
.foceiLlFlatLines <- function(
  pred,
  value,
  dirs,
  states,
  sens,
  toRx = function(e) rxode2::rxFromSE(e),
  lag = NULL
) {
  pred <- symengine::S(pred)
  # a probe cannot call linCmt() again: its sensitivity carry reads the concentration once
  if (grepl("linCmt", symengine::get_str(pred), fixed = TRUE) || !length(dirs)) {
    return(character(0))
  }
  .lv <- .foceiLlFlatLag(lag, toRx, states)
  if (is.null(.lv)) {
    return(character(0))
  }
  # a history call is a symbol here, so stepping its variable leaves the call alone
  pred <- .lv$lag$hist(pred)
  .terms <- unique(c(.foceiLlFlatTerms(pred, character(0), .lv$moving, function(e) .lv$text(e, "")), .lv$refs(pred)))
  if (!length(.terms)) {
    return(character(0))
  }
  .flag <- vapply(
    dirs,
    function(.d) {
      paste0(
        "rx_llflat_",
        .d,
        "_=",
        .foceiLlFlatTest("rx_llhit_", .lv$text(.lv$probe(pred, .d, states, sens), .d), value)
      )
    },
    character(1)
  )
  c(.lv$lines(dirs, states, sens), paste0("rx_llhit_~", paste(.terms, collapse = "+")), unname(.flag))
}

#' The test that a protected value did not move: hit, and unchanged at the probe
#' @param hit name of the hit sum
#' @param probe rxode2 text of the value at the probe
#' @param value name of the value
#' @return rxode2 text
#' @noRd
.foceiLlFlatTest <- function(hit, probe, value) {
  paste0("(", hit, ">0)*(abs(", probe, "-", value, ")<=", .foceiLlFlatTol, "*(1+abs(", value, ")))")
}

#' The lagged values of a guarded log-density
#'
#' A lagged variable whose own definition can hit the protection gets its hit sum `rx_llhitv_<i>_` and
#' steps by `rx_llstepv_<i>_<dir>_`, its sensitivity, zeroed where its value did not move; any other
#' steps by its sensitivity `rx_lsens_<i>_<dir>`.  A history call steps by the same call of the step.
#' A variable defined more than once (rxode2 chains its definitions through `rx_lagv<n>_` snapshots)
#' gets these lines per definition, in model order, each tested against that definition's own value.
#' @param lag `.foceiLagSens()` list, or `NULL`
#' @inheritParams .foceiLlFlatLines
#' @return `NULL` (no guards: a definition reads its own variable's current value), else a list with `lag`,
#'   `moving` (the operands that can hit), `text(e, d)`, `refs(e)` (the hits of the lagged values `e`
#'   reads), `probe(e, d, states, sens)` and `lines(dirs, states, sens)` (the variables' own guards)
#' @noRd
.foceiLlFlatLag <- function(lag, toRx, states) {
  if (is.null(lag)) {
    lag <- list(
      vars = character(0),
      nHist = 0L,
      hist = function(e) e,
      txt = function(e, p) toRx(e),
      defVar = integer(0),
      rhs = list(),
      histVar = integer(0)
    )
  }
  .n <- length(lag$vars)
  .hist <- sprintf("rx_hist_%d_", seq_len(lag$nHist))
  .moving <- c(states, lag$vars, .hist)
  .hitName <- function(i) sprintf("rx_llhitv_%d_", i)
  .sy <- function(e) vapply(symengine::free_symbols(e), symengine::get_str, "")
  .env <- new.env(parent = emptyenv())
  .env$hit <- rep(FALSE, .n)
  # the hit of a history call: the history of the hit (a diff()'s lagged part) and, for a variable
  # already defined at `k` (a definition can read its own or a later variable's history), the current hit
  .histHit <- function(m, k) {
    .j <- lag$histVar[m]
    .e <- str2lang(lag$histOf(m, .hitName(.j)))
    .f <- as.character(.e[[1]])
    if (.f %in% c("diff", "diff0")) {
      .e[[1]] <- as.name(sub("diff", "lag", .f, fixed = TRUE))
    }
    .r <- paste0(deparse1(.e), "^2")
    if (is.null(k) || (match(.j, lag$defVar) < k && lag$defVar[k] != .j)) {
      .r <- paste0(.hitName(.j), "+", .r)
    }
    .r
  }
  .refs <- function(e, k = NULL) {
    .s <- .sy(e)
    .v <- which(lag$vars %in% .s & .env$hit)
    .m <- which(.hist %in% .s & .env$hit[lag$histVar])
    c(.hitName(.v), vapply(.m, .histHit, "", k = k))
  }
  .step <- function(i, d) {
    if (.env$hit[i]) paste0("rx_llstepv_", i, "_", d, "_") else paste0("rx_lsens_", i, "_", d)
  }
  .text <- function(e, d) {
    .t <- lag$txt(e, d)
    for (.m in seq_along(.hist)) {
      .t <- gsub(
        paste0("\\brx_llhs_", .m, "_(?![A-Za-z0-9_.])"),
        lag$histOf(.m, .step(lag$histVar[.m], d)),
        .t,
        perl = TRUE
      )
    }
    .t
  }
  .terms <- function(k) {
    c(.foceiLlFlatTerms(lag$rhs[[k]], character(0), .moving, function(e) .text(e, "")), .refs(lag$rhs[[k]], k))
  }
  # which variables can hit, through their own operands or a lagged value they read
  repeat {
    .old <- .env$hit
    for (.k in seq_along(lag$defVar)) {
      if (length(.terms(.k))) .env$hit[lag$defVar[.k]] <- TRUE
    }
    if (identical(.old, .env$hit)) break
  }
  .multi <- tabulate(lag$defVar, .n) > 1L
  # a later definition reads a snapshot, never its own variable; anything else has no guards
  .selfRead <- vapply(
    seq_along(lag$defVar),
    function(k) .multi[lag$defVar[k]] && lag$vars[lag$defVar[k]] %in% .sy(lag$rhs[[k]]),
    logical(1)
  )
  if (any(.selfRead & .env$hit[lag$defVar])) {
    return(NULL)
  }
  .probe <- function(e, d, states, sens) {
    # relative to the direction's value: a theta on a large natural scale still moves the row
    .h <- symengine::S(.foceiLlFlatStep) * (1 + abs(symengine::S(d)))
    .p <- symengine::subs(e, symengine::S(d), symengine::S(d) + .h)
    for (.st in states) {
      .p <- symengine::subs(.p, symengine::S(.st), symengine::S(.st) + .h * symengine::S(sens(.st, d)))
    }
    for (.i in seq_len(.n)) {
      .v <- symengine::S(lag$vars[.i])
      .p <- symengine::subs(.p, .v, .v + .h * symengine::S(.step(.i, d)))
    }
    for (.m in seq_along(.hist)) {
      .v <- symengine::S(.hist[.m])
      .p <- symengine::subs(.p, .v, .v + .h * symengine::S(paste0("rx_llhs_", .m, "_")))
    }
    .p
  }
  # the lines of definition k: its hit, then its step along each direction
  .defLines <- function(k, dirs, states, sens) {
    .i <- lag$defVar[k]
    .hit <- .hitName(.i)
    .rhs <- lag$rhs[[k]]
    .dRhs <- if (is.null(lag$rhsMask)) .rhs else lag$rhsMask[[k]]
    .src <- match(symengine::get_str(.rhs), lag$vars)
    if (!is.na(.src)) {
      # a snapshot copies the hit and step of the variable it reads
      return(c(
        paste0(.hit, "=", if (.env$hit[.src]) .hitName(.src) else "0"),
        vapply(dirs, function(d) paste0(.step(.i, d), "=", .step(.src, d)), "", USE.NAMES = FALSE)
      ))
    }
    .t <- .terms(k)
    # the last definition holds the variable's value and sensitivity; an earlier one its own
    .last <- k == max(which(lag$defVar == .i))
    .value <- if (.last) lag$vars[.i] else paste0("(", .text(.rhs, ""), ")")
    c(
      paste0(.hit, "=", if (length(.t)) paste(.t, collapse = "+") else "0"),
      vapply(
        dirs,
        function(d) {
          .sens <- if (.last) paste0("rx_lsens_", .i, "_", d) else paste0("(", lag$txt(lag$dfe(.dRhs, d), d), ")")
          paste0(
            .step(.i, d),
            "=",
            .sens,
            "*(1-",
            .foceiLlFlatTest(.hit, .text(.probe(.rhs, d, states, sens), d), .value),
            ")"
          )
        },
        "",
        USE.NAMES = FALSE
      )
    )
  }
  .lines <- function(dirs, states, sens) {
    unlist(lapply(which(.env$hit[lag$defVar]), .defLines, dirs = dirs, states = states, sens = sens))
  }
  list(lag = lag, moving = .moving, text = .text, refs = .refs, probe = .probe, lines = .lines)
}

# the step of the direction probe and the relative change the value must stay within
.foceiLlFlatStep <- 1e-4
.foceiLlFlatTol <- 1e-12

#' Is the inner `rx_pred_` a log-density, so it gets the `rx_llflat_` guards?
#' @param ui model UI
#' @param build also take the llik-forced build (all endpoints written as log-densities)
#' @param gauss the Gaussian spellings, whose prediction is not a log-density unless `build`
#' @return logical
#' @noRd
.foceiLlFlatOn <- function(ui, build = TRUE, gauss = "norm") {
  (build && isTRUE(.getRxPredLlikOption())) ||
    isTRUE(tryCatch(any(!(as.character(ui$predDfFocei$distribution) %in% gauss)), error = function(e) FALSE))
}

#' The inner (and 2nd-order) model's guard lines: one per eta
#' @param s symengine environment of the inner model
#' @return character vector of lines
#' @noRd
.foceiLlFlatInner <- function(s) {
  if (!isTRUE(s$..llFlatOn) || is.null(s$..maxEta) || s$..maxEta < 1L) {
    return(character(0))
  }
  # a lagged value steps along its eta sensitivity; an ar() residual's has none
  if (any(startsWith(as.character(s$..laggedVars), "rx_ar"))) {
    return(character(0))
  }
  .foceiLlFlatLines(
    get("rx_pred_", envir = s),
    "rx_pred_",
    paste0("ETA_", seq_len(s$..maxEta), "_"),
    .rxode2stateOdeNoOutput(s),
    function(.st, .d) .nmSensSym(s, paste0("rx__sens_", .st, "_BY_", .d, "__")),
    lag = s$..lagEta
  )
}

#' Does a symengine expression read a parameter or a state?
#' @param e symengine expression
#' @param states names of the model's states
#' @return logical
#' @noRd
.foceiLlFlatMoves <- function(e, states) {
  .sy <- vapply(symengine::free_symbols(e), symengine::get_str, "")
  any(grepl("^(THETA|ETA)_[0-9]+_$", .sy) | startsWith(.sy, "rx__sens_") | .sy %in% states)
}

#' The protected-operand tests of one symengine expression
#'
#' A `log()` argument `<= 0` or a negative power's base `== 0`, for operands that read a parameter or
#' a state; an `rxEq(CMT, c)` factor restricts the operands it multiplies to its endpoint's rows.
#' @param e symengine expression
#' @param cond rxode2 text of the endpoint indicators that multiply `e`
#' @inheritParams .foceiLlFlatLines
#' @return character vector of tests
#' @noRd
.foceiLlFlatTerms <- function(e, cond, states, toRx) {
  .t <- symengine::get_type(e)
  if (.t %in% c("Symbol", "Integer", "RealDouble", "Rational", "Constant")) {
    return(character(0))
  }
  .a <- as.list(symengine::get_args(e))
  .term <- function(test) paste(c(cond, test), collapse = "*")
  .out <- character(0)
  if (.t == "Mul") {
    .ind <- vapply(
      .a,
      function(.x) symengine::get_type(.x) == "FunctionSymbol" && startsWith(symengine::get_str(.x), "rxEq("),
      logical(1)
    )
    cond <- c(cond, vapply(.a[.ind], toRx, ""))
    .a <- .a[!.ind]
  } else if (.t == "Log" && .foceiLlFlatMoves(.a[[1]], states)) {
    .out <- .term(paste0("(", toRx(.a[[1]]), "<=0)"))
  } else if (.t == "Pow" && .foceiLlFlatMoves(.a[[1]], states)) {
    .p <- .a[[2]]
    .b <- paste0("(", toRx(.a[[1]]), "==0)")
    if (symengine::get_type(.p) %in% c("Integer", "RealDouble", "Rational")) {
      if (as.numeric(symengine::get_str(symengine::evalf(.p))) < 0) .out <- .term(.b)
    } else {
      .out <- .term(c(.b, paste0("(", toRx(.p), "<0)")))
    }
  }
  c(.out, unlist(lapply(.a, .foceiLlFlatTerms, cond = cond, states = states, toRx = toRx)))
}
