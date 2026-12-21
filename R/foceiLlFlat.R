#' The `rx_llflat_<dir>_` guards of a log-density (#2228)
#'
#' rxode2 evaluates `log(0)`, `x/0` and `0^-n` with a protected constant, so on a row that hits one
#' the value can stop moving with the parameters while its generated derivatives do not (symengine
#' cancels factors that the protection freezes).  The guard of direction `p` is nonzero on such a row
#' when the value does not move along `p` either: evaluated again at `p + h`, `h = 1e-4 (1 + |p|)` (and the
#' states at `s + h ds/dp`), it is unchanged.  The estimation then takes every derivative along `p` as zero.
#' A row whose value still moves (another term, or a coefficient of the protected one) keeps its
#' generated derivatives.  A log-density with a `linCmt()` call gets no guards.  A lagged value
#' (`lag()`, a `tte()` endpoint's carried hazard) steps along its `rx_lsens_` sensitivity.
#' @param pred symengine log-density
#' @param value name of the model's output holding `pred` (`rx_pred_`, `rx_predf_`)
#' @param dirs direction symbols (`ETA_1_`, `THETA_2_`, ...)
#' @param states names of the model's states
#' @param sens function(state, dir) giving the symengine sensitivity of the state along the direction
#' @param toRx converts a symengine expression to rxode2 text
#' @param lag the model's `.foceiLagSens()` list, or `NULL` when no value is lagged
#' @return the guard lines (a suppressed `rx_llhit_` then one `rx_llflat_<dir>_` per direction), or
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
  if (grepl("linCmt", symengine::get_str(pred), fixed = TRUE)) {
    return(character(0))
  }
  .moving <- states
  .txt <- function(e, d) toRx(e)
  if (!is.null(lag)) {
    # a history call is a symbol here, so stepping its variable leaves the call alone
    pred <- lag$hist(pred)
    .hist <- paste0("rx_hist_", seq_len(lag$nHist), "_")
    .moving <- c(states, lag$vars, .hist)
    .txt <- lag$txt
  }
  .terms <- unique(.foceiLlFlatTerms(pred, character(0), .moving, function(e) .txt(e, "")))
  if (!length(.terms) || !length(dirs)) {
    return(character(0))
  }
  .flag <- vapply(
    dirs,
    function(.d) {
      # relative to the direction's value: a theta on a large natural scale still moves the row
      .h <- symengine::S(.foceiLlFlatStep) * (1 + abs(symengine::S(.d)))
      .p <- symengine::subs(pred, symengine::S(.d), symengine::S(.d) + .h)
      for (.st in states) {
        .p <- symengine::subs(.p, symengine::S(.st), symengine::S(.st) + .h * symengine::S(sens(.st, .d)))
      }
      if (!is.null(lag)) {
        for (.i in seq_along(lag$vars)) {
          .v <- symengine::S(lag$vars[.i])
          .p <- symengine::subs(.p, .v, .v + .h * symengine::S(paste0("rx_lsens_", .i, "_", .d)))
        }
        for (.j in seq_along(.hist)) {
          .v <- symengine::S(.hist[.j])
          .p <- symengine::subs(.p, .v, .v + .h * symengine::S(paste0("rx_hsens_", .j, "_")))
        }
      }
      paste0(
        "rx_llflat_",
        .d,
        "_=(rx_llhit_>0)*(abs(",
        .txt(.p, .d),
        "-",
        value,
        ")<=",
        .foceiLlFlatTol,
        "*(1+abs(",
        value,
        ")))"
      )
    },
    character(1)
  )
  c(paste0("rx_llhit_~", paste(.terms, collapse = "+")), unname(.flag))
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
