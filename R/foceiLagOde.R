# Lagged calculated variables inside ODEs (#1176, #2309): symengine binds one to a
# bare symbol, so its definition is substituted before the sensitivity ODEs
# are derived.

#' The history calls of lagged variables in a symengine expression
#'
#' @param e symengine expression
#' @param vars lagged variable names
#' @return list of the history calls (symengine), unique by text
#' @noRd
.foceiLagHistCalls <- function(e, vars) {
  .acc <- new.env(parent = emptyenv())
  .acc$hist <- list()
  .walk <- function(e) {
    if (symengine::get_type(e) == "FunctionSymbol") {
      .a <- as.list(symengine::get_args(e))
      if (
        sub("\\(.*$", "", as.character(e)) %in% .foceiHistFn &&
          length(.a) >= 1L &&
          as.character(.a[[1]]) %in% vars
      ) {
        .acc$hist[[as.character(e)]] <- e
        return(invisible())
      }
    }
    lapply(as.list(symengine::get_args(e)), .walk)
    invisible()
  }
  .walk(e)
  unname(.acc$hist)
}

#' Put the definitions of lagged variables into the ODEs that use them
#'
#' Run before the sensitivity ODEs are derived, so they do not treat a lagged
#' variable as a constant.  A history call (`lag(v)`) is kept as it is: it
#' holds the previous record's value, and `.foceiLagOdeSens()` adds its
#' sensitivity term.  Such a model is flagged with `s$..lagOde` and its
#' sensitivities are not pruned (the prune cannot see through a history call).
#' @param s symengine environment, before `.sensEtaOrTheta()`
#' @return `s`, invisibly
#' @noRd
.foceiLagIntoOde <- function(s) {
  s$..lagOde <- FALSE
  .defs <- .foceiLagDefs(s)
  if (length(.defs) == 0L) {
    return(invisible(s))
  }
  .var <- sub("=.*$", "", .defs)
  .rhs <- sub("^[^=]*=", "", .defs)
  .ddt <- ls(s, pattern = "^rx__d_dt_.*__$", all.names = TRUE)
  .vars <- unique(.var)
  # history calls stand in as placeholders while the definitions are
  # substituted: subs() would otherwise rewrite the variable inside lag(v)
  .ph <- new.env(parent = emptyenv())
  .ph$hist <- list()
  .hide <- function(e) {
    for (.h in .foceiLagHistCalls(e, .vars)) {
      .k <- match(as.character(.h), names(.ph$hist))
      if (is.na(.k)) {
        .ph$hist[[as.character(.h)]] <- .h
        .k <- length(.ph$hist)
      }
      e <- symengine::subs(e, .h, symengine::S(paste0("rx_lagode_", .k, "_")))
    }
    e
  }
  .show <- function(e) {
    for (.k in seq_along(.ph$hist)) {
      e <- symengine::subs(e, symengine::S(paste0("rx_lagode_", .k, "_")), .ph$hist[[.k]])
    }
    e
  }
  # in model order, each definition expanded through the ones before it: a
  # pruned if/else defines a variable more than once, each from the one before
  # (directly, or through an rxode2 `rx_lagv<i>_` snapshot)
  .def <- list()
  for (k in seq_along(.var)) {
    # rxToSE() is NSE: hand it a plain variable
    .txt <- .rhs[k]
    .new <- .hide(symengine::S(rxode2::rxToSE(.txt)))
    for (v in names(.def)) {
      .new <- symengine::subs(.new, symengine::S(v), .def[[v]])
    }
    .def[[.var[k]]] <- .new
  }
  for (d in .ddt) {
    .e0 <- get(d, envir = s)
    if (!inherits(.e0, "Basic")) {
      next
    }
    .e <- .hide(.e0)
    for (v in names(.def)) {
      .e <- symengine::subs(.e, symengine::S(v), .def[[v]])
    }
    .e <- .show(.e)
    assign(d, .e, envir = s)
    if (length(.foceiLagHistCalls(.e, .vars)) > 0L) {
      s$..lagOde <- TRUE
    }
    # the ODE text too: the lagged variable is defined after the ODEs
    .pre <- paste0("d/dt(", sub("^rx__d_dt_(.*)__$", "\\1", d), ")=")
    .w <- which(startsWith(s$..ddt, .pre))
    if (length(.w) == 1L && .foceiLagRefs(s$..ddt[.w], .var)) {
      s$..ddt[.w] <- paste0(.pre, rxode2::rxFromSE(.e))
    }
  }
  if (s$..lagOde) {
    s$..nmSensPrune <- FALSE
  }
  invisible(s)
}

#' Whether an ODE still uses a lagged calculated variable
#'
#' @param s symengine environment, after `.foceiLagIntoOde()`
#' @return `TRUE` when the sensitivity ODEs would treat one as a constant
#' @noRd
.foceiLagInOde <- function(s) {
  .defs <- .foceiLagDefs(s)
  .ddt <- ls(s, pattern = "^rx__d_dt_.*__$", all.names = TRUE)
  if (length(.defs) == 0L || length(.ddt) == 0L) {
    return(FALSE)
  }
  .txt <- vapply(
    .ddt,
    function(d) {
      .e <- get(d, envir = s)
      rxode2::rxFromSE(.e)
    },
    character(1)
  )
  .foceiLagRefs(.txt, unique(sub("=.*$", "", .defs)))
}

#' Whether an ODE reads a history call of a calculated variable
#'
#' Directly, or through calculated variables defined from one.
#' @param ui rxode2 UI
#' @return logical
#' @noRd
.foceiLagOdeUi <- function(ui) {
  .lhs <- tryCatch(rxode2::rxModelVars(ui)$lhs, error = function(e) character(0))
  .lst <- tryCatch(ui$lstExpr, error = function(e) NULL)
  if (length(.lhs) == 0L || length(.lst) == 0L) {
    return(FALSE)
  }
  .names <- function(e) all.names(e)
  .hist <- function(e) {
    if (!is.call(e)) {
      return(FALSE)
    }
    if (is.name(e[[1]]) && as.character(e[[1]]) %in% .foceiHistFn && length(e) >= 2L && is.name(e[[2]])) {
      return(as.character(e[[2]]) %in% .lhs)
    }
    any(vapply(as.list(e)[-1], .hist, logical(1)))
  }
  .isAssign <- function(e) is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("<-", "=")
  .isDdt <- function(e) is.call(e[[2]]) && identical(e[[2]][[1]], as.name("/"))
  .st <- new.env(parent = emptyenv())
  .st$from <- character(0) # variables defined from a history call
  .uses <- function(e) .hist(e) || any(.names(e) %in% .st$from)
  # `taint`: inside an if/else whose condition reads a history call
  .walk <- function(e, taint = FALSE) {
    if (!is.call(e)) {
      return(FALSE)
    }
    if (.isAssign(e)) {
      .r <- taint || .uses(e[[3]])
      if (.isDdt(e)) {
        return(.r)
      }
      if (.r && is.name(e[[2]])) {
        .st$from <- unique(c(.st$from, as.character(e[[2]])))
      }
      return(FALSE)
    }
    if (identical(e[[1]], as.name("if"))) {
      taint <- taint || .uses(e[[2]])
      return(any(vapply(as.list(e)[-(1:2)], .walk, logical(1), taint = taint)))
    }
    any(vapply(as.list(e)[-1], .walk, logical(1), taint = taint))
  }
  any(vapply(.lst, .walk, logical(1)))
}
