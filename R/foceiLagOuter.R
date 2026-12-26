# lag()/diff() of a calculated variable in the augmented outer-gradient model
# (#2597).  The chain is the inner model's (.foceiLagSens()), carried to second
# order: every lagged variable and history call is a symbol with first- and
# second-order derivatives of its own, as a state is.

#' The lagged-variable chain of the augmented outer model
#'
#' @param s pruned sensitivity environment, after `.foceiLagIntoOde()`
#' @return `NULL` without a lagged variable, else an environment: `defs`, `rhs`
#'   and `var` (the definitions, their expressions and variable numbers), `subs(e)` (an expression
#'   with its history calls as symbols), `atoms` (list of `sym`, `pre`, the symbol and the prefix of its
#'   derivative symbols, and `var`), `zero` (derivatives known to be 0) and `txt(x)` (model text with the
#'   history calls written out)
#' @noRd
.foceiLagOuterChain <- function(s) {
  if (length(.foceiLagDefs(s)) == 0L) {
    return(NULL)
  }
  .lag <- .foceiLagSens(s, character(0), character(0), c("rx_pred_", "rx_r_"))
  .vars <- unique(.lag$defVar)
  .ret <- new.env(parent = emptyenv())
  .ret$defs <- .lag$defs
  .ret$rhs <- .lag$rhs
  .ret$var <- match(.lag$defVar, .vars)
  .ret$subs <- function(e) .lag$subs(symengine::S(e))
  .ret$zero <- character(0)
  .cur <- lapply(seq_along(.vars), function(i) list(sym = .vars[i], pre = paste0("rx_lsens_", i, "_"), var = i))
  .hist <- lapply(seq_along(.lag$calls), function(j) {
    .v <- as.character(str2lang(.lag$calls[j])[[2]])
    list(sym = paste0("rx_hist_", j, "_"), pre = paste0("rx_hsens_", j, "_"), var = match(.v, .vars))
  })
  .ret$atoms <- c(.cur, .hist)
  .ret$txt <- function(x) {
    .dir <- "((?:(?:ETA|THETA)_[0-9]+_){1,2})(?![A-Za-z0-9_.])"
    for (j in seq_along(.lag$calls)) {
      x <- gsub(paste0("\\brx_hist_", j, "_(?![A-Za-z0-9_.])"), .lag$calls[j], x, perl = TRUE)
      x <- gsub(
        paste0("\\brx_hsens_", j, "_", .dir),
        gsub("rxLagParPh", "\\1", .lag$histSens[j], fixed = TRUE),
        x,
        perl = TRUE
      )
    }
    x
  }
  .ret
}

#' The terms of a derivative that go through the lagged variables
#'
#' @param lag `.foceiLagOuterChain()`, or `NULL`
#' @param e symengine expression whose lagged variables and history calls are followed
#' @param d the direction(s) of the derivative those symbols are replaced by, pasted (`"ETA_1_"` or
#'   `"ETA_1_THETA_2_"`)
#' @return symengine expression: the sum over the symbols of `D(e, symbol)` times the symbol's derivative
#' @noRd
.foceiLagOuterTerm <- function(lag, e, d) {
  .ret <- symengine::S(0)
  .e <- symengine::S(e)
  for (.a in lag$atoms) {
    if (paste0(.a$var, "|", d) %in% lag$zero) {
      next
    }
    .ret <- .ret + symengine::D(.e, symengine::S(.a$sym)) * symengine::S(paste0(.a$pre, d))
  }
  .ret
}

#' Model lines of the lagged variables and their derivatives
#'
#' The derivatives of a definition go right before it: there they read its
#' inputs (a variable it reassigns included) as the definition does.
#' @param lag `.foceiLagOuterChain()`; the zero derivatives are recorded in it
#' @param dirs the directions
#' @param pairs list of direction pairs, each `c(p, q)` as `g2` is asked for them
#' @param g1,g2 total derivatives, `g1(e, p)` and `g2(e, p, q)`
#' @param toRx writes a symengine expression as rxode2 text
#' @return character vector of lines, before `lag$txt()`
#' @noRd
.foceiLagOuterLines <- function(lag, dirs, pairs, g1, g2, toRx) {
  .multi <- lag$var[duplicated(lag$var)]
  .lines <- character(0)
  for (k in seq_along(lag$defs)) {
    .v <- lag$var[k]
    .one <- function(d, e) {
      .txt <- toRx(e)
      # a variable defined once with a zero derivative needs no line
      if (.txt %in% c("0", "0.0", "-0") && !(.v %in% .multi)) {
        lag$zero <- c(lag$zero, paste0(.v, "|", d))
        return(character(0))
      }
      paste0("rx_lsens_", .v, "_", d, "=", .txt)
    }
    .l1 <- unlist(lapply(dirs, function(p) .one(p, g1(lag$rhs[[k]], p))))
    .l2 <- unlist(lapply(pairs, function(pq) .one(paste(pq, collapse = ""), g2(lag$rhs[[k]], pq[1L], pq[2L]))))
    # second order first: it reads the first-order values from before the definition
    .lines <- c(.lines, .l2, .l1, lag$defs[k])
  }
  .lines
}

#' Does an expression of the sensitivity environment read an estimated parameter?
#' @param s pruned sensitivity environment
#' @param nm names of its expressions
#' @param est symbols of the estimated parameters (`THETA_n_`, `ETA_n_`)
#' @return logical
#' @noRd
.foceiLagOuterReads <- function(s, nm, est) {
  any(vapply(
    nm,
    function(n) {
      .e <- get(n, envir = s) # rxFromSE() is NSE: hand it a plain variable
      any(.foceiSensVars(.e) %in% est)
    },
    logical(1)
  ))
}

#' Why the outer model cannot carry the lagged variables of a pruned model
#'
#' A record that moves with a parameter stores its value for the next `lag()`
#' at a moving time, a jump no sensitivity here has.
#' @param ui rxode2 ui
#' @return list: `why`, the reason or `NULL`; `f`, does a bioavailability read an
#'   estimated parameter (an infusion's stop then moves)
#' @noRd
.foceiLagOuterModelWhy <- function(ui) {
  .s <- ui$loadPruneSens
  .foceiLagIntoOde(.s)
  .ini <- ui$iniDf
  .th <- !is.na(.ini$ntheta)
  .errTh <- paste0("THETA_", .ini$ntheta[.th & !is.na(.ini$err)], "_")
  .est <- c(
    paste0("THETA_", .ini$ntheta[.th & !.ini$fix], "_"),
    paste0("ETA_", .ini$neta1[!.th], "_")
  )
  .defs <- .foceiLagDefs(.s)
  .vars <- unique(sub("=.*$", "", .defs))
  .dose <- .foceiAnalyticDoseVars(.s)
  .isF <- startsWith(.dose, "rx_f_")
  .ic <- ls(.s, pattern = "^rx_.*_ini_0__$", all.names = TRUE)
  .txt <- vapply(
    c(.dose, .ic),
    function(n) {
      .e <- get(n, envir = .s)
      rxode2::rxFromSE(.e)
    },
    character(1)
  )
  .toSym <- function(x) gsub("(THETA|ETA)\\[([0-9]+)\\]", "\\1_\\2_", x)
  .why <- if (.foceiLagInOde(.s)) {
    "a history value in an ODE"
  } else if (.foceiLagRefs(.txt, .vars)) {
    "a history value in a dosing modifier or an initial value"
  } else if (length(.s$..delayedStates) > 0L) {
    "a delay()"
  } else if (.foceiLagRefs(.toSym(.mtimeLinesStr(.s)), .est)) {
    "an estimated event time"
  } else if (.foceiLagOuterReads(.s, .dose[!.isF], .est)) {
    "an estimated alag(), rate() or dur()"
  } else if (length(.errTh) > 0L && .foceiLagRefs(.toSym(.defs), .errTh)) {
    "a residual-error parameter in a lagged variable"
  }
  list(why = .why, f = .foceiLagOuterReads(.s, .dose[.isF], .est))
}

#' Can the data hold an infusion?
#' @param ui rxode2 ui
#' @param data the fit's data
#' @return logical; `TRUE` when it cannot be told
#' @noRd
.foceiLagOuterInfusion <- function(ui, data) {
  .k <- tryCatch(.foceiAdjointDoseKinds(data), error = function(e) NULL)
  .split <- vapply(ui$lstExpr, function(e) grepl("^split[A-Za-z]*Infusion", deparse1(e)), logical(1))
  is.null(.k) || isTRUE(.k$infDur) || isTRUE(.k$infRate) || any(.split)
}

#' Why the analytic outer gradient does not take a model with lagged variables
#'
#' @param ui rxode2 ui
#' @param caller `.analyticGradCaller(ui)`; only the FOCEi family's gradient is served
#' @param data the fit's data, or `NULL` when the control stage already checked it
#' @return the reason, or `NULL` when it is served (or the model has no lagged variable)
#' @noRd
.foceiLagOuterWhy <- function(ui, caller = "focei", data = NULL) {
  if (!.foceiUsesLagVar(ui)) {
    return(NULL)
  }
  if (!identical(caller, "focei")) {
    return("a gradient outside the FOCEi family")
  }
  if (any(ui$predDfFocei$distribution != "norm") || .nlmixr2estUiHasTte(ui)) {
    return("a log-likelihood endpoint")
  }
  if (.foceiUsesLinCmt(ui)) {
    return("linCmt()")
  }
  .key <- tryCatch(digest::digest(list(ui$lstExpr, ui$iniDf)), error = function(e) NULL)
  .m <- .nmSessionMemo("lagOuterWhyCache", .key, 16L, function() {
    tryCatch(.foceiLagOuterModelWhy(ui), error = function(e) list(why = "an unreadable model", f = FALSE))
  })
  if (!is.null(.m$why)) {
    return(.m$why)
  }
  if (.m$f && !is.null(data) && .foceiLagOuterInfusion(ui, data)) {
    return("an estimated f() of an infusion")
  }
  NULL
}
