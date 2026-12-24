# A modeled alag()/f() on a linCmt() compartment moves/scales the DOSE that
# feeds the closed-form solution -- it never appears among linCmtB()'s
# algebraic arguments (p1/v1/ka/...), so ordinary symengine differentiation of
# rx_pred_ (and anything built from it, e.g. rx_r_) is structurally blind to
# it: d(rx_pred_)/d(eta_lag) comes out 0 even though the true gradient is not.
# rxode2/rxode2#1235 added linCmtB(which1=-3) precisely for this: the
# derivative of the linear-system solution wrt a delay applied to every dose.
# This file adds the missing chain-rule term back into the FOCEi eta gradient
# (rx__sens_rx_pred__BY_ETA_*___ / rx__sens_rx_r__BY_ETA_*___), issue #920.
#
# An eta inside a linCmt() initial amount, cmt(0), adds
# d(A0_q)/d(eta) * linCmtB(which1=-11): the amounts are linear in A0
# (rxode2/rxode2#1843).
#
# Bioavailability needs no new linCmtB() mode: the system is linear in dose
# amount, so d(pred)/dF = pred/F exactly; only the dF/d(eta) chain-rule factor
# is new.
#
# Scope: the ETA-driven inner-model gradient only (rxUiGet.foceiHdEta /
# rxUiGet.foceiEnv, used by FOCEI/FOCE/EBE). A THETA that drives alag/F without
# going through an ETA needs no correction here (it does not enter the eta
# gradient). The combined eta+theta build (`combSens`, #958) and the fast=TRUE
# analytic 2nd-order Hessian (`.foceiAddHdEta2`) are NOT covered -- known gap,
# left as a follow-up; `fast=TRUE`'s analytic AUGMENTED outer gradient already
# declines linCmt() models entirely (`foceiGradAnalytic.R`), so it is unaffected.
#
# The correction is emitted PER COMPARTMENT, using rxode2's per-origin
# decomposition of the linCmt() amounts (rxode2/rxode2#1119 part B):
# `linCmtB(which1=-9)` is the derivative wrt a delay on ONE compartment's
# doses, and `linCmtB(which1=-10)` returns the part of the prediction that
# arrived through one compartment, so d(pred)/dF_q = A^(q)/F_q. That is what
# makes a mixed-route regimen -- a modeled alag()/f() on an oral depot
# alongside an unlagged, unscaled IV dose into central, exactly the paired
# design bioavailability is usually estimated from -- come out right.
# `which1=-3` (one delay shared by every dose) and `pred/F` (all of `pred`
# from the F-scaled dose) are only correct when the whole regimen feeds one
# compartment, and fail SILENTLY, with a roughly constant bias, when it does
# not (rxode2/rxode2#1237); neither is used here any more, and the
# one-lagged-compartment / one-F'd-compartment restrictions they forced are
# gone with them.
#
# Remaining gap (rxode2/rxode2#1236's tail): a subject whose regimen reaches
# the lagged compartment with a STEADY-STATE INFUSION still reads `NA` -- the
# SS infusion's rate is not carried past the SS solve, so -dA/dt is not
# recoverable there. Whether a subject's regimen contains one is event-table
# data this build-time step never sees (the compiled model is cached/reused
# across datasets), so it cannot be gated per-subject here. Gated instead on
# `foceiControl(eventSens=)` -- already the documented opt-out for the
# analogous ODE jump-sensitivity feature -- so `eventSens="fd"` is the escape
# hatch for such a model.

#' Discover (linCmt compartment, driving ETA/THETA, symengine expr) for a
#' modeled alag()/f() on a linCmt() compartment
#'
#' @param s FOCEi symengine env (post `.sensEtaOrTheta`/`rxUiGet.foceiEtaS`)
#' @param lin Physical linCmt compartment names (`rxode2::.rxLinCmt()`,
#'   sensitivity-compartment names already stripped)
#' @param kind `"lag"`, `"f"`, `"rate"`, `"dur"` or `"ini"` (both `alag()` and `lag()` land on
#'   `rx_lag_<cmt>_`, both `F()` and `f()` on `rx_f_<cmt>_`, `cmt(0)` on
#'   `rx_<cmt>_ini_0__`)
#' @param etaVars ETA_i_/THETA_j_ names in gradient-column order
#' @return named list (by compartment) of `list(sym=, drivers=)`; empty list
#'   when the model has no such event-timing dependency
#' @noRd
.rxFoceiLinCmtEventRows <- function(s, lin, kind, etaVars) {
  .rows <- list()
  for (.st in lin) {
    .nm <- if (kind == "ini") paste0("rx_", .st, "_ini_0__") else paste0("rx_", kind, "_", .st, "_")
    if (!exists(.nm, envir = s, inherits = FALSE)) {
      next
    }
    .sym <- get(.nm, envir = s, inherits = FALSE)
    .free <- tryCatch(vapply(symengine::free_symbols(.sym), as.character, character(1)), error = function(e) {
      character(0)
    })
    .drv <- intersect(.free, etaVars)
    if (length(.drv) == 0L) {
      next
    }
    .rows[[.st]] <- list(sym = .sym, drivers = .drv)
  }
  .rows
}

# rxode2's which2 packing for the per-origin modes (`q*8 + out`, with `out`
# the compartment whose amount is wanted or 7 for the reported
# concentration); see RX_LINCMT_ORIGIN_W2 / RX_LINCMT_ORIGIN_CONC in
# rxode2's src/linCmt.cpp.
.rxFoceiLinCmtOriginW2 <- 8L
.rxFoceiLinCmtOriginConc <- 7L

#' Do rxode2 and rxode2lincmt carry the sensitivities to every dose parameter?
#'
#' `linCmtB(which1 = -16)`, needed for `rate()`, `dur()` and `f()` of an
#' infusion given by its rate.
#' @return logical
#' @noRd
.rxFoceiLinCmtDoseLanes <- function() {
  .f <- get0(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
  is.function(.f) && "doseSens" %in% .f()
}

#' Can every record give its own derivatives of the dose parameters?
#'
#' `linCmtB(which1 = -37)` with a negative `which2` hands `d(parameter)/d(eta)` of the record to
#' rxode2lincmt, which `which1 = -16` then reads by direction, so a covariate or an occasion in
#' `alag()`, or an additive term, may differ between the doses.
#' @return logical
#' @noRd
.rxFoceiLinCmtDoseDirs <- function() {
  .f <- get0(".linCmtCapabilities", envir = asNamespace("rxode2lincmt"), inherits = FALSE)
  is.function(.f) && "doseDirs" %in% .f()
}

#' Add the dose-parameter terms of `d(rx_pred_)/d(eta)` by direction
#'
#' One direction per eta in a dose parameter: the read of that direction.  The record's `d(parameter)/d(eta)` are
#' model lines of their own (`rx_lcDoseW<n>_`): rxode2lincmt takes them from calls made before the record's
#' `linCmt()` value call, so the inner model has to hold these lines ahead of everything that reads `linCmt()`.
#' @param doseRows `.rxFoceiLinCmtEventRows()` by kind
#' @param dirs the etas of those rows
#' @param predArgs `symengine::get_args()` of the structural call
#' @param qOf 0-based linCmt() block index by compartment
#' @param accum `function(param, term)`
#' @return the model lines
#' @noRd
.rxFoceiLinCmtDoseDirTerms <- function(doseRows, dirs, predArgs, qOf, accum) {
  for (.a in seq_along(dirs)) {
    accum(dirs[.a], .rxFoceiLinCmtOriginCall(predArgs, -16, 15L + .a))
  }
  .calls <- character(0)
  for (.kind in names(doseRows)) {
    for (.cmt in names(doseRows[[.kind]])) {
      .row <- doseRows[[.kind]][[.cmt]]
      .first <- (4L * qOf[[.cmt]] + match(.kind, c("f", "lag", "rate", "dur")) - 1L) * 16L
      for (.p in .row$drivers) {
        .d <- symengine::D(.row$sym, symengine::S(.p))
        if (paste(.d) %in% c("0", "0.0")) {
          next
        }
        .args <- predArgs[seq_len(15L)]
        .args[[6]] <- symengine::S("-37.0")
        .args[[7]] <- symengine::S(sprintf("%.1f", -1 - .first - (match(.p, dirs) - 1L)))
        .args[[11]] <- .d
        .calls <- c(.calls, .foceiEcSe(do.call(symengine::Function("linCmtB"), as.list(.args))))
      }
    }
  }
  paste0("rx_lcDoseW", seq_along(.calls), "_~", .calls, recycle0 = TRUE)
}

#' Build a per-origin `linCmtB()` call from the model's own structural
#' `rx_pred_` call
#'
#' Reuses every argument of the structural linCmtB() call (pointer, time,
#' linCmt/ncmt/oral0, trans, p1..ka) so the shape always matches what
#' `rx_pred_` already solves; only `which1`/`which2` change.  The output the
#' structural call asks for carries over: a reported concentration
#' (structural `which2 = -1`) becomes `RX_LINCMT_ORIGIN_CONC`, an
#' amount-in-compartment (structural `which1`) stays that compartment index.
#'
#' @param predArgs `symengine::get_args()` of the structural `rx_pred_` call
#' @param which1 `-9` (per-compartment dose-time) or `-10` (per-compartment
#'   amounts, the bioavailability chain-rule factor)
#' @param q linCmt() block index of the origin compartment (0-based, depot
#'   first when oral)
#' @return symengine `linCmtB()` FunctionSymbol call
#' @noRd
.rxFoceiLinCmtOriginCall <- function(predArgs, which1, q) {
  # a trailing lag argument is solve-ignored and has no derivative for these reads
  .args <- predArgs[seq_len(min(length(predArgs), 15L))]
  .origWhich1 <- .args[[6]]
  .origWhich2 <- .args[[7]]
  .isConc <- isTRUE(all.equal(as.numeric(.origWhich2), -1))
  .out <- if (.isConc) .rxFoceiLinCmtOriginConc else as.numeric(.origWhich1)
  .args[[6]] <- symengine::S(sprintf("%.1f", which1))
  .args[[7]] <- symengine::S(sprintf("%.1f", q * .rxFoceiLinCmtOriginW2 + .out))
  do.call(symengine::Function("linCmtB"), as.list(.args))
}

#' Extra d(rx_pred_)/d(eta) terms from a modeled alag()/f() on a linCmt()
#' compartment (the moving-boundary contribution ordinary symengine
#' differentiation of `rx_pred_` cannot see)
#'
#' Every lagged and every F'd linCmt() compartment contributes its own term,
#' read off rxode2's per-origin decomposition of the amounts, so a model may
#' lag or scale as many of them as it likes.  An eta inside a `cmt(0)`
#' initial amount adds its `which1 = -11` term the same way.  One upstream
#' precondition gates the alag()/f() terms: `foceiControl(eventSens="fd")`
#' skips them (a steady-state infusion into the lagged compartment reads `NA`,
#' and this build-time step has no per-subject event data to gate on more
#' precisely).
#'
#' @param x list(rxUi)
#' @param s symengine env with `rx_pred_` and (when present) `rx_lag_<cmt>_`/
#'   `rx_f_<cmt>_`/`rx_<cmt>_ini_0__` loaded
#' @param etaVars ETA_i_/THETA_j_ names in gradient-column order
#' @return named list, param -> symengine addition to `d(rx_pred_)/d(param)`;
#'   `NULL` when nothing needs correcting
#' @noRd
.rxFoceiLinCmtEventPredExtra <- function(x, s, etaVars) {
  .ui <- x[[1]]
  if (rxode2::.rxLinNcmt(.ui)["numLin"] <= 0L) {
    return(NULL)
  }
  if (!exists("rx_pred_", envir = s, inherits = FALSE)) {
    return(NULL)
  }
  .pred <- get("rx_pred_", envir = s, inherits = FALSE)
  # The terms are derivatives of the linCmt() call itself.  rx_pred_ is that
  # call for an add()/prop() endpoint; an ll() or other generalized endpoint
  # embeds it in a log-density, where it is found by value and the terms are
  # chained through d(rx_pred_)/d(call) below -- without that they were
  # silently missing and the eta driving f()/alag() had a zero gradient.
  .call <- .rxFoceiLinCmtEventCall(s, .pred)
  if (is.null(.call)) {
    return(NULL)
  }
  .predArgs <- symengine::get_args(.call$call)
  .lin <- rxode2::.rxLinCmt(.ui)
  .lin <- grep("^rx__sens_", .lin, value = TRUE, invert = TRUE)
  if (length(.lin) == 0L) {
    return(NULL)
  }
  # A steady-state infusion into the lagged compartment still reads NA; this
  # build-time step has no per-subject event data to gate on, so reuse the
  # existing analytic-vs-fd opt-out instead.  cmt(0) is not a dosing
  # expression, so the fd path does not cover it.
  .fd <- identical(rxode2::rxGetControl(.ui, "eventSens", "jump"), "fd")
  # f(), alag(), rate() and dur() are read alike (which1 = -16); an rxode2 or rxode2lincmt without that read
  # has -10 (times 1/F) and -9 for the first two.  A 16-argument call carries the lag itself: its derivative is
  # already in the d(rx_pred_)/d(param) rows that rxode2 differentiates.
  .lanes <- .rxFoceiLinCmtDoseLanes()
  .kinds <- if (.fd) character(0) else c("f", if (length(.predArgs) != 16L) "lag", if (.lanes) c("rate", "dur"))
  .doseRows <- lapply(stats::setNames(nm = .kinds), function(k) .rxFoceiLinCmtEventRows(s, .lin, k, etaVars))
  .iniRows <- .rxFoceiLinCmtEventRows(s, .lin, "ini", etaVars)
  if (sum(lengths(.doseRows)) + length(.iniRows) == 0L) {
    return(NULL)
  }
  # .lin is the linCmt() block order (depot first when oral), which is the
  # 0-based origin index the which2 packing takes.
  .qOf <- stats::setNames(seq_along(.lin) - 1L, .lin)
  .acc <- new.env(parent = emptyenv())
  .acc$extra <- stats::setNames(vector("list", length(etaVars)), etaVars)
  .accum <- function(param, term) {
    .acc$extra[[param]] <- if (is.null(.acc$extra[[param]])) term else .acc$extra[[param]] + term
  }
  # d(pred)/d(alag_q) = the dose-time sensitivity of compartment q's own
  # doses; d(pred)/dF_q = A^(q)/F_q, the part of pred that came through q.
  # Both are per compartment, so every lagged/F'd compartment contributes.
  .addRows <- function(rows, which1, factor, origin = function(q) q) {
    for (.cmt in names(rows)) {
      .q <- origin(.qOf[[.cmt]])
      .call <- .rxFoceiLinCmtOriginCall(.predArgs, which1, .q)
      .row <- rows[[.cmt]]
      for (.p in .row$drivers) {
        .d <- symengine::D(.row$sym, symengine::S(.p))
        if (paste(.d) %in% c("0", "0.0")) {
          next
        }
        .accum(.p, .d * factor(.call, .row$sym))
      }
    }
  }
  .dirs <- intersect(etaVars, unlist(lapply(.doseRows, function(r) lapply(r, `[[`, "drivers"))))
  if (.lanes && .rxFoceiLinCmtDoseDirs() && length(.dirs) > 0L && length(.dirs) <= 16L) {
    assign("..linCmtDoseW", .rxFoceiLinCmtDoseDirTerms(.doseRows, .dirs, .predArgs, .qOf, .accum), envir = s)
  } else if (.lanes) {
    for (.kind in .kinds) {
      # relative to each dose's own value, except the lag
      .chain <- if (.kind == "lag") function(call, sym) call else function(call, sym) call / sym
      # the kernel numbers the kinds f, lag, rate, dur within each compartment
      .k <- match(.kind, c("f", "lag", "rate", "dur")) - 1L
      .addRows(.doseRows[[.kind]], -16, .chain, function(q) 4L * q + .k)
    }
  } else if (!.fd) {
    .addRows(.doseRows$lag, -9, function(call, sym) call)
    .addRows(.doseRows$f, -10, function(call, sym) call / sym)
  }
  # the amounts are linear in the initial amounts: d(pred)/d(A0_q) is -11
  .addRows(.iniRows, -11, function(call, sym) call)
  .extra <- .acc$extra[!vapply(.acc$extra, is.null, logical(1))]
  if (length(.extra) == 0L) {
    return(NULL)
  }
  .ret <- if (.call$bare) .extra else .rxFoceiLinCmtEventChain(.pred, .call$call, .extra)
  if (is.null(.ret) || length(.ret) == 0L) {
    return(NULL)
  }
  # what a quantity embedding the call directly (rx_r_) chains through
  attr(.ret, "call") <- .call$call
  attr(.ret, "callExtra") <- .extra
  .ret
}

#' The `linCmt()` call the moving-boundary terms differentiate
#'
#' `rx_pred_` itself when it is a 15-argument `linCmtB()` call (an
#' add()/prop() endpoint, any output); otherwise the single structural value
#' call it embeds (`.rxFoceiCarryPredCall()`: an ll() or other generalized
#' endpoint).
#' @param s symengine env
#' @param pred `rx_pred_`
#' @return list(call =, bare =) or NULL when there is no such call
#' @noRd
.rxFoceiLinCmtEventCall <- function(s, pred) {
  if (identical(tryCatch(symengine::get_name(pred), error = function(e) ""), "linCmtB")) {
    if (!(length(symengine::get_args(pred)) %in% 15:16)) {
      return(NULL)
    }
    return(list(call = pred, bare = TRUE))
  }
  .pc <- .rxFoceiCarryPredCall(s)
  if (is.null(.pc)) {
    return(NULL)
  }
  list(call = .pc$call, bare = FALSE)
}

#' The linCmt() alag()/f() correction chained into `rx_pred_f_`
#'
#' An AR(1) or censored-llik endpoint also emits the structural
#' d(rx_pred_f_)/d(eta), which needs the same terms as `rx_pred_`.
#' @param s symengine env
#' @param extraPred result of `.rxFoceiLinCmtEventPredExtra()`
#' @return named list, param -> addition to d(rx_pred_f_)/d(param), or NULL
#' @noRd
.rxFoceiLinCmtEventPredFExtra <- function(s, extraPred) {
  .call <- attr(extraPred, "call")
  if (is.null(.call) || !exists("rx_pred_f_", envir = s, inherits = FALSE)) {
    return(NULL)
  }
  .rxFoceiLinCmtEventChain(
    get("rx_pred_f_", envir = s, inherits = FALSE),
    .call,
    attr(extraPred, "callExtra")
  )
}

#' Chain the linCmt() alag/f() moving-boundary correction through a
#' downstream quantity that embeds `rx_pred_`'s linCmtB() call (e.g. `rx_r_`)
#'
#' `rx_r_` is built by substituting `rx_pred_`'s full expression into its own
#' formula (e.g. `(prop.sd*rx_pred_)^2`), so the embedded linCmtB() call is a
#' literal subexpression, not a reference to the `rx_pred_` symbol --
#' `D(rx_r_, rx_pred_)` is identically 0 for a symengine model built this way.
#' `subs()` finds the structurally-identical subexpression by value, so
#' substituting it for a placeholder symbol lets `D()` recover
#' d(target)/d(pred); substituting the placeholder back gives the chain-rule
#' factor entirely in terms of the model's own symbols.  A no-op (identity)
#' when `target` IS `pred` (`rx_pred_` itself, i.e. `rxUiGet.foceiHdEta`).
#'
#' @param target symengine expression that may embed `pred`'s linCmtB() call
#' @param pred `rx_pred_` symengine expression (the embedded call to find)
#' @param extraPred named list from `.rxFoceiLinCmtEventPredExtra()`
#' @return named list, param -> d(target)/d(param) addition (nonzero entries
#'   only); `NULL` when `target` does not depend on `pred` at all
#' @noRd
.rxFoceiLinCmtEventChain <- function(target, pred, extraPred) {
  if (is.null(extraPred) || length(extraPred) == 0L) {
    return(NULL)
  }
  .ph <- symengine::S("rx__linCmtEventPh__")
  .sub <- symengine::subs(target, pred, .ph)
  .dTdPred <- symengine::D(.sub, .ph)
  if (paste(.dTdPred) %in% c("0", "0.0")) {
    return(NULL)
  }
  .dTdPred <- symengine::subs(.dTdPred, .ph, pred)
  lapply(extraPred, function(.e) .dTdPred * .e)
}
