# Theta-side linCmt() sensitivity carry for the nlm family and nls (#1003).
#
# The carry (foceiLinCmtCarry.R) is direction-agnostic: a pair is a linCmt()
# slot (and/or event channel) times a direction symbol, and rxode2's
# which1=-5/-6/-7/-8 sentinels never look at what the direction is.  The
# FOCEi-family hook drives it with ETA_n_ directions; the population
# methods that request d(pred)/d(THETA_k_) symbolically (rxUiGet.nlmHdTheta,
# rxUiGet.nlsHdTheta) suffer the same conflation for a theta on a
# covariate-driven parameter and drive it here with THETA_k_ directions.
#
# Unlike the FOCEi inner model, these methods' rx_pred_ is not a bare
# linCmtB() call: the nlm family wraps the concentration in a
# log-likelihood (-llikNorm(DV, linCmtB(...), sd)).  The single linCmtB()
# call is therefore factored out as its own intermediate, rx_lcConc_, and
#
#   d(rx_pred_)/d(THETA_k_) = d(outer)/d(rx_lcConc_) * d(rx_lcConc_)/d(THETA_k_)
#                             + d(outer)/d(THETA_k_)|rx_lcConc_ fixed
#
# where outer is rx_pred_ with the call replaced by the symbol, the first
# factor is an ordinary symengine partial, the carried concentration
# sensitivity comes from the unchanged carry emission, and the last term is
# the direct dependence (a theta that also sits in the residual sd).
#
# Out of scope (documented): the FOCEi outer theta gradient (the analytic
# outer path already downgrades for linCmt()), and SAEM -- its linearized
# FIM (calc.COV) perturbs phi and re-solves the values, which is exact
# under a time-varying covariate, and saem.cpp consumes no symbolic
# sensitivity.  All intermediates are `~` so the population methods'
# positional lhs layout (rx_pred_ then the theta columns) is unchanged.

#' Factor the structural linCmtB() call out of rx_pred_
#'
#' The call may stand more than once (a proportional error reads it in the
#' standard deviation too); every one is replaced.
#' @return list(call, args, outer) -- the call, its arguments, and rx_pred_
#'   with the call replaced by the symbol rx_lcConc_ -- or NULL when
#'   rx_pred_ does not contain exactly one distinct structural call
#' @noRd
.rxCarryFactorPred <- function(s) {
  .pc <- .rxFoceiCarryPredCall(s)
  # the structural (value) call has which1 = which2 = -1
  if (is.null(.pc) || !identical(suppressWarnings(as.numeric(paste(.pc$args[[7]]))), -1)) {
    return(NULL)
  }
  list(call = .pc$call, args = .pc$args, outer = .pc$predSym)
}

#' The iniDf name of THETA_k_
#' @noRd
.rxCarryThetaName <- function(ui, k) {
  .iniDf <- ui$iniDf
  .w <- which(!is.na(.iniDf$ntheta) & .iniDf$ntheta == k)
  if (length(.w) == 1L) .iniDf$name[.w] else paste0("THETA_", k, "_")
}

#' Carry-eligible (theta, channels) pairs for the population methods
#'
#' Same rules as `.rxFoceiLinCmtCarryEligible()` with THETA_k_ as the
#' direction symbols (a slot must hold exactly one estimated theta and enter
#' it separably; event channels as for etas); the IOV check does not apply.
#' @noRd
.rxCarryThetaEligible <- function(x, s, thetaVars, fp, render = FALSE) {
  .ui <- x[[1]]
  .empty <- .rxFoceiCarryEmpty()
  .allCovs <- .ui$allCovs
  if (length(.allCovs) == 0L) {
    return(.empty)
  }
  .slotExpr <- lapply(1:7, function(k) fp$args[[k + 8L]])
  .slotFree <- lapply(.slotExpr, .rxFoceiCarryFreeSyms)
  .mods <- .rxFoceiCarryEventMods(.ui, s, thetaVars)
  .ret <- .empty
  for (.k in seq_along(thetaVars)) {
    .th <- thetaVars[.k]
    .jump <- .rxFoceiCarryEtaJump(.th, .mods, .allCovs)
    if (!isTRUE(.jump$ok)) {
      next
    }
    .slot <- .rxFoceiCarryEtaSlotInfo(.th, thetaVars, .allCovs, .slotExpr, .slotFree)
    if (is.null(.slot)) {
      next
    }
    .hasSlot <- length(.slot) > 0L
    .why <- .rxFoceiCarryWhy(if (.hasSlot) .slot else NULL, .jump, .mods, .slotFree, .allCovs)
    if (length(.why) == 0L) {
      next
    }
    .ret <- rbind(
      .ret,
      .rxFoceiCarryPairRow(
        .th,
        .rxCarryThetaName(.ui, .k),
        if (.hasSlot) .slot else NULL,
        .jump,
        .mods,
        .why,
        NA,
        render
      )
    )
  }
  .ret
}

#' ncmt / oral0 / trans of a factored linCmtB() call
#' @noRd
.rxCarryCallShape <- function(fp) {
  .num <- function(i) suppressWarnings(as.numeric(paste(fp$args[[i]])))
  list(ncmt = as.integer(.num(4)), oral0 = as.integer(.num(5)), trans = .num(8))
}

#' Theta pairs gated for substitution in a population method's gradient
#'
#' @param x list(rxUi)
#' @param s symengine env after `.sensEtaOrTheta(theta = TRUE)`
#' @param thetaVars THETA_k_ names in gradient-column order
#' @return NULL, or list(pairs, fp) for `.rxCarryThetaEmit()`
#' @noRd
.rxCarryThetaPairsForBuild <- function(x, s, thetaVars) {
  .fp <- .rxCarryThetaModelOk(x[[1]], s)
  if (is.null(.fp)) {
    return(NULL)
  }
  .pairs <- .rxCarryThetaDetect(x, s, thetaVars, .fp)
  if (is.null(.pairs)) {
    return(NULL)
  }
  .rxFoceiLinCmtCarryCheckCap(.pairs)
  attr(.pairs, "carryCovInterval") <- .rxFoceiLinCmtCarryCovInterval(
    x[[1]]$allCovs,
    .rxFoceiLinCmtCarryInterp(x[[1]], x[[1]]$allCovs)
  )
  list(pairs = .pairs, fp = .fp)
}

#' The factored call when the model/control can carry at all, else NULL
#' @noRd
.rxCarryThetaModelOk <- function(ui, s) {
  if (!.rxFoceiLinCmtCarryBuildEnabled(ui)) {
    return(NULL)
  }
  if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L) {
    return(NULL)
  }
  .rxCarryThetaCall(s)
}

#' The factored call when the carry has its parameterization, else NULL
#' @noRd
.rxCarryThetaCall <- function(s) {
  # the once-per-row stepping is only validated for pure linCmt() models
  if (length(.rxode2stateOdeNoOutput(s)) > 0L) {
    return(NULL)
  }
  .fp <- .rxCarryFactorPred(s)
  if (is.null(.fp)) {
    return(NULL)
  }
  .sh <- .rxCarryCallShape(.fp)
  if (
    any(is.na(unlist(.sh))) ||
      is.null(.rxFoceiCarryMicro(.sh$ncmt, .sh$oral0, .sh$trans))
  ) {
    return(NULL)
  }
  .fp
}

#' The thetas whose `linCmt()` sensitivity the nlm family's gradient carries
#'
#' Asked of the model that the method differentiates: its `rx_pred_` is the log-density.
#' @param ui rxode2 ui
#' @param type `"nlm"` or `"nls"`
#' @param data the fit's data
#' @return character, names in `ui$iniDf`
#' @noRd
.rxCarryThetaServed <- function(ui, type, data) {
  # the carried residual of ar() has no carry
  if (.foceiUsesAr(ui)) {
    return(character(0))
  }
  .s <- .loadSymengine(.nlmFamilyPrune(list(ui), type), promoteLinSens = TRUE, timeSwitch = FALSE)
  if (length(.foceiLagDefs(.s)) > 0L) {
    # the lines chained through a lagged variable replace the carried ones, unless every theta is differenced
    return(if (.nlmFamilyLagFd(.s)) ui$iniDf$name else character(0))
  }
  .fp <- .rxCarryThetaCall(.s)
  .n <- max(0L, ui$iniDf$ntheta, na.rm = TRUE)
  .pairs <- if (!is.null(.fp)) .rxCarryThetaDetect(list(ui), .s, paste0("THETA_", seq_len(.n), "_"), .fp)
  if (is.null(.pairs)) {
    return(character(0))
  }
  # (its gradient walks the evid=2 records, unlike the inner problem's)
  .d <- .rxFoceiCarryPlainEvid(.foceiDoseData(ui, data))
  if (is.null(.linCmtCarryDataWhy(.pairs, .d[.d$EVID != 2, , drop = FALSE]))) .pairs$etaName else character(0)
}

#' Detected theta pairs, slot channels only; NULL when none qualify
#' @noRd
.rxCarryThetaDetect <- function(x, s, thetaVars, fp) {
  .pairs <- tryCatch(.rxCarryThetaEligible(x, s, thetaVars, fp, render = FALSE), error = function(e) {
    warning("linCmt() theta carry detection failed; standard gradient used", call. = FALSE)
    NULL
  })
  if (is.null(.pairs) || nrow(.pairs) == 0L) {
    return(NULL)
  }
  # slot channels only: a theta on f()/alag() is a dosing parameter the nlm
  # family already routes through its own eventSens machinery
  # (rxUiGet.nlmEnv's eventTheta), and that interaction is unvalidated
  .pairs <- .pairs[is.na(.pairs$fD) & is.na(.pairs$lagD), , drop = FALSE]
  if (nrow(.pairs) == 0L) {
    return(NULL)
  }
  .pairs
}

#' Substituted d(rx_pred_)/d(THETA_k_) lines for one theta pair
#'
#' Runs the unchanged carry emission against the factored call (so it
#' produces the carried concentration sensitivity into an intermediate),
#' then composes the outer chain rule.  When `predMinusDv` is FALSE the
#' consumer expects -d(pred)/d(theta) (rxExpandFEta_'s pred = 2 form).
#' @noRd
.rxCarryThetaEmit <- function(pairs, w, s, dfe, fp, predMinusDv = TRUE) {
  .p <- w - 1L
  .proxy <- new.env(parent = emptyenv())
  assign("rx_pred_", fp$call, envir = .proxy)
  .tmp <- paste0("rx_lcCarryC", .p, "_")
  .lines <- strsplit(.rxFoceiLinCmtCarryEmit(pairs, w, .proxy, .tmp), "\n", fixed = TRUE)[[1]]
  .i <- length(.lines)
  # the emission's final line assigns the concentration sensitivity to
  # `tmp=`; make it an intermediate and point its direct term at the
  # factored concentration rather than at rx_pred_
  .lines[.i] <- gsub("rx_pred_", "rx_lcConc_", sub(paste0("^", .tmp, "="), paste0(.tmp, "~"), .lines[.i]), fixed = TRUE)
  if (w == 1L) {
    .callRepr <- paste(fp$call)
    .lines <- c(paste0("rx_lcConc_~", rxode2::rxFromSE(.callRepr)), .lines)
  }
  .S <- symengine::S
  .dcRepr <- paste(symengine::D(fp$outer, .S("rx_lcConc_")))
  .out <- paste0("(", rxode2::rxFromSE(.dcRepr), ")*", .tmp)
  .dt <- symengine::D(fp$outer, .S(pairs$eta[w]))
  if (!.rxFoceiCarryIsZero(.dt)) {
    .dtRepr <- paste(.dt)
    .out <- paste0(.out, "+(", rxode2::rxFromSE(.dtRepr), ")")
  }
  if (!isTRUE(predMinusDv)) {
    .out <- paste0("-(", .out, ")")
  }
  paste(c(.lines, paste0(dfe, "=", .out)), collapse = "\n")
}
