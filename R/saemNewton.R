#' Attach the exact phi0-sensitivity model for saemControl(nonMuThetaOpt="newton")
#'
#' @param ui rxode2 ui
#' @param model saem model list (`ui$saemModelList`)
#' @param censOut censored general-likelihood outputs staged for the fit
#' @return `model`, with `saemNewtonRx` (the compiled variant) and
#'   `saemNewtonIx` (0-based lhs offset of each phi0 column's
#'   d(rx_pred_)/d(phi0), -1 when it has none) when the Newton step is
#'   available; otherwise `model` unchanged
#' @noRd
.saemNewtonAttach <- function(ui, model, censOut = 0L) {
  if (
    !identical(rxode2::rxGetControl(ui, "nonMuThetaOpt", "newton"), "newton") ||
      !identical(rxode2::rxGetControl(ui, "nonMuTheta", "regress"), "regress")
  ) {
    return(model)
  }
  .free <- .saemNewtonFreePhi0(ui, model)
  if (length(.free) == 0L) {
    return(model)
  }
  # without it the refinement uses nelderMead (bobyqa for general
  # likelihoods), which the M-step note reports
  .ix <- .saemNewtonIx(ui, model, censOut, .free)
  if (is.null(.ix)) {
    return(model)
  }
  model$saemNewtonRx <- .ix$rx
  model$saemNewtonIx <- .ix$ix
  model$saemNewtonCensIx <- .ix$censIx
  model
}

#' Free (unfixed) phi0 parameters of the saem model
#'
#' @inheritParams .saemNewtonAttach
#' @return character vector of names, in `saemParamsToEstimateCov` order
#' @noRd
.saemNewtonFreePhi0 <- function(ui, model) {
  .phi0 <- .saemNewtonPhi0(ui, model)
  .iniDf <- ui$iniDf
  setdiff(.phi0, .iniDf$name[!is.na(.iniDf$fix) & .iniDf$fix])
}

#' phi0 (no-eta) parameters of the saem model
#'
#' @inheritParams .saemNewtonAttach
#' @return character vector of names, in `saemParamsToEstimateCov` order
#' @noRd
.saemNewtonPhi0 <- function(ui, model) {
  .phiNames <- ui$saemParamsToEstimateCov
  .om <- model$omega
  if (!is.matrix(.om) || nrow(.om) != length(.phiNames)) {
    return(character(0))
  }
  .phiNames[diag(.om) == 0]
}

#' Build the Newton variant of the saem model and its phi0 lhs offsets
#'
#' @inheritParams .saemNewtonAttach
#' @param free free phi0 names (`.saemNewtonFreePhi0()`)
#' @return list(rx, ix, censIx), or `NULL` when the fit's shape is not
#'   covered (normal-model mixtures, the pooled general-likelihood phi1 path,
#'   delay/lag models, a censored likelihood whose DV/limit/df moves with a
#'   phi0)
#' @noRd
.saemNewtonIx <- function(ui, model, censOut, free) {
  # a normal-model mixture never regresses its non-mu thetas (stochastic phi0)
  if (!is.null(model$saemPhi1Pred) || (length(ui$mixProbs) > 0L && !.saemGeneralLik(ui))) {
    return(NULL)
  }
  .phi0 <- .saemNewtonPhi0(ui, model)
  .free <- free
  # the Newton model carries no sensitivity of a dose whose value or time depends on a parameter
  if (.modelDoseDependence(ui)$depends) {
    return(NULL)
  }
  .st <- rxode2::rxModelVars(attr(model$saem_mod, "rx"))$state
  # the Newton model adds sensitivity states ahead of the analytic linCmt()
  # compartments, so it solves the linear part as ODEs, numbered as the saem model
  .nui <- .saemNewtonOdeUi(ui, .st, .free)
  if (is.null(.nui)) {
    return(NULL)
  }
  # a shape the exact model cannot be built for falls back like an unsupported one
  .rx <- tryCatch(
    {
      .txt <- .saemModelText(list(.nui), sensPars = .free)
      if (is.null(.txt)) NULL else .nlmixr2estRxode2(.txt, "rxSaemNewton", eventSens = "jump", ui = ui)
    },
    error = function(e) NULL
  )
  if (is.null(.rx)) {
    return(NULL)
  }
  if (!identical(rxode2::rxParam(.rx), rxode2::rxParam(attr(model$saem_mod, "rx")))) {
    return(NULL)
  }
  if (!.saemNewtonStatesMatch(ui, .st, rxode2::rxModelVars(.rx)$state)) {
    return(NULL)
  }
  .lhs <- rxode2::rxModelVars(.rx)$lhs
  if (length(.lhs) == 0L || .lhs[1] != "rx_pred_") {
    return(NULL)
  }
  .off <- function(prefix) {
    .ix <- match(paste0(prefix, match(.phi0, .free), "_"), .lhs) - 1L
    .ix[is.na(.ix)] <- -1L
    as.integer(.ix)
  }
  # censored rows: offsets of d(mean)/d(phi0) then d(sd)/d(phi0)
  .censIx <- if (censOut > 0L) c(.off("rx_dcmu_"), .off("rx_dcsd_")) else NULL
  list(rx = .rx, ix = .off("rx_dpred_"), censIx = .censIx)
}

#' Do the Newton model's states keep the saem model's CMT numbers?
#'
#' The data's CMT numbers follow the saem model's states.  The mixed
#' `linCmt()`/ODE translation renumbers every state, so all must match;
#' otherwise only the dosable ODE states must lead, since sensitivity states
#' may precede the observation-only `cmt()`/`output` states (`matExp()`).
#'
#' @param ui rxode2 ui
#' @param state states of the saem model, in its order
#' @param newState states of the Newton model, in its order
#' @return `TRUE` when the numbering is kept
#' @noRd
.saemNewtonStatesMatch <- function(ui, state, newState) {
  .st <- if (.uiIsMixedLinCmtOde(ui)) state else state[seq_along(.rxode2stateOdeNoOutput(ui))]
  identical(newState[seq_along(.st)], .st)
}

#' ui for the Newton model: a linCmt() model solved as ODEs where it must be
#'
#' The saem model keeps the analytic `linCmt()` (compartments last), whose
#' data CMT numbers a sensitivity state ahead of them would take over.  A pure
#' `linCmt()` model is translated when a phi0 enters `f()`, `alag()`, `rate()`
#' or `dur()`: `linCmt()` has no sensitivity to it, so it never moved; and when
#' the model changes within a subject: the sensitivities of `linCmt()` are those
#' of constant parameters.  Only this model changes; the MCMC and the fit keep
#' `linCmt()`.
#'
#' @param ui rxode2 ui
#' @param state states of the saem model, in its order
#' @param free free phi0 names (`.saemNewtonFreePhi0()`)
#' @return `ui`, or its all-ODE translation numbered as `state`; `NULL` when
#'   a dosing parameter needs one and there is none (a derivative-free step
#'   is used)
#' @noRd
.saemNewtonOdeUi <- function(ui, state, free = character(0)) {
  if (!.uiIsMixedLinCmtOde(ui)) {
    if (rxode2::.rxLinNcmt(ui)["numLin"] <= 0L) {
      return(ui)
    }
    .dep <- .linCmtDoseDepends(ui)
    if (.linCmtDoseLagServed(ui)) {
      .dep$lag <- NULL
    }
    .cov <- setdiff(ui$allCovs, rxode2::rxGetControl(ui, "foceiConstCovs", NULL))
    if (!any(free %in% unlist(.dep)) && !any(vapply(ui$lstExpr, .foceiVaries, logical(1), tv = .cov))) {
      return(ui)
    }
    .ode <- try(rxode2::linToOde(ui), silent = TRUE)
    if (inherits(.ode, "try-error") || !.linCmtOdeSameCmt(ui, .ode)) {
      return(NULL)
    }
    return(.ode)
  }
  .ode <- try(rxode2::linToOde(ui), silent = TRUE)
  if (inherits(.ode, "try-error")) {
    return(ui)
  }
  .linCmtOdeRestoreStateOrder(.ode, state)
}

#' Evaluate with the Newton model's event (dose-parameter) jump sensitivities
#'
#' The saem kernel solves without `rxSolve()`, so nothing else installs the
#' shape; without it `alag`/`F`/`rate`/`dur` sensitivities are zero.  The shape
#' is a process global, so it is removed as soon as `expr` returns.
#'
#' @param rx the compiled Newton model, or `NULL`
#' @param expr evaluated with the shape installed
#' @return the value of `expr`
#' @noRd
.saemNewtonWithEventSens <- function(rx, expr) {
  if (!is.null(rx) && isTRUE(tryCatch(rxode2::rxEventSensLoadModel(rx), error = function(e) FALSE))) {
    on.exit(rxode2::rxEventSensDeactivate())
  }
  expr
}
