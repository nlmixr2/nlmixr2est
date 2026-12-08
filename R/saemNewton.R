#' Attach the exact phi0-sensitivity model for saemControl(nonMuThetaOpt="newton")
#'
#' @param ui rxode2 ui
#' @param model saem model list (`ui$saemModelList`)
#' @param censOut censored general-likelihood outputs staged for the fit
#' @return `model`, with `saemNewtonRx` (the compiled variant) and
#'   `saemNewtonIx` (0-based lhs offset of each phi0 column's
#'   d(rx_pred_)/d(phi0), -1 when it has none) when the Newton step is
#'   available; otherwise `model` unchanged, with a warning when Newton was
#'   requested for free non-mu thetas it cannot step
#' @noRd
.saemNewtonAttach <- function(ui, model, censOut = 0L) {
  if (!identical(rxode2::rxGetControl(ui, "nonMuThetaOpt", ""), "newton") ||
    !identical(rxode2::rxGetControl(ui, "nonMuTheta", "regress"), "regress")) {
    return(model)
  }
  .free <- .saemNewtonFreePhi0(ui, model)
  if (length(.free) == 0L) {
    return(model)
  }
  .ix <- .saemNewtonIx(ui, model, censOut, .free)
  if (is.null(.ix)) {
    .fb <- if (.saemGeneralLik(ui)) "bobyqa" else "nelderMead"
    warning("nonMuThetaOpt='newton' unavailable here; using '", .fb, "'", call. = FALSE)
    return(model)
  }
  model$saemNewtonRx <- .ix$rx
  model$saemNewtonIx <- .ix$ix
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
#' @return list(rx, ix), or `NULL` when the fit's shape is not covered
#'   (mixtures, the pooled general-likelihood phi1 path, censored general
#'   likelihoods, matExp/delay/lag models)
#' @noRd
.saemNewtonIx <- function(ui, model, censOut, free) {
  if (censOut > 0L || !is.null(model$saemPhi1Pred) || length(ui$mixProbs) > 0L) {
    return(NULL)
  }
  .phi0 <- .saemNewtonPhi0(ui, model)
  .free <- free
  .txt <- .saemModelText(list(ui), sensPars = .free)
  if (is.null(.txt)) {
    return(NULL)
  }
  .rx <- .nlmixr2estRxode2(.txt, "rxSaemNewton", eventSens = "jump", ui = ui)
  if (!identical(rxode2::rxParam(.rx), rxode2::rxParam(attr(model$saem_mod, "rx")))) {
    return(NULL)
  }
  .lhs <- rxode2::rxModelVars(.rx)$lhs
  if (length(.lhs) == 0L || .lhs[1] != "rx_pred_") {
    return(NULL)
  }
  .ix <- match(paste0("rx_dpred_", match(.phi0, .free), "_"), .lhs) - 1L
  .ix[is.na(.ix)] <- -1L
  list(rx = .rx, ix = as.integer(.ix))
}

#' Install the Newton model's event (dose-parameter) jump sensitivities
#'
#' The saem kernel solves without `rxSolve()`, so nothing else installs the
#' shape; without it `alag`/`F`/`rate`/`dur` sensitivities are zero.
#'
#' @param rx the compiled Newton model, or `NULL`
#' @return nothing; deactivates the shape when the caller exits
#' @noRd
.saemNewtonEventSens <- function(rx) {
  if (is.null(rx)) {
    return(invisible(FALSE))
  }
  .ok <- isTRUE(tryCatch(rxode2::rxEventSensLoadModel(rx), error = function(e) FALSE))
  if (.ok) {
    do.call(on.exit, list(quote(rxode2::rxEventSensDeactivate()), add = TRUE), envir = parent.frame())
  }
  invisible(.ok)
}
