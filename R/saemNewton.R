#' Attach the exact phi0-sensitivity model for saemControl(nonMuThetaOpt="newton")
#'
#' @param ui rxode2 ui
#' @param model saem model list (`ui$saemModelList`)
#' @param censOut censored general-likelihood outputs staged for the fit
#' @return `model`, with `saemNewtonRx` (the compiled variant) and
#'   `saemNewtonIx` (0-based lhs offset of each phi0 column's
#'   d(rx_pred_)/d(phi0), -1 when it has none) when the Newton step is
#'   available; otherwise `model` unchanged, with a warning when Newton was
#'   requested
#' @noRd
.saemNewtonAttach <- function(ui, model, censOut = 0L) {
  if (!identical(rxode2::rxGetControl(ui, "nonMuThetaOpt", ""), "newton")) {
    return(model)
  }
  .ix <- .saemNewtonIx(ui, model, censOut)
  if (is.null(.ix)) {
    warning("nonMuThetaOpt='newton' unavailable here; using 'nelderMead'", call. = FALSE)
    return(model)
  }
  model$saemNewtonRx <- .ix$rx
  model$saemNewtonIx <- .ix$ix
  model
}

#' Build the Newton variant of the saem model and its phi0 lhs offsets
#'
#' @inheritParams .saemNewtonAttach
#' @return list(rx, ix), or `NULL` when the fit has no free phi0 or its shape
#'   is not covered (mixtures, the pooled general-likelihood phi1 path,
#'   censored general likelihoods, matExp/delay/lag models)
#' @noRd
.saemNewtonIx <- function(ui, model, censOut) {
  if (censOut > 0L || !is.null(model$saemPhi1Pred) || length(ui$mixProbs) > 0L) {
    return(NULL)
  }
  .phiNames <- ui$saemParamsToEstimateCov
  .om <- model$omega
  if (!is.matrix(.om) || nrow(.om) != length(.phiNames)) {
    return(NULL)
  }
  .phi0 <- .phiNames[diag(.om) == 0]
  .iniDf <- ui$iniDf
  .fixed <- .iniDf$name[!is.na(.iniDf$fix) & .iniDf$fix]
  .free <- setdiff(.phi0, .fixed)
  if (length(.free) == 0L) {
    return(NULL)
  }
  .txt <- .saemModelText(list(ui), sensPars = .free)
  if (is.null(.txt)) {
    return(NULL)
  }
  .rx <- .nlmixr2estRxode2(.txt, "rxSaemNewton", ui = ui)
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
