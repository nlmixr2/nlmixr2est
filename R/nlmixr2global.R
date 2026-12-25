# This acts like the global environment for nlmixr2est
nlmixr2global <- new.env(parent = emptyenv())
# last translations of a fit's data (.nmEtTransOnce()).  Not in the reset below: a
# nested nlmixr2() shares it, and the outermost call clears it.
nlmixr2global$etTransMemo <- NULL

.nlmixr2globalReset <- function(ini = FALSE) {
  nlmixr2global$finalUiCompressed <- TRUE # is the final UI compressed?
  nlmixr2global$rxPredLlik <- FALSE # is this a log-likelihood?
  nlmixr2global$nlmeFitDataAll <- NULL # data for nlme fit
  nlmixr2global$nlmeFitEvents <- NULL # last translated events for nlme fit
  nlmixr2global$nlmeFitRxModel <- NULL # rx model for nlme fit
  nlmixr2global$nlmeFitHasMtime <- FALSE # does that model declare mtime()? (#919)
  nlmixr2global$nlmeFitRxControl <- NULL # rx control for nlme fit
  nlmixr2global$nlmixr2SimInfo <- NULL # sim info for nlmixr2

  ## Timer information
  nlmixr2global$nlmixr2Time <- NULL # timer for nlmixr2 steps
  nlmixr2global$currentTimingEnvironment <- NULL # current timing environment
  nlmixr2global$timingStack <- NULL
  nlmixr2global$extraTimingTable <- NULL

  nlmixr2global$toRxParam <- "" # string of the params() + cmt() for rx model in focei
  nlmixr2global$toRxDvidCmt <- "" # string of dvid() spec in rxode2 focei model

  nlmixr2global$lastPredSimulationInfo <- NULL # to get observation dataset with pred attached for pred_corr

  nlmixr2global$nlmixrEvalEnv <- new.env(parent = emptyenv()) # evaluate environment for udf

  nlmixr2global$nlmEnv <- new.env(parent = emptyenv()) # nlmEnv data etc for nlm related methods

  nlmixr2global$nlmixr2EstEnv <- new.env(parent = emptyenv())
  nlmixr2global$nlmixr2EstEnv$uiUnfix <- NULL
  nlmixr2global$nlmixr2EstEnv$nlmixrPureInputUi <- NULL
  nlmixr2global$nlmixr2EstEnv$vaeNonMuEtas <- character(0)
  nlmixr2global$nlmixr2EstEnv$saemPseudoTransforms <- NULL
  nlmixr2global$nlmixr2EstEnv$saemResidWeights <- NULL
  nlmixr2global$nlmixr2EstEnv$zeroThetaScale <- NULL

  nlmixr2global$nlsEnv <- new.env(parent = emptyenv())

  nlmixr2global$etaMat <- NULL # eta matrix for foceiControl

  if (ini) {
    nlmixr2global$nlmixr2pipeData <- NULL
    nlmixr2global$nlmixr2pipeControl <- NULL
    nlmixr2global$nlmixr2pipeTable <- NULL
    nlmixr2global$nlmixr2pipeEst <- NULL
  }
}

#' Session memo of a set-up value, bounded to the newest `n` keys
#'
#' Kept in `nlmixr2global`, never on a ui: a ui is compressed into the fit, and symengine pointers do not survive
#' `saveRDS()`.
#' @param slot name of the memo in `nlmixr2global`
#' @param key digest string, or `NULL` to build without memoising
#' @param n number of keys kept
#' @param build function computing the value
#' @return the value
#' @noRd
.nmSessionMemo <- function(slot, key, n, build) {
  if (is.null(key)) {
    return(build())
  }
  .c <- nlmixr2global[[slot]]
  if (!is.list(.c)) {
    .c <- list()
  }
  .w <- which(vapply(.c, function(e) identical(e$key, key), logical(1)))
  if (length(.w) > 0L) {
    nlmixr2global[[slot]] <- c(.c[.w[1L]], .c[-.w[1L]])
    return(.c[[.w[1L]]]$val)
  }
  .v <- build()
  nlmixr2global[[slot]] <- utils::head(c(list(list(key = key, val = .v)), .c), n)
  .v
}

#' Identity of a ui environment, for a memo key
#'
#' @param ui rxode2 ui
#' @return address string, or `NULL` when `ui` is not an environment
#' @noRd
.nmUiId <- function(ui) {
  .env <- tryCatch(as.environment(ui), error = function(e) NULL)
  if (is.environment(.env)) format(.env)
}
