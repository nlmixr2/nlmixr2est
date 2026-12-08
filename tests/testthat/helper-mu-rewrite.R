# Run the estimation pre-processing hooks on a model and put it back the way
# a fit does, for the mu-referencing rewrite tests (mu5/mu6/mu7).
.muRwData <- function() {
  .d <- nlmixr2data::theo_sd
  .d$SEX <- as.integer(.d$ID %% 2)
  .d$AGE <- 20 + .d$ID
  .d$WTTV <- .d$WT * (1 + .d$TIME / 100)
  .d
}

.muRwModel <- function(lines, ini) {
  eval(str2lang(sprintf(
    "function() {ini({%s}); model({%s})}",
    paste(ini, collapse = "\n"),
    paste(lines, collapse = "\n")
  )))
}

.muRwRun <- function(f, est = "saem", control = saemControl(print = 0), data = .muRwData()) {
  .env <- new.env()
  .env$ui <- suppressMessages(rxode2::rxode2(f))
  .env$data <- data
  .env$control <- getValidNlmixrControl(control, est)
  .notes <- character(0)
  withCallingHandlers(
    suppressMessages(.preProcessHooksRun(.env, est)),
    warning = function(w) {
      .notes <<- c(.notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  .ui <- rxode2::rxUiDecompress(.env$ui)
  .back <- .ui
  if (length(.ui$boundedTransforms) > 0L) {
    .renv <- new.env()
    .postEstimationBoundedTransformUi(.renv, .ui$boundedTransforms, rxode2::rxUiDecompress(.ui))
    .back <- .renv$ui
  }
  .back <- .uiMu2Restore(rxode2::rxUiCompress(.back))
  .orig <- vapply(rxode2::rxode2(f)$lstExpr, deparse1, character(1))
  list(
    ui = .ui,
    data = .env$data,
    notes = unique(c(.notes, nlmixr2global$preProcessHookWarnings)),
    lines = vapply(.ui$lstExpr, deparse1, character(1)),
    mu = stats::setNames(as.character(.ui$muRefDataFrame$eta), .ui$muRefDataFrame$theta),
    cov = as.character(.ui$muRefCovariateDataFrame$covariateParameter),
    restored = identical(vapply(.back$lstExpr, deparse1, character(1)), .orig)
  )
}
