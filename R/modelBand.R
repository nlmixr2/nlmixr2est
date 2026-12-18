#' rxode2's `rxSetModelBand()` (nlmixr2/rxode2#2305)
#'
#' Only when rxode2's band detection reads `~` assignments: without that, the
#' `rx_expr_N ~ ...` lines of every generated model break the dependency chain,
#' the detected band is too narrow and the stiff solves crawl.
#' @return the function, or NULL when the installed rxode2 lacks it or detects
#'   bands without `~` assignments
#' @noRd
.nlmixr2estSetModelBandFun <- function() {
  .fun <- get0("rxSetModelBand", envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
  if (is.null(.fun)) {
    return(NULL)
  }
  if (is.null(nlmixr2global$bandTildeOk)) {
    .defs <- get0(".rxModelDefs", envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
    nlmixr2global$bandTildeOk <- !is.null(.defs) &&
      isTRUE(tryCatch("a" %in% names(.defs("a ~ b\nc = a")), error = function(e) FALSE))
  }
  if (nlmixr2global$bandTildeOk) .fun else NULL
}

.nlmixr2estBandModels <- new.env(parent = emptyenv())

#' Register the Jacobian band of the models an estimation solves outside `rxSolve()`
#'
#' The odeSwap pool peers, and the installed model solved through `rxSolve_()` +
#' `ind_solve()`, only take a band registered with `rxode2::rxSetModelBand()`.
#' `rxSetModelBand()` loads the model (rebinding rxode2's model globals), so call
#' this before the pool is built and before the event-sensitivity shape is
#' installed.  A model with fewer than 20 states under `band = "auto"` has no
#' band and is skipped unless an earlier fit registered one for it.
#'
#' @param models list of models; anything not an rxode2 model is ignored
#' @param rxControl the fit's `rxControl()`
#' @return the number of models with a band, invisibly
#' @noRd
.nlmixr2estSetModelBand <- function(models, rxControl) {
  .fun <- .nlmixr2estSetModelBandFun()
  if (is.null(.fun)) {
    return(invisible(0L))
  }
  .band <- rxControl$band
  if (is.null(.band)) {
    .band <- "auto"
  }
  .mightBand <- isTRUE(.band) || is.numeric(.band)
  .n <- 0L
  .seen <- character(0)
  for (.m in models) {
    if (!inherits(.m, "rxode2")) {
      next
    }
    .mv <- rxode2::rxModelVars(.m)
    .key <- paste(.mv$md5, collapse = "")
    if (.key %in% .seen) {
      next
    }
    .seen <- c(.seen, .key)
    .had <- isTRUE(.nlmixr2estBandModels[[.key]])
    if (!.had && !.mightBand && !(identical(.band, "auto") && length(.mv$state) >= 20L)) {
      next
    }
    .ret <- tryCatch(.fun(.m, .band), error = function(e) NULL)
    if (is.null(.ret)) {
      if (.had) rm(list = .key, envir = .nlmixr2estBandModels)
    } else {
      assign(.key, TRUE, envir = .nlmixr2estBandModels)
      .n <- .n + 1L
    }
  }
  invisible(.n)
}
