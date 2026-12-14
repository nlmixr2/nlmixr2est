#' Start polling the control's stop file and time limit
#'
#' Only the outermost estimation polls; a nested one keeps its file and
#' time limit.
#' @param control the estimation's control
#' @return `TRUE` when this call started polling
#' @noRd
.nmStopFileStart <- function(control) {
  if (!is.list(control) || .nmStopActive()) {
    return(FALSE)
  }
  .file <- control$stopFile
  .file <- if (checkmate::testString(.file, min.chars = 1L)) {
    normalizePath(.file, mustWork = FALSE)
  } else {
    ""
  }
  .maxTime <- control$maxTime
  .maxTime <- if (checkmate::testNumber(.maxTime, lower = 0, finite = TRUE)) {
    as.double(.maxTime)
  } else {
    NA_real_
  }
  if (.file == "" && is.na(.maxTime)) {
    return(FALSE)
  }
  .nmStopFileSet(.file)
  .nmStopTimeSet(.maxTime)
  TRUE
}

#' Stop polling the stop file and time limit, noting a stop in `$runInfo`
#' @return `TRUE` when a stop was requested
#' @noRd
.nmStopFileEnd <- function() {
  .file <- .nmStopFileStopped()
  .timed <- .nmStopTimedOut()
  .nmStopFileSet("")
  .nmStopTimeSet(NA_real_)
  if (.timed) {
    warning("stopped at the time limit", call. = FALSE)
  }
  if (.file) {
    warning("stopped early by user request", call. = FALSE)
  }
  invisible(.file || .timed)
}

#' Run an R outer optimizer, ending it at a stop request
#'
#' @param opt the optimizer, called with `...`
#' @param ... passed to `opt`
#' @return `opt`'s result, or `NULL` when a stop request (or a declined first
#'   gradient, see `foceiControl(outerOptFallback=)`) ended it
#' @noRd
.foceiOuterOpt <- function(opt, ...) {
  tryCatch(
    withCallingHandlers(opt(...), warning = function(w) {
      # an optimizer that reports the decline as a warning (RcppTrust::trust)
      if (.foceiOuterDeclined()) {
        invokeRestart("muffleWarning")
      }
    }),
    error = function(e) {
      if (.foceiOuterDeclined() || .nmStopFileRequested()) {
        return(NULL)
      }
      stop(e)
    }
  )
}

#' Run an nlm-family optimizer, ending it at a stop request
#'
#' A stop request ends the optimizer with an error (or a failed
#' evaluation); its result is then the lowest evaluation, marked
#' `nlmStopped`.
#' @param expr the optimizer call
#' @param par name of the estimate in its result
#' @param objective name of the objective in its result
#' @return the optimizer's result
#' @noRd
.nlmStopOpt <- function(expr, par = "par", objective = "fval") {
  .nlmStopOn(TRUE)
  on.exit(.nlmStopOn(FALSE))
  .ret <- tryCatch(expr, error = function(e) {
    if (.nmStopFileRequested() && !is.null(.nlmStopBest())) {
      return(list())
    }
    stop(e)
  })
  if (!.nmStopFileRequested()) {
    return(.ret)
  }
  .nmStopFileConsume()
  .best <- .nlmStopBest()
  if (!is.null(.best)) {
    .ret[[par]] <- .best$par
    .ret[[objective]] <- .best$f
  }
  .ret$hessian <- NULL
  .ret$nlmStopped <- TRUE
  .ret
}

#' Was an nlm-family optimizer result ended by a stop request?
#'
#' Only a list result from `.nlmStopOpt()` can be marked `nlmStopped`;
#' other results, such as the S4 `merMod` babelmixr2's `nlmer` method
#' stores, are not stopped (#1730).
#' @param x the optimizer result
#' @return logical
#' @noRd
.nlmStopped <- function(x) {
  is.list(x) && isTRUE(x[["nlmStopped"]])
}
