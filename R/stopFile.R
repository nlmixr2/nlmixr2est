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

#' Watch the first gradient of a `fast` fit's default outer optimizer
#'
#' The default outer optimizer of a `fast` fit (`trust`, `nlminb`) trusts the
#' gradient.  When the analytic outer gradient declines (the model is outside
#' its scope), the gradient is a finite difference of an objective that carries
#' the inner solve's noise; those optimizers then stop early at a point that is
#' not stationary and still report convergence.  `fast = FALSE` uses `bobyqa`,
#' which is derivative-free, so a declined fit takes that instead.  Only the
#' default optimizer is watched; an explicit `outerOpt` is kept, and a fit with
#' an analytic gradient runs unchanged.
#' @param control focei control list the optimizer receives
#' @param gr the outer gradient
#' @return `NULL` when nothing is watched, else a list with the wrapped
#'   gradient `gr` and `declined()`: its first call stops the optimizer when
#'   the gradient it computed was not analytic
#' @noRd
.foceiFastGuard <- function(control, gr) {
  if (
    !isTRUE(control$fast) ||
      !isTRUE(control$outerOptDefault) ||
      !(control$outerOptTxt %in% c("trust", "nlminb"))
  ) {
    return(NULL)
  }
  force(gr)
  .st <- new.env(parent = emptyenv())
  .st$seen <- FALSE
  .st$declined <- FALSE
  list(
    gr = function(x) {
      .g <- gr(x)
      if (!.st$seen) {
        .st$seen <- TRUE
        if (!.foceiGradAnalytic()) {
          .st$declined <- TRUE
          stop("analytic outer gradient declined", call. = FALSE)
        }
      }
      .g
    },
    declined = function() .st$declined
  )
}

#' Run an R outer optimizer, ending it at a stop request
#'
#' A `fast` fit whose first outer gradient is not analytic is restarted with
#' `bobyqa` from the same start (see `.foceiFastGuard()`).
#' @param opt the optimizer, called with `...`
#' @param ... passed to `opt`
#' @return `opt`'s result, or `NULL` when a stop request ended it
#' @noRd
.foceiOuterOpt <- function(opt, ...) {
  .a <- list(...)
  .guard <- .foceiFastGuard(.a$control, .a$gr)
  .try <- function(opt, args) {
    tryCatch(do.call(opt, args), error = function(e) {
      if (!is.null(.guard) && .guard$declined()) {
        return(NULL)
      }
      if (.nmStopFileRequested()) {
        return(NULL)
      }
      stop(e)
    })
  }
  if (is.null(.guard)) {
    return(.try(opt, .a))
  }
  .g <- .a$gr
  .a$gr <- .guard$gr
  .ret <- .try(opt, .a)
  if (!.guard$declined()) {
    return(.ret)
  }
  .minfo(
    "the analytic outer gradient does not apply to this model -- using the fast = FALSE outer optimizer (bobyqa)"
  )
  .a$gr <- .g
  .try(.bobyqa, .a)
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
