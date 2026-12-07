#' Validate `foceiControl(etaPriorWeight=)`
#'
#' @param w the weight(s); `NULL` is taken as 1
#' @return nothing, called for the error
#' @noRd
.assertEtaPriorWeight <- function(w) {
  if (is.null(w)) {
    return(invisible())
  }
  if (!is.numeric(w) || length(w) == 0L || anyNA(w) || any(!is.finite(w)) || any(w <= 0)) {
    stop("'etaPriorWeight' must be positive finite number(s)", call. = FALSE)
  }
  .n <- names(w)
  if (!is.null(.n) && (any(!nzchar(.n)) || anyDuplicated(.n))) {
    stop("'etaPriorWeight' names must be unique eta names", call. = FALSE)
  }
  invisible()
}

#' Resolve `etaPriorWeight` to one weight per eta, in omega diagonal order
#'
#' @param ui rxode2 ui
#' @param w the control's weight(s)
#' @return `NULL` when every weight is 1, otherwise a named numeric vector
#' @noRd
.foceiEtaPriorWeight <- function(ui, w) {
  if (is.null(w) || all(w == 1)) {
    return(NULL)
  }
  .iniDf <- ui$iniDf
  .eta <- .iniDf[!is.na(.iniDf$neta1) & .iniDf$neta1 == .iniDf$neta2, , drop = FALSE]
  .etaNames <- .eta$name[order(.eta$neta1)]
  .n <- length(.etaNames)
  if (!is.null(names(w))) {
    .bad <- setdiff(names(w), .etaNames)
    if (length(.bad) > 0L) {
      stop("'etaPriorWeight' names not etas: ", paste(.bad, collapse = ", "), call. = FALSE)
    }
    .ret <- setNames(rep(1, .n), .etaNames)
    .ret[names(w)] <- w
  } else if (length(w) == 1L) {
    .ret <- setNames(rep(w, .n), .etaNames)
  } else if (length(w) == .n) {
    .ret <- setNames(as.double(w), .etaNames)
  } else {
    stop(sprintf("'etaPriorWeight' needs 1 or %d values, not %d", .n, length(w)), call. = FALSE)
  }
  if (all(.ret == 1)) {
    return(NULL)
  }
  .ret
}

#' Apply `etaPriorWeight` to a focei-family control
#'
#' A weighted prior applies to the individual problem only: outer estimation is
#' refused, and the analytic gradient and covariance are turned off.
#'
#' @param ui rxode2 ui
#' @param control the focei-family control
#' @param noOuter the caller runs no outer iterations whatever the control says
#' @return the updated control
#' @noRd
.foceiEtaPriorWeightControl <- function(ui, control, noOuter = FALSE) {
  .w <- .foceiEtaPriorWeight(ui, control$etaPriorWeight)
  if (is.null(.w)) {
    control$etaPriorWeight <- 1
    return(control)
  }
  control$etaPriorWeight <- .w
  if (!noOuter && !identical(as.integer(control$maxOuterIterations), 0L)) {
    stop("'etaPriorWeight' other than 1 needs est=\"posthoc\" (no outer iterations)", call. = FALSE)
  }
  if (isTRUE(control$fast)) {
    control <- .foceiDowngradeFast(control)
  }
  .deferred <- control$covMethodDeferred
  if (length(.deferred) == 1L && !is.na(.deferred) && nzchar(.deferred)) {
    stop("'etaPriorWeight' other than 1 has no covariance; use covMethod=\"\"", call. = FALSE)
  }
  control$covMethod <- 0L
  warning("etaPriorWeight: objective is not a marginal likelihood", call. = FALSE)
  control
}
