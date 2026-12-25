# Log-likelihood clamp shared by the estimation methods: llikLow / llikHi

#' Give the deprecated `agqLow`/`agqHi` to `llikLow`/`llikHi`
#'
#' The old names arrive through `...`, from a call or from a control saved
#' before the rename; one at its old default is dropped silently.
#' @param dots the constructor's `list(...)`
#' @param low,high the constructor's `llikLow` and `llikHi`
#' @return list with `low` and `high`
#' @noRd
.llikClampArgs <- function(dots, low, high) {
  .old <- function(name, new, value, default) {
    .v <- dots[[name]]
    if (is.null(.v) || identical(as.double(.v), default)) {
      return(value)
    }
    if (!identical(as.double(value), default) && !identical(as.double(value), as.double(.v))) {
      stop("'", name, "' is the deprecated name of '", new, "', use only '", new, "'", call. = FALSE)
    }
    warning("'", name, "' is deprecated, use '", new, "'", call. = FALSE)
    .v
  }
  list(low = .old("agqLow", "llikLow", low, -Inf), high = .old("agqHi", "llikHi", high, Inf))
}

#' Log-likelihood clamp of a FOCEI-family control
#'
#' @param control a control, or a list; one saved before the rename holds
#'   `agqLow`/`agqHi`
#' @return `c(low, high)`, infinite where there is no bound
#' @noRd
.llikClamp <- function(control) {
  .get <- function(new, old, default) {
    .v <- control[[new]]
    if (is.null(.v)) {
      .v <- control[[old]]
    }
    if (is.null(.v)) default else as.double(.v)
  }
  c(.get("llikLow", "agqLow", -Inf), .get("llikHi", "agqHi", Inf))
}

#' Does the fit clamp its quadrature nodes?
#'
#' @param ui rxode2 ui with the fit's control
#' @return `TRUE` when `llikLow` or `llikHi` is finite
#' @noRd
.llikClampOn <- function(ui) {
  .names <- c("llikLow", "llikHi", "agqLow", "agqHi")
  .ctl <- lapply(stats::setNames(.names, .names), function(.n) rxode2::rxGetControl(ui, .n, NULL))
  any(is.finite(.llikClamp(.ctl)))
}

#' Does a Laplace fit (one node) clamp its log-likelihood?
#'
#' Only the AGQ kernels apply the clamp, so its derivatives are finite
#' differences.
#' @param ui rxode2 ui with the fit's control
#' @return logical
#' @noRd
.llikClampLaplace <- function(ui) {
  as.integer(rxode2::rxGetControl(ui, "nAGQ", 1L)) <= 1L && .llikClampOn(ui)
}

#' Remove the clamp from a control that is rebuilt without quadrature nodes
#' @param control a FOCEI-family control
#' @return `control` with `llikLow`/`llikHi` at no bound
#' @noRd
.llikClampOff <- function(control) {
  control$agqLow <- NULL
  control$agqHi <- NULL
  control$llikLow <- -Inf
  control$llikHi <- Inf
  control
}

#' The clamp a control asks for, without saem's default upper bound
#' @param control a control
#' @return `c(low, high)`, infinite where nothing is asked for
#' @noRd
.llikClampAsked <- function(control) {
  .ask <- .llikClamp(control)
  if (inherits(control, "saemControl") && .ask[2] == .saemLlikHi) {
    .ask[2] <- Inf
  }
  .ask
}

#' Stop when a control asks for a clamp its method does not apply
#' @param control a control
#' @param method the method, as named in the message
#' @return nothing, called for the error
#' @noRd
.llikClampRefuse <- function(control, method) {
  if (any(is.finite(.llikClampAsked(control)))) {
    stop("'llikLow'/'llikHi' are not supported by ", method, call. = FALSE)
  }
  invisible(NULL)
}

#' Requests that only simulate or tabulate, so a fit's clamp does not matter
#' @noRd
.llikClampNotEst <- c("rxSolve", "simulate", "simulation", "predict", "output", "tableControl")

#' Stop when validating a control for `est` loses the clamp it asked for
#'
#' A control of another method can be replaced by the defaults of `est`.
#' @param control the control passed to `est`
#' @param valid the validated control
#' @param est estimation method
#' @return nothing, called for the error
#' @noRd
.llikClampCheckEst <- function(control, valid, est) {
  if (!is.list(control) || est[1] %in% .llikClampNotEst) {
    return(invisible(NULL))
  }
  .ask <- .llikClampAsked(control)
  .got <- if (is.list(valid)) .llikClamp(valid) else c(-Inf, Inf)
  if (any(is.finite(.ask) & .ask != .got)) {
    if (is.list(valid) && (isTRUE(valid$nAGQ > 0) || inherits(valid, "saemControl"))) {
      stop("'llikLow'/'llikHi' of ", class(control)[1], "() do not carry over to est=\"", est[1], "\"", call. = FALSE)
    }
    .llikClampRefuse(control, paste0("est=\"", est[1], "\""))
  }
  invisible(NULL)
}

#' Check the bounds given to a control constructor
#' @param llikLow,llikHi the bounds
#' @return nothing, called for the error
#' @noRd
.llikClampAssert <- function(llikLow, llikHi) {
  checkmate::assertNumeric(llikLow, len = 1, any.missing = FALSE)
  checkmate::assertNumeric(llikHi, len = 1, any.missing = FALSE)
  if (llikLow >= llikHi) {
    stop("'llikLow' must be less than 'llikHi'", call. = FALSE)
  }
  invisible(NULL)
}

#' Default `saemControl(llikHi=)`, `_saemLlikHiDefault` in src/saem.cpp
#' @noRd
.saemLlikHi <- 700

#' The bounds a saem fit applies in every step
#'
#' @param ui rxode2 ui with the fit's `saemControl()`
#' @return `c(low, high)`, or `NULL` for the default bounds.  An error when
#'   bounds are asked for and no endpoint reports a log-likelihood.
#' @noRd
.saemLlikClamp <- function(ui) {
  .low <- as.double(rxode2::rxGetControl(ui, "llikLow", -Inf))
  .high <- as.double(rxode2::rxGetControl(ui, "llikHi", .saemLlikHi))
  if (.low == -Inf && .high == .saemLlikHi) {
    return(NULL)
  }
  if (!.saemGeneralLik(ui)) {
    if (is.finite(.low) || is.finite(.high)) {
      stop("'llikLow'/'llikHi' in est=\"saem\" need a non-normal endpoint, such as ll()", call. = FALSE)
    }
    return(NULL)
  }
  c(.low, .high)
}

#' Stop when a covariance would evaluate the likelihood of a saem fit without
#' the bounds it was estimated under
#' @param fit nlmixr2 fit
#' @param method the covariance, as named in the message
#' @return nothing, called for the error
#' @noRd
.saemClampCovRefuse <- function(fit, method) {
  if (inherits(fit$control, "saemControl")) {
    .llikClampRefuse(fit$control, method)
  }
  invisible(NULL)
}

#' Give the deprecated `foceiControl(stateTrim=)` to `rxControl(stateTrim=)`
#'
#' @param stateTrim the deprecated argument, or `NULL`
#' @param rxControl the fit's `rxControl()`
#' @return the value for `rxControl`, or `NULL` when nothing was asked for (the
#'   `Inf` of a control saved before the argument was deprecated)
#' @noRd
.foceiStateTrim <- function(stateTrim, rxControl) {
  if (is.null(stateTrim)) {
    return(NULL)
  }
  checkmate::assertNumeric(stateTrim, min.len = 1, max.len = 2, any.missing = FALSE)
  if (all(is.infinite(stateTrim))) {
    return(NULL)
  }
  warning("'stateTrim' is deprecated, use 'rxControl(stateTrim=)'", call. = FALSE)
  .old <- rxControl$stateTrim
  if (any(is.finite(.old)) && !isTRUE(all.equal(.old, stateTrim))) {
    stop("'stateTrim' differs from 'rxControl(stateTrim=)'; give only 'rxControl(stateTrim=)'", call. = FALSE)
  }
  as.double(stateTrim)
}
