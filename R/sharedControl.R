#' Get valid nlmixr control object
#'
#' @param control nlmixr control object
#'
#' @param est Estimation routine
#'
#' @return Valid control object based on estimation method run.
#'
#' @details
#'
#' This is based on running the S3 method `getValidNlmixrCtl()` the
#'  `control` object is put into a list and the class of this new list
#'  is `c(est, "getValidNlmixrControl")`
#'
#' @export
getValidNlmixrControl <- function(control, est) {
  .ret <- list(control)
  class(.ret) <- c(est, "getValidNlmixrControl")
  .ret <- getValidNlmixrCtl(.ret)
  .llikClampCheckEst(control, .ret, est)
  .ret
}

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl <- function(control) {
  UseMethod("getValidNlmixrCtl")
}

#' Validate the control of an estimation method
#'
#' The body of most `getValidNlmixrCtl()` methods.  `NULL` gives the default
#' control and a plain list is passed to the constructor.  A control of the
#' method's own class is rebuilt; one of a `convert` class is converted, by
#' `convertFun` or else by passing its fields to the constructor; anything
#' else is replaced by the default, with a message.
#' @param control the list `getValidNlmixrControl()` dispatches on
#' @param ctl name of the method's control constructor, which is also the
#'   class of its control
#' @param est method named in the message about an invalid control
#' @param convert classes of the controls that are converted
#' @param convertFun `function(control, ctl)` converting one, or `NULL`
#' @return the validated control
#' @noRd
.getValidCtl <- function(control, ctl, est = class(control)[1], convert = character(0), convertFun = NULL) {
  .fun <- get(ctl, mode = "function")
  .ctl <- control[[1]]
  if (is.null(.ctl)) {
    .ctl <- .fun()
  }
  if (is.null(attr(.ctl, "class")) && is(.ctl, "list")) {
    .ctl <- do.call(ctl, .ctl)
  }
  if (inherits(.ctl, ctl)) {
    return(do.call(.fun, .ctl))
  }
  if (inherits(.ctl, convert)) {
    .minfo(paste0("converting ", class(.ctl)[1], " to ", ctl))
    if (is.function(convertFun)) {
      return(convertFun(.ctl, ctl))
    }
    class(.ctl) <- NULL
    return(do.call(.fun, .ctl))
  }
  .minfo(paste0("invalid control for `est=\"", est, "\"`, using default"))
  .fun()
}

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.focei <- function(control) .getValidCtl(control, "foceiControl")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.nlme <- function(control) .getValidCtl(control, "nlmeControl", "nlme")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.saem <- function(control) .getValidCtl(control, "saemControl", "saem")

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.rxSolve <- function(control) {
  .ctl <- control
  class(.ctl) <- NULL
  .ctl <- .ctl[[1]]
  .env <- nlmixr2global$nlmixrEvalEnv$envir
  if (!is.environment(.env)) {
    .env <- parent.frame(1)
  }
  if (is.null(.ctl)) {
    .ctl <- rxControl(envir = .env)
  }
  if (is.null(attr(.ctl, "class")) && is(.ctl, "list")) {
    .ctl <- do.call(rxode2::rxControl, .ctl)
    .ctl$envir <- .env
  }
  if (!inherits(.ctl, "rxControl")) {
    .ctl <- .ctl$rxControl
    if (!inherits(.ctl, "rxControl")) {
      .minfo(paste0("invalid control for `est=\"", class(control)[1], "\"`, using default"))
      .ctl <- rxode2::rxControl(envir = .env)
    } else {
      .ctl <- do.call(rxode2::rxControl, .ctl)
      .ctl$envir <- .env
    }
  } else {
    .ctl <- do.call(rxode2::rxControl, .ctl)
    .ctl$envir <- .env
  }
  .ctl
}

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.simulate <- getValidNlmixrCtl.rxSolve

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.simulation <- getValidNlmixrCtl.rxSolve

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.predict <- getValidNlmixrCtl.rxSolve


#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.tableControl <- function(control) {
  .ctl <- control[[1]]
  if (is.null(.ctl)) {
    .ctl <- tableControl()
  }
  if (is.null(attr(.ctl, "class")) && is(.ctl, "list")) {
    .ctl <- do.call(tableControl, .ctl)
  }
  if (!inherits(.ctl, "tableControl")) {
    .minfo("invalid control for table, using default")
    .ctl <- tableControl()
  } else {
    .ctl <- do.call(tableControl, .ctl)
  }
  .ctl
}

#' @rdname getValidNlmixrControl
#' @export
getValidNlmixrCtl.default <- function(control) {
  .cls <- class(control)[1]
  # An unknown est= reaches here before nlmixr2Est dispatch; show the tagged,
  # category-grouped list of available methods (issue #750) when one exists.
  .lines <- .nlmixr2EstTypeLines(current = .cls)
  if (length(.lines) > 0L) {
    stop(
      "nlmixr2 estimation `est=\"",
      .cls,
      "\"` is not supported; available methods:\n",
      paste(.lines, collapse = "\n"),
      call. = FALSE
    )
  }
  stop(
    "do not know how to validate control for `est=\"",
    .cls,
    "\"`, please add `getValidNlmixrCtl.",
    .cls,
    "` method",
    call. = FALSE
  )
}

#'  Get specified control structure from reference
#'
#' @param ref Reference control
#' @param ... Other arguments for new control
#' @return List for new control object
#' @author Matthew L. Fidler
#' @noRd
.getControlFromDots <- function(ref, ...) {
  .in <- list(...)
  .out <- vector(mode = "list")
  for (.n in names(ref)) {
    .w <- which(names(.in) == .n)
    if (length(.w) == 1L) {
      .out[[.n]] <- .in[[.w]]
      .in <- .in[-.w]
    }
  }
  return(list(ctl = .out, rest = .in))
}

# integer codes of the scaleType and normType options, which C++ reads
.scaleTypeIdx <- c("norm" = 1L, "nlmixr2" = 2L, "mult" = 3L, "multAdd" = 4L)
.normTypeIdx <- c("rescale2" = 1L, "rescale" = 2L, "mean" = 3L, "std" = 4L, "len" = 5L, "constant" = 6L)

#' Integer code of a control option given as a code or a name
#'
#' @param value the option as given
#' @param idx the name -> code map
#' @param choice `match.arg()` of the option in the calling control; it is a
#'   promise, forced only when `value` is not a code
#' @return the integer code
#' @noRd
.ctlIdx <- function(value, idx, choice) {
  if (checkmate::testIntegerish(value, len = 1, lower = 1, upper = length(idx), any.missing = FALSE)) {
    return(as.integer(value))
  }
  idx[[choice]]
}

#' Smallest `sigdig` a derived tolerance uses
#'
#' A smaller `sigdig` would loosen the ODE and optimizer tolerances past what a
#' fit can still converge with, so every `sigdig`-derived tolerance floors it here.
#' @noRd
.sigdigTolMin <- 2

#' `sigdig` floored at `.sigdigTolMin` for deriving a tolerance
#'
#' @param sigdig optimization significant digits (`NULL` and `NA` pass through)
#' @return the significant digits the tolerance is derived from
#' @noRd
.sigdigTol <- function(sigdig) {
  if (is.null(sigdig)) {
    return(NULL)
  }
  pmax(sigdig, .sigdigTolMin)
}

#' Optimizer convergence tolerance derived from `sigdig`
#'
#' `10^(-sigdig)`, the `sqrt()` of the ODE `rtol` that `sigdig` sets, so the
#' optimizer converges to the precision the solve can support.  Shared so every
#' estimation method's optimizer ties to `sigdig` the same way.
#' @param sigdig optimization significant digits
#' @return the tolerance
#' @noRd
.sigdigOptTol <- function(sigdig) 10^(-.sigdigTol(sigdig))

#' L-BFGS-B `factr` derived from `sigdig`
#'
#' Two orders tighter than `10^-sigdig`, as `foceiControl(lbfgsFactr=)`:
#' `factr` tests one step's objective reduction, so `10^-sigdig` stops early.
#' @param sigdig optimization significant digits
#' @param floor smallest `factr` returned
#' @return the `factr` value (`10^(-sigdig-2) / .Machine$double.eps`)
#' @noRd
.sigdigFactr <- function(sigdig, floor = 1) {
  max(10^(-.sigdigTol(sigdig) - 2) / .Machine$double.eps, floor)
}

#' Scale a tuned default tolerance by `sigdig` around `sigdig = 4`
#'
#' Reproduces the method's historic tuned tolerance at `sigdig = 4` and
#' tightens/loosens it by one order of magnitude per significant digit
#' (`default * 10^(4 - sigdig)`).  Used where a method's optimizer default is a
#' tuned value rather than the FOCEi `10^-sigdig` formula (nlm, nls, nlme).
#'
#' The anchor is 4, NOT the package default `sigdig` (3): at the default these
#' tolerances therefore sit one order looser than their historic values, which is
#' the intent -- `est="nls"` opts out by keeping `sigdig = 4` as ITS default,
#' because its LM step is sensitive to solver noise.
#' @param default the tolerance at `sigdig = 4`
#' @param sigdig optimization significant digits
#' @return the scaled tolerance
#' @noRd
.sigdigScale <- function(default, sigdig) default * 10^(4 - .sigdigTol(sigdig))

#' Set one tolerance field of an `rxControl`, unless the user supplied it
#'
#' @param rxControl an `rxode2::rxControl()` object
#' @param field name of the tolerance field
#' @param value the tolerance; recycled to the length of the existing field
#' @param skip field names the user set explicitly, which are left untouched
#' @return `rxControl`, with `field` replaced unless it is in `skip`
#' @noRd
.rxControlSetTol <- function(rxControl, field, value, skip) {
  if (!(field %in% skip)) {
    rxControl[[field]] <- rep_len(value, length(rxControl[[field]]))
  }
  rxControl
}

#' Scale ODE solver tolerances from the optimization `sigdig`
#'
#' An objective solved to relative error `rtol` locates its minimum only to about
#' `sqrt(rtol)`, so an optimizer converging to `10^-sigdig` needs
#' `rtol = 10^(-2*sigdig)`; `atol` sits two orders below and the result is
#' floored at `rtol = 1e-12`.  At the default `sigdig = 3` this is rxode2's own
#' `rtol = 1e-6`, `atol = 1e-8` (issue #1131: the former `rtol = 10^-sigdig`
#' biased the FOCEi objective by up to ~5 units).  Sensitivity solves match the
#' main solve; steady-state solves run one order looser.
#' @param rxControl an `rxode2::rxControl()` object (modified and returned)
#' @param sigdig optimization significant digits; `NULL` leaves `rxControl` as-is
#' @param skip character vector of tolerance field names the user set explicitly
#'   (e.g. from a `rxControl = list(atol = ...)`); these are left untouched so an
#'   explicit `atol`/`rtol` overrides the `sigdig`-derived value
#' @return `rxControl` with ODE solver tolerances set from `sigdig`
#' @noRd
.rxControlScaleSigdig <- function(rxControl, sigdig, skip = character(0)) {
  if (is.null(sigdig) || is.null(rxControl)) {
    return(rxControl)
  }
  .rtol <- max(10^(-2 * .sigdigTol(sigdig)), 1e-12)
  .atol <- 1e-2 * .rtol
  # only set a tolerance the user did not pass explicitly (skip).  Sensitivity
  # solves match the main solve: the outer gradient and covariance are built from
  # them, so a looser sens tolerance degrades analytic gradient/covariance
  # accuracy (and leaves the optimizer's gradient less accurate than its
  # objective).  Steady-state solves stay one order looser than the main solve.
  rxControl <- .rxControlSetTol(rxControl, "rtol", .rtol, skip)
  rxControl <- .rxControlSetTol(rxControl, "atol", .atol, skip)
  rxControl <- .rxControlSetTol(rxControl, "rtolSens", .rtol, skip)
  rxControl <- .rxControlSetTol(rxControl, "atolSens", .atol, skip)
  rxControl <- .rxControlSetTol(rxControl, "ssRtol", 10 * .rtol, skip)
  rxControl <- .rxControlSetTol(rxControl, "ssAtol", 10 * .atol, skip)
  if (!is.null(rxControl$ssRtolSens)) {
    rxControl <- .rxControlSetTol(rxControl, "ssRtolSens", 10 * .rtol, skip)
  }
  if (!is.null(rxControl$ssAtolSens)) {
    rxControl <- .rxControlSetTol(rxControl, "ssAtolSens", 10 * .atol, skip)
  }
  rxControl
}

# ODE tolerance fields `sigdig` sets
.rxControlTolFields <- c("rtol", "atol", "rtolSens", "atolSens", "ssRtol", "ssAtol", "ssRtolSens", "ssAtolSens")

#' Tighten the sigdig ODE tolerances for an estimated delay() duration
#'
#' Doses make `delay()` jump at `t_dose + tau`; the solver steps over these
#' moving breaking points, so the objective is jagged in `tau` at the usual
#' tolerance (#1300).  Three orders tighter smooths it at little cost.  Only the
#' fields `foceiControl()` derived from `sigdig` (attribute
#' `nlmixr2estSigdigTol`) change; a tolerance the user gave is kept.
#' @param rxControl an `rxode2::rxControl()` object
#' @param sigdig optimization significant digits (`NULL` leaves `rxControl`)
#' @return `rxControl` with the tightened tolerances
#' @noRd
.rxControlDelayLagTol <- function(rxControl, sigdig) {
  .sig <- attr(rxControl, "nlmixr2estSigdigTol")
  if (is.null(sigdig) || is.null(.sig)) {
    return(rxControl)
  }
  # a tagged field changed since still counts as the user's
  .def <- .rxControlScaleSigdig(rxControl, sigdig)
  .sig <- .sig[vapply(
    .sig,
    function(.f) {
      .x <- unname(rxControl[[.f]])
      .d <- unname(.def[[.f]])
      length(.x) == length(.d) && all(abs(.x - .d) <= 1e-8 * abs(.d))
    },
    logical(1)
  )]
  .rxControlScaleSigdig(rxControl, sigdig + 1.5, skip = setdiff(.rxControlTolFields, .sig))
}
