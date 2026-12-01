#' An rxode2 function that older rxode2 versions lack, or `NULL`
#'
#' The adjoint routes call rxode2 internals that only a recent rxode2 has; looking
#' them up by name lets the package load, check and fit without them.
#' @param name function name in the rxode2 namespace
#' @return the function, or `NULL`
#' @noRd
.nmRxFun <- function(name) {
  get0(name, envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
}

#' Does the installed rxode2 carry the seeded discrete adjoint the routes need?
#'
#' The seeded sweep (`.rxAdjointSeeded()`) and the companion expansion
#' (`.rxAdjointExpand(vjp =)`); an older rxode2 keeps every fit on its own gradient.
#' @return logical
#' @noRd
.foceiAdjointRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  !is.null(.nmRxFun(".rxAdjointSeeded")) &&
    !is.null(.nmRxFun(".rxSetErrNeq")) &&
    !is.null(.expand) &&
    all(c("vjp", "hvp", "outputs") %in% names(formals(.expand)))
}

# rxode2 methods with an exact seeded adjoint on every route (the explicit rk4s fill),
# then those whose adjoint is exact on some routes only (autos, the implicit-RK fills)
.foceiAdjointSNames <- c(
  "dop853s",
  "dop5s",
  "rk4s",
  "eulers",
  "midpoints",
  "heuns",
  "rk3s",
  "rk43s",
  "ck54s",
  "bs32s",
  "vern65s",
  "vern76s",
  "dop87s",
  "dop54s",
  "vern98s",
  "f78s",
  "f45s",
  "t54s",
  "pp54s",
  "pp54bs",
  "bs54s",
  "ss54s",
  "dp65s",
  "c65s",
  "tp64s",
  "v65rs",
  "dverk65s",
  "tf65s",
  "tp75s",
  "v76rs",
  "ss76s",
  "v78s",
  "dverk78s",
  "dp85s",
  "tp86s",
  "v87es",
  "v87rs",
  "ev87s",
  "k87s",
  "v89s",
  "t98as",
  "v98rs",
  "s98s",
  "c108s",
  "b109s",
  "s1110as",
  "o129s"
)
.foceiAdjointSNamesAuto <- c(
  "autos",
  "radauiia5s",
  "sdirk43s",
  "gauss6s",
  "iiic6s",
  "geng5s",
  "backwardEulers",
  "ros4s"
)
.foceiAdjointSCodes <- new.env(parent = emptyenv())

#' The seeded-adjoint (`s`) method an adjoint fit solves a base ODE method with
#'
#' The method itself when it is one of `.foceiAdjointSNames`, else its `s` variant
#' (base + 200) when that is one.  liblsoda and lsoda take `dop853s`.  Any other method
#' has none: NA.  Names the installed rxode2 does not know are left out.
#' @param method integer method (`rxControl()$method`)
#' @return integer s-method, or NA_integer_
#' @noRd
.foceiAdjointSMethod <- function(method) {
  .codes <- .foceiAdjointSCodes$codes
  if (is.null(.codes)) {
    .codes <- vapply(
      c(.foceiAdjointSNames, .foceiAdjointSNamesAuto),
      function(.m) {
        tryCatch(as.integer(rxode2::odeMethodToInt(.m)), error = function(e) NA_integer_)
      },
      integer(1)
    )
    .codes <- .codes[!is.na(.codes)]
    .foceiAdjointSCodes$codes <- .codes
  }
  method <- suppressWarnings(as.integer(method))
  if (length(method) != 1L || is.na(method)) return(NA_integer_)
  if (method %in% c(1L, 2L, 202L)) {
    return(if ("dop853s" %in% names(.codes)) .codes[["dop853s"]] else NA_integer_)
  }
  if (method %in% .codes) return(method)
  if (method < 200L && (method + 200L) %in% .codes) return(method + 200L)
  NA_integer_
}

#' The method's name as `odeMethodToInt()` lists it (messages)
#' @param method integer method
#' @return character
#' @noRd
.foceiMethodName <- function(method) {
  .m <- suppressWarnings(as.integer(method))
  if (length(method) == 1L && !is.null(names(method)) && nzchar(names(method))) return(names(method))
  .tab <- tryCatch(rxode2::odeMethodToInt(NULL), error = function(e) integer(0))
  .n <- names(.tab)[match(.m, .tab)]
  if (length(.n) != 1L || is.na(.n)) as.character(.m) else .n
}

#' Why `adjointGrad = TRUE` runs no adjoint route in this fit
#'
#' No adjoint route is built yet, so every request declines; the reason names the first
#' thing that rules it out: the installed rxode2, then the solve method, else the build.
#' @param rxControl the fit's `rxControl()`
#' @return list(why, method) with the reason and the method name the fit keeps
#' @noRd
.foceiAdjointDecline <- function(rxControl) {
  .m <- rxControl$method
  if (is.null(.m)) .m <- 2L
  .nm <- .foceiMethodName(.m)
  if (!.foceiAdjointRxOk()) {
    .why <- "this rxode2 has no seeded discrete adjoint"
  } else if (is.na(.foceiAdjointSMethod(.m)) || isTRUE(rxControl$stiff2 > 0)) {
    if (isTRUE(rxControl$stiff2 > 0)) {
      .nm <- paste0(.nm, "+", .foceiMethodName(rxControl$stiff2))
      .why <- paste0("the AutoSwitch '", .nm, "' has no seeded discrete adjoint")
    } else {
      .why <- paste0("method '", .nm, "' has no seeded discrete adjoint")
    }
  } else {
    .why <- "this nlmixr2est has no adjoint route"
  }
  list(why = .why, method = .nm)
}

#' Say once that an `adjointGrad = TRUE` fit runs no adjoint route
#'
#' The fit keeps the gradient `adjointGrad = FALSE` would use, on the method given.
#' @param ui model UI holding the fit's control
#' @return invisibly the message, or NULL when `adjointGrad` is off
#' @noRd
.foceiAdjointDeclineNote <- function(ui) {
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) return(invisible(NULL))
  .d <- .foceiAdjointDecline(rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl()))
  .m <- sprintf("adjointGrad: %s; keeping the gradient adjointGrad = FALSE takes, on '%s'", .d$why, .d$method)
  .minfo(.m)
  invisible(.m)
}

#' Put the base ODE method back after a seeded-adjoint fit (#1496)
#'
#' The table, residual and prediction solves use models without the adjoint expansion and
#' the base method the user gave; the fit swapped it for its reversible variant
#' (`adjBaseMethod` holds it) after the models were built.
#' @param control the fit's control
#' @param env fit environment
#' @param ret fit result environment
#' @param ui the fit's ui, whose own control is restored as well
#' @return the control with the base method restored
#' @noRd
.foceiAdjointRestore <- function(control, env, ret, ui = NULL) {
  .foceiAdjointErrNeq(0L)
  .base <- NULL
  .uiCtl <- if (is.null(ui)) NULL else tryCatch(ui$control, error = function(e) NULL)
  for (.c in list(control, if (is.environment(env)) env$control, if (is.environment(ret)) ret$control, .uiCtl)) {
    if (!is.null(.c$adjBaseMethod)) .base <- .c$adjBaseMethod
  }
  if (is.null(.base)) return(control)
  # the ui's own control too: later solves and refits from fit$ui use the base method
  if (!is.null(ui)) {
    try({
      .rc <- rxode2::rxGetControl(ui, "rxControl", NULL)
      if (!is.null(.rc)) {
        .rc$method <- .base
        rxode2::rxAssignControlValue(ui, "rxControl", .rc)
      }
      rxode2::rxAssignControlValue(ui, "adjBaseMethod", NULL)
    }, silent = TRUE)
  }
  .fix <- function(.c) {
    if (!is.null(.c) && !is.null(.c$rxControl)) {
      .c$rxControl$method <- .base
      .c$adjBaseMethod <- NULL
    }
    .c
  }
  .fixIn <- function(.e, .n) if (is.environment(.e) && !is.null(.e[[.n]])) assign(.n, .fix(.e[[.n]]), envir = .e)
  .fixIn(env, "control")
  .fixIn(env, "foceiControl0")
  .fixIn(ret, "control")
  .fix(control)
}

#' States the adaptive step control covers in an adjoint fit (#1496)
#'
#' The longest block of states the inner model and the adjoint base both lead with (x,
#' then S_eta in the same order), so S_eta's truncation error is controlled too; at least
#' the model states.
#' @param inner inner model
#' @param adj the outer model's adjoint layout (`base`, `nBase`)
#' @param nx number of model ODE states
#' @return integer
#' @noRd
.foceiAdjointErrStates <- function(inner, adj, nx) {
  .st <- tryCatch(rxode2::rxModelVars(inner)$state, error = function(e) character(0))
  .st <- sub("^rx__sens_(.+)_BY_(ETA_[0-9]+_)__$", "rx_as_\\1_\\2", .st)
  .b <- as.character(adj$base)
  .n <- min(length(.st), length(.b))
  .k <- if (.n == 0L) 0L else {
    .eq <- .st[seq_len(.n)] == .b[seq_len(.n)]
    if (all(.eq)) .n else which(!.eq)[1] - 1L
  }
  # the longest block both lead with; at least the model states
  as.integer(max(.k, nx))
}

#' Explicit-RK step-size control on the leading states only (#1496)
#'
#' Sets the states rxode2's adaptive `s` methods use for step-size control in the next
#' solve setup; `0` restores all states.  A no-op for an rxode2 without it.
#' @param n number of leading states the error norm covers
#' @return invisibly `NULL`
#' @noRd
.foceiAdjointErrNeq <- function(n) {
  .f <- .nmRxFun(".rxSetErrNeq")
  if (!is.null(.f)) .f(as.integer(n))
  invisible(NULL)
}
