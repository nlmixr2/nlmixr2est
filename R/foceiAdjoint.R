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

#' Does the installed rxode2 carry the seeded adjoint and its continuous engine?
#'
#' The seeded sweep (`.rxAdjointSeeded()`), the companion expansion
#' (`.rxAdjointExpand(vjp =)`) and the engine switch `.rxContAdj()`; an older rxode2
#' keeps every fit on its own gradient.  The engine runs the method the fit chose, so
#' no method is excluded here: a subject the engine cannot reverse (delay, `mtime()`,
#' ...) is declined by rxode2.
#' @return logical
#' @noRd
.foceiAdjointRxOk <- function() {
  .expand <- .nmRxFun(".rxAdjointExpand")
  !is.null(.nmRxFun(".rxAdjointSeeded")) &&
    !is.null(.nmRxFun(".rxContAdj")) &&
    !is.null(.expand) &&
    all(c("vjp", "hvp", "outputs") %in% names(formals(.expand)))
}

#' The method's name as `odeMethodToInt()` lists it (messages)
#' @param method integer method
#' @return character
#' @noRd
.foceiMethodName <- function(method) {
  .m <- suppressWarnings(as.integer(method))
  if (length(method) == 1L && !is.null(names(method)) && nzchar(names(method))) {
    return(names(method))
  }
  .tab <- tryCatch(rxode2::odeMethodToInt(NULL), error = function(e) integer(0))
  .n <- names(.tab)[match(.m, .tab)]
  if (length(.n) != 1L || is.na(.n)) as.character(.m) else .n
}

#' Why `adjointGrad = TRUE` runs no adjoint route in this fit
#'
#' No route is built yet, so every request declines; the reason names the first thing
#' that rules it out: the installed rxode2, else the build.
#' @param rxControl the fit's `rxControl()`
#' @return list(why, method) with the reason and the method name the fit keeps
#' @noRd
.foceiAdjointDecline <- function(rxControl) {
  .m <- rxControl$method
  if (is.null(.m)) {
    .m <- 2L
  }
  .nm <- .foceiMethodName(.m)
  .why <- if (!.foceiAdjointRxOk()) {
    "this rxode2 has no continuous adjoint"
  } else {
    "this nlmixr2est has no adjoint route"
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
  if (!isTRUE(rxode2::rxGetControl(ui, "adjointGrad", FALSE))) {
    return(invisible(NULL))
  }
  .d <- .foceiAdjointDecline(rxode2::rxGetControl(ui, "rxControl", rxode2::rxControl()))
  .m <- sprintf("adjointGrad: %s; using the adjointGrad = FALSE gradient on '%s'", .d$why, .d$method)
  .minfo(.m)
  invisible(.m)
}
