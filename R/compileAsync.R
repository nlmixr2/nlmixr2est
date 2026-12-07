#' rxode2's background-compile entry point `name` (nlmixr2/rxode2#1926)
#'
#' @param name function name in the rxode2 namespace
#' @return the function, or NULL when the installed rxode2 predates it
#' @noRd
.nlmixr2estCompileAsyncFun <- function(name) {
  get0(name, envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
}

#' The fit's background-compile cores
#'
#' `rxControl(compileCores=)`, or `rxControl(cores=)` when it is unset (or the
#' installed rxode2 has no `compileCores`); 0 means the rxode2 thread setting.
#' @param ui rxode2 UI holding the fit's control
#' @return integer
#' @noRd
.nlmixr2estCompileCores <- function(ui) {
  .ctl <- tryCatch(rxode2::rxGetControl(ui, "rxControl", NULL), error = function(e) NULL)
  .c <- .ctl$compileCores
  if (is.null(.c)) {
    .c <- .ctl$cores
  }
  .c <- suppressWarnings(as.integer(.c)[1])
  if (is.na(.c)) 0L else .c
}

#' Open a background-compile scope
#'
#' rxode2 only opens it when `options(rxode2.compile.async)` is on and the
#' number of compile jobs is above 0; otherwise compiles stay synchronous.
#' @param cores the fit's compile cores (`.nlmixr2estCompileCores()`; 0 or NULL:
#'   the rxode2 thread setting), from which rxode2 sets how many builds run at once; dropped for an
#'   rxode2 whose scope does not take it
#' @return token for `.nlmixr2estCompileAsyncEnd()`, or NULL without rxode2 support
#' @noRd
.nlmixr2estCompileAsyncBegin <- function(cores = NULL) {
  .f <- .nlmixr2estCompileAsyncFun(".rxCompileAsyncBegin")
  if (is.null(.f)) {
    NULL
  } else if ("cores" %in% names(formals(.f))) {
    .f(cores = cores)
  } else {
    .f()
  }
}

#' Close a background-compile scope, joining every pending build
#'
#' @param tok token from `.nlmixr2estCompileAsyncBegin()`
#' @return invisible NULL; raises the error of a failed build
#' @noRd
.nlmixr2estCompileAsyncEnd <- function(tok) {
  .f <- .nlmixr2estCompileAsyncFun(".rxCompileAsyncEnd")
  if (!is.null(tok) && !is.null(.f)) {
    .f(tok)
  }
  invisible()
}

#' Join a model's pending background build now
#'
#' For a compile inside a `tryCatch()` fallback: a failed build has to raise there,
#' as a synchronous one would, not at the end of the scope.
#' @param model compiled rxode2 model
#' @return `model`, invisibly
#' @noRd
.nlmixr2estCompileAsyncJoin <- function(model) {
  .f <- .nlmixr2estCompileAsyncFun(".rxCompileAsyncJoinModel")
  if (!is.null(.f) && inherits(model, "rxode2")) {
    .f(model)
  }
  invisible(model)
}

#' Evaluate `expr` with model compiles running in the background
#'
#' Every build is joined before returning, so a failed one errors here.  When
#' `expr` itself errors, the pending builds are still joined (their errors dropped)
#' and the original error propagates.
#' @param expr code that compiles models; must not call `on.exit()`
#' @param cores the fit's compile cores (see `.nlmixr2estCompileAsyncBegin()`)
#' @return value of `expr`
#' @noRd
.nlmixr2estWithCompileAsync <- function(expr, cores = NULL) {
  .tok <- .nlmixr2estCompileAsyncBegin(cores)
  .done <- FALSE
  on.exit(if (!.done) try(.nlmixr2estCompileAsyncEnd(.tok), silent = TRUE), add = TRUE)
  .ret <- expr
  .done <- TRUE
  .nlmixr2estCompileAsyncEnd(.tok)
  .ret
}
