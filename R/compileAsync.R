#' rxode2's background-compile entry point `name` (nlmixr2/rxode2#1926)
#'
#' @param name function name in the rxode2 namespace
#' @return the function, or NULL when the installed rxode2 predates it
#' @noRd
.nlmixr2estCompileAsyncFun <- function(name) {
  get0(name, envir = asNamespace("rxode2"), mode = "function", inherits = FALSE)
}

#' Open a background-compile scope
#'
#' rxode2 only opens it under `options(rxode2.compile.async = TRUE)` with
#' `rxode2.compile.jobs` above 0; otherwise compiles stay synchronous.
#' @return token for `.nlmixr2estCompileAsyncEnd()`, or NULL without rxode2 support
#' @noRd
.nlmixr2estCompileAsyncBegin <- function() {
  .f <- .nlmixr2estCompileAsyncFun(".rxCompileAsyncBegin")
  if (is.null(.f)) NULL else .f()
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
#' @return value of `expr`
#' @noRd
.nlmixr2estWithCompileAsync <- function(expr) {
  .tok <- .nlmixr2estCompileAsyncBegin()
  .done <- FALSE
  on.exit(if (!.done) try(.nlmixr2estCompileAsyncEnd(.tok), silent = TRUE), add = TRUE)
  .ret <- expr
  .done <- TRUE
  .nlmixr2estCompileAsyncEnd(.tok)
  .ret
}
