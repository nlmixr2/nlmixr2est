# Record the control each decoupled covariance recompute is handed, passing the
# call through; `.covRecomputeSeen$ctl` lists them in call order.  Calling it
# again in the same test only clears the record.
.covRecomputeSeen <- new.env(parent = emptyenv())
.recordCovRecompute <- function(env = parent.frame()) {
  .covRecomputeSeen$ctl <- list()
  .orig <- .covRecompute
  if (isTRUE(attr(.orig, "covRecomputeSeen"))) {
    return(invisible())
  }
  .mock <- function(fit, method, control = NULL) {
    .covRecomputeSeen$ctl <- c(.covRecomputeSeen$ctl, list(control))
    .orig(fit, method, control)
  }
  attr(.mock, "covRecomputeSeen") <- TRUE
  testthat::local_mocked_bindings(.covRecompute = .mock, .package = "nlmixr2est", .env = env)
}
