# Record the control each decoupled covariance recompute is handed, passing the
# call through; `.covRecomputeSeen$ctl` lists them in call order.
.covRecomputeSeen <- new.env(parent = emptyenv())
.recordCovRecompute <- function(env = parent.frame()) {
  .orig <- .covRecompute
  .covRecomputeSeen$ctl <- list()
  testthat::local_mocked_bindings(
    .covRecompute = function(fit, method, control = NULL) {
      .covRecomputeSeen$ctl <- c(.covRecomputeSeen$ctl, list(control))
      .orig(fit, method, control)
    },
    .package = "nlmixr2est",
    .env = env
  )
}
