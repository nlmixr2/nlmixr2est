# Does the installed rxode2 keep each unordered third-order triple once
# (`.rxSens(symmetric = TRUE)` with `vars3`, nlmixr2/rxode2#2169)?  Probed on a small model:
# without it the symmetric third-order grid has the full grid's size and the test of the
# smaller ll() layout skips.
.rxodeSensThirdOk <- local({
  .ok <- NULL
  function() {
    if (is.null(.ok)) {
      .ok <<- tryCatch(
        {
          .ns <- asNamespace("rxode2")
          .v <- c("eta.cl", "eta.v", "tka")
          .v2 <- .v[1:2]
          .s <- .ns$.rxLoadPrune(
            rxode2::rxModelVars(rxode2::rxode2(
              "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
               d/dt(depot) = -ka*depot; d/dt(center) = ka*depot - cl/v*center; cp = center/v"
            )),
            FALSE,
            pkTime = TRUE
          )
          .ns$.rxJacobian(.s, .v)
          .ns$.rxSens(.s, .v, prune = FALSE)
          .ns$.rxSens(.s, .v, .v2, prune = FALSE)
          .full <- .ns$.rxSens(.s, .v, .v2, .v2, prune = FALSE)
          .sym <- .ns$.rxSens(.s, .v, .v2, .v2, symmetric = TRUE, prune = FALSE)
          length(.sym) < length(.full)
        },
        error = function(e) FALSE
      )
    }
    .ok
  }
})
skip_if_no_sens_third <- function() {
  testthat::skip_if_not(.rxodeSensThirdOk(), "rxode2 without symmetric third-order sensitivities (nlmixr2/rxode2#2169)")
}
