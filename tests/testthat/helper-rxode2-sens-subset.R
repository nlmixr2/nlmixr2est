# Does the installed rxode2 keep a symmetric second-order grid over a subset of the directions
# (`.rxSens(symmetric = TRUE)` with `vars2` a proper subset of `vars`, nlmixr2/rxode2#2167)?
# Without it the minimal grid has the full grid's size; tests of the smaller layout skip.
.rxodeSensSubsetOk <- local({
  .ok <- NULL
  function() {
    if (is.null(.ok)) {
      .ok <<- tryCatch(
        {
          .ns <- asNamespace("rxode2")
          .v <- c("eta.cl", "eta.v", "tka")
          .code <- c(
            "ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
            "d/dt(depot) = -ka*depot; d/dt(center) = ka*depot - cl/v*center",
            "cp = center/v"
          )
          .m <- rxode2::rxode2(paste(.code, collapse = "\n"))
          .s <- .ns$.rxLoadPrune(rxode2::rxModelVars(.m), FALSE, pkTime = TRUE)
          .ns$.rxJacobian(.s, .v)
          .ns$.rxSens(.s, .v, prune = FALSE)
          .full <- .ns$.rxSens(.s, .v, .v[1:2], prune = FALSE)
          .sym <- .ns$.rxSens(.s, .v, .v[1:2], symmetric = TRUE, prune = FALSE)
          length(.sym) < length(.full)
        },
        error = function(e) FALSE
      )
    }
    .ok
  }
})
skip_if_no_sens_subset <- function() {
  testthat::skip_if_not(
    .rxodeSensSubsetOk(),
    "rxode2 without symmetric sensitivities over a subset of directions (nlmixr2/rxode2#2167)"
  )
}
