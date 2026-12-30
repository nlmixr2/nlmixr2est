test_that("the pruned symengine environment is derived once per ui, and every caller gets its own copy", {
  skip_if_not_installed("symengine")
  .mod <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(center) <- -cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod))
  .g <- nlmixr2global
  .p <- .g$pruneCache
  .g$pruneCache <- NULL
  on.exit(.g$pruneCache <- .p, add = TRUE)
  .calls <- 0L
  .orig <- .loadSymengine
  local_mocked_bindings(
    .loadSymengine = function(...) {
      .calls <<- .calls + 1L
      .orig(...)
    }
  )
  .a <- .ui$loadPruneSens
  .b <- .ui$loadPruneSens
  expect_identical(.calls, 1L)
  expect_s3_class(.a, "rxS")
  expect_false(identical(.a, .b))
  expect_identical(sort(ls(.a, all.names = TRUE)), sort(ls(.b, all.names = TRUE)))
  # an assignment into one copy is not seen by the next
  assign("rx_marker_", 1, envir = .a)
  expect_false(exists("rx_marker_", envir = .ui$loadPruneSens, inherits = FALSE))
  # the build flags are part of the key
  .o <- .g$rxPredLlik
  on.exit(.g$rxPredLlik <- .o, add = TRUE)
  .g$rxPredLlik <- TRUE
  .ui$loadPruneSens
  expect_identical(.calls, 2L)
  .g$rxPredLlik <- .o
  .ui$loadPruneSens
  expect_identical(.calls, 2L)
  # so is the control's propZero, which changes the residual zero guard of the pruned model
  assign("control", list(propZero = "legacy"), envir = .ui)
  .ui$loadPruneSens
  expect_identical(.calls, 3L)
  # and the ui itself: another ui of the same model builds its own
  .ui2 <- rxode2::rxUiDecompress(rxode2::rxode2(.mod))
  .ui2$loadPruneSens
  expect_identical(.calls, 4L)
  # nothing is kept on the ui, which is compressed into the fit and saved with it
  expect_false(any(grepl("Cache$", ls(.ui, all.names = TRUE))))
})

test_that(".foceiOuterDirs is memoised per ui and caller, and not kept on the ui", {
  skip_if_not_installed("symengine")
  .mod <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(center) <- -cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod))
  .g <- nlmixr2global
  .p <- .g$outerDirsCache
  .g$outerDirsCache <- NULL
  on.exit(.g$outerDirsCache <- .p, add = TRUE)
  .calls <- 0L
  .orig <- .foceiOuterDirsBuild
  local_mocked_bindings(
    .foceiOuterDirsBuild = function(...) {
      .calls <<- .calls + 1L
      .orig(...)
    }
  )
  .a <- .foceiOuterDirs(.ui, "focei")
  .b <- .foceiOuterDirs(.ui, "focei")
  expect_identical(.calls, 1L)
  expect_identical(.a, .b)
  .foceiOuterDirs(.ui, "vae")
  expect_identical(.calls, 2L)
  # what the set-up writes into the control between the calls is not part of the key
  assign("control", list(adjointGrad = TRUE, foceiMuModel = "lin", neta = 1L, etaPolish = "none"), envir = .ui)
  .foceiOuterDirs(.ui, "focei")
  .n <- .calls
  assign("control", list(adjointPassed = TRUE, foceiMuGroupTheta = 1L, neta = 2L), envir = .ui)
  expect_identical(.foceiOuterDirs(.ui, "focei"), .a)
  expect_identical(.calls, .n)
  # a control the direction set reads is
  assign("control", list(fo = TRUE), envir = .ui)
  expect_null(.foceiOuterDirs(.ui, "focei"))
  expect_identical(.calls, .n + 1L)
  expect_false(any(grepl("Cache$", ls(.ui, all.names = TRUE))))
})
