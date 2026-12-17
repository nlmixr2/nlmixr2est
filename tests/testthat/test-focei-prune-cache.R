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
  .g <- nlmixr2global
  .o <- .g$rxPredLlik
  on.exit(.g$rxPredLlik <- .o, add = TRUE)
  .g$rxPredLlik <- TRUE
  .ui$loadPruneSens
  expect_identical(.calls, 2L)
  # so is the control's propZero, which changes the residual zero guard of the pruned model
  .g$rxPredLlik <- .o
  .ui$loadPruneSens
  .ui$loadPruneSens
  expect_identical(.calls, 3L)
  assign("control", list(propZero = "legacy"), envir = .ui)
  .ui$loadPruneSens
  expect_identical(.calls, 4L)
})
