# est = "agq" must keep a laplaceControl (and est = "laplace" an agqControl): the
# user's nAGQ and tolerances used to be silently replaced by the defaults.

nmTest({
  .agqCtlMod <- function() {
    ini({
      tcl <- log(2.7); tv <- log(31.5)
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv)
      d/dt(center) <- -cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("est='agq' keeps the settings of a laplaceControl", {
    .c <- suppressMessages(getValidNlmixrControl(laplaceControl(nAGQ = 3, maxOuterIterations = 0), "agq"))
    expect_s3_class(.c, "agqControl")
    expect_equal(.c$nAGQ, 3)
    expect_equal(.c$maxOuterIterations, 0)
  })

  test_that("est='laplace' keeps the settings of an agqControl", {
    .c <- suppressMessages(getValidNlmixrControl(agqControl(nAGQ = 3, maxOuterIterations = 0), "laplace"))
    expect_s3_class(.c, "laplaceControl")
    expect_equal(.c$nAGQ, 3)
    expect_equal(.c$maxOuterIterations, 0)
  })

  test_that("a fit with est='agq' and a laplaceControl keeps the control", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- suppressMessages(nlmixr(
      .agqCtlMod,
      nlmixr2data::theo_sd,
      est = "agq",
      control = laplaceControl(nAGQ = 3, maxOuterIterations = 0, print = 0)
    ))
    expect_s3_class(.fit$control, "agqControl")
    expect_equal(.fit$control$nAGQ, 3)
  })
})
