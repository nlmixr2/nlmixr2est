# adjointGrad = TRUE names the solve method it cannot run an adjoint on, once (#1496, R4 #4)
nmTest({
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1.0; tv <- 3.45
      eta.cl ~ 0.08; eta.v ~ 0.02
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v; cp ~ add(add.sd)
    })
  }

  test_that("the s-method mapping: base methods take their s variant, s methods themselves", {
    .s <- function(m) utils::getFromNamespace(".foceiAdjointSMethod", "nlmixr2est")(rxode2::odeMethodToInt(m))
    .code <- function(m) as.integer(rxode2::odeMethodToInt(m))
    expect_equal(.s("dop853"), .code("dop853s"))
    expect_equal(.s("dop853s"), .code("dop853s"))
    expect_equal(.s("rk4"), .code("rk4s"))
    expect_equal(.s("liblsoda"), .code("dop853s"))
    expect_equal(.s("lsoda"), .code("dop853s"))
    expect_true(is.na(.s("cvode")))
    expect_true(is.na(utils::getFromNamespace(".foceiAdjointSMethod", "nlmixr2est")(NA)))
    expect_equal(utils::getFromNamespace(".foceiMethodName", "nlmixr2est")(.code("dop853s")), "dop853s")
  })

  test_that("adjointGrad on method = 'lsoda' declines with one message that names the method", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- function(meth) {
      ctl <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = 0L,
        adjointGrad = TRUE,
        rxControl = rxode2::rxControl(method = meth)
      )
      .withMsgs(suppressWarnings(nlmixr2(.mod, nlmixr2data::theo_sd, "focei", ctl)))
    }
    r <- .fit("lsoda")
    m <- grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    expect_length(m, 1L)
    expect_true(grepl("on 'lsoda'", m, fixed = TRUE))
    # a method without an s variant says so (needs an rxode2 that has the seeded adjoint)
    if (utils::getFromNamespace(".foceiAdjointRxOk", "nlmixr2est")()) {
      m <- grep("adjointGrad:", .fit("cvode")$msg, fixed = TRUE, value = TRUE)
      expect_length(m, 1L)
      expect_true(grepl("method 'cvode' has no seeded discrete adjoint", m, fixed = TRUE))
    }
  })

  test_that("adjointOrder = 2 on FOCE: still one message, on the method given", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    ctl <- foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      adjointGrad = TRUE,
      adjointOrder = 2L,
      rxControl = rxode2::rxControl(method = "lsoda")
    )
    r <- .withMsgs(suppressWarnings(nlmixr2(.mod, nlmixr2data::theo_sd, "foce", ctl)))
    expect_length(grep("adjointGrad:", r$msg, fixed = TRUE), 1L)
    expect_false(any(grepl("adjointOrder = 2 runs", r$msg, fixed = TRUE)))
  })
})
