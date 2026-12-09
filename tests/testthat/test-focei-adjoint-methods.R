nmTest({
  # foceiControl(adjointGrad = TRUE) on the one-step solvers: the solver the user chose (rxControl(method =)) is the one
  # rxode2's discrete adjoint runs forward and backward (dop853 -> dop853s, ros4 -> ros4s, radauiia5 -> radauiia5s, liblsoda ->
  # liblsodaadj); the gradient equals the forward analytic gradient of the same method, a method without an engine says so.
  .skipM <- function(method = "dop853") {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if(is.na(.foceiAdjointEngine(method)), paste0("this rxode2 has no adjoint engine for ", method))
  }
  .adjMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  .ctl <- function(adj, method, iter = 0L, cores = 1L, tol = 1e-10) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = tol, rtol = tol, cores = cores)
    )
  }
  .fit <- function(adj, method, ..., mod = .adjMod, dat = .d) {
    suppressMessages(suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, method, ...))))
  }

  test_that("the engine of a solver comes from one table", {
    skip_on_cran()
    expect_equal(
      .foceiAdjointEngines,
      c(liblsoda = "liblsodaadj", dop853 = "dop853s", ros4 = "ros4s", radauiia5 = "radauiia5s")
    )
    expect_true(is.na(.foceiAdjointEngine("lsoda")))
    expect_true(is.na(.foceiAdjointEngine("dop853s")))
    expect_true(is.na(.foceiAdjointEngine("no-such-solver")))
  })

  test_that("the adjoint gradient is the forward gradient of the same solver, on every covered solver", {
    for (.m in c("dop853", "ros4", "radauiia5")) {
      .skipM(.m)
      .g0 <- .foceiGradDirect(.fit(FALSE, .m, tol = if (.m == "radauiia5") 1e-8 else 1e-10))
      .f1 <- .fit(TRUE, .m, tol = if (.m == "radauiia5") 1e-8 else 1e-10)
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(.foceiGradDirect(.f1), .g0, tolerance = 1e-6)
    }
  })

  test_that("the one-step solvers' gradient is the same on 1 and 4 threads", {
    for (.m in c("dop853", "ros4")) {
      .skipM(.m)
      expect_identical(
        .foceiGradDirect(.fit(TRUE, .m, cores = 1L)),
        .foceiGradDirect(.fit(TRUE, .m, cores = 4L))
      )
    }
  })

  test_that("a dop853 fit with the adjoint gradient reaches the optimum of the forward-gradient fit", {
    .skipM("dop853")
    .f1 <- .fit(TRUE, "dop853", iter = 200L)
    .f0 <- .fit(FALSE, "dop853", iter = 200L)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-5)
    expect_equal(.f1$theta, .f0$theta, tolerance = 1e-3)
  })

  test_that("a modeled lag reaches a one-step solver's gradient; a lag with steady-state doses is declined at set-up", {
    for (.m in c("dop853", "ros4")) {
      .skipM(.m)
      .lag <- function() {
        ini({
          tka <- log(1.5)
          tcl <- log(2.7)
          tv <- log(31.5)
          tlag <- log(0.3)
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          alag(depot) <- exp(tlag)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      .dl <- .d
      .dl$EVID[.dl$EVID == 101] <- 1L
      .f1 <- .fit(TRUE, .m, mod = .lag, dat = .dl, tol = 1e-9)
      expect_gt(.f1$env$nAdjSeeded, 0L)
      expect_equal(
        .foceiGradDirect(.f1),
        .foceiGradDirect(.fit(FALSE, .m, mod = .lag, dat = .dl, tol = 1e-9)),
        tolerance = 1e-6
      )
      .dss <- .dl
      .dss$SS <- ifelse(.dss$EVID != 0, 1L, 0L)
      .dss$II <- ifelse(.dss$EVID != 0, 24, 0)
      .msg <- character(0)
      .f2 <- withCallingHandlers(
        suppressWarnings(nlmixr2(.lag, .dss, "focei", .ctl(TRUE, .m))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(sum(grepl("adjointGrad: a lag with steady-state doses is not covered", .msg)), 1L)
      expect_equal(.f2$env$nAdjSeeded, 0L)
    }
  })

  test_that("the step control the one-step engines need is switched on for the fit and restored", {
    .skipM("dop853")
    .ctl0 <- .nmRxFun(".rxOneStepCtl")
    .before <- .ctl0()
    .f <- .fit(TRUE, "dop853")
    expect_identical(.ctl0(), .before)
  })

  test_that("a solver without an engine is declined by name, once, before anything is built", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    for (.m in c("lsoda", "rk4")) {
      .msg <- character(0)
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(.adjMod, .d, "focei", .ctl(TRUE, .m))),
        message = function(m) {
          .msg <<- c(.msg, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      expect_equal(
        sum(grepl(
          paste0("adjointGrad: the '", .m, "' solver is not covered \\(liblsoda, dop853, ros4, radauiia5 only\\)"),
          .msg
        )),
        1L
      )
      expect_equal(.f$env$nAdjSeeded, 0L)
    }
  })
})
