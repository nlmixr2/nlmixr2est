nmTest({
  test_that("an adjointGrad FOCEI / FOCE fit gets the same exact Hessian as the forward one, from the sweep model built for it", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    fit <- function(adj, interaction, opt = NULL, cov = "") {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
        list(x = par, convergence = 0L, message = "probe")
      }
      .f <- withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        suppressMessages(suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = cov,
            sigdig = 8L,
            fast = TRUE,
            interaction = interaction,
            adjointGrad = adj,
            etaPolish = "none",
            outerOpt = if (is.null(opt)) .probe else opt,
            rxControl = rxode2::rxControl(
              method = "liblsoda",
              atol = 1e-11,
              rtol = 1e-11,
              atolSens = 1e-11,
              rtolSens = 1e-11
            )
          )
        )))
      })
      list(h = .h, f = .f)
    }
    for (.i in c(TRUE, FALSE)) {
      .adj <- fit(TRUE, .i)
      skip_if(!isTRUE(.adj$f$env$nAdjSeeded > 0L), "the adjoint was not seeded (rxode2 without the matching slots)")
      .fwd <- fit(FALSE, .i)
      expect_true(is.matrix(.adj$h) && all(is.finite(.adj$h)))
      expect_lt(max(abs(.adj$h - .fwd$h)) / max(abs(.fwd$h)), 1e-8)
    }
    # a trust fit and the covariance step read it: the same objective and standard errors, and the step used the sweep
    .a <- fit(TRUE, TRUE, "trust", "r")
    .b <- fit(FALSE, TRUE, "trust", "r")
    expect_gt(.a$f$env$nAdjSeeded, 0L)
    expect_true(.a$f$env$covRSweep)
    expect_gt(.a$f$env$nHessSweep, 0L)
    expect_equal(.a$f$objf, .b$f$objf, tolerance = 1e-6)
    expect_equal(.a$f$parFixedDf$SE, .b$f$parFixedDf$SE, tolerance = 1e-5)
  })

  test_that("a FOCEI fit on the adjoint gradient that does not ask for the sweep has no second-order model: the Hessian call names the missing parts", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .msg <- NULL
    .seeded <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      gr(par)
      .msg <<- tryCatch(
        {
          control$hessian(par)
          "no error"
        },
        error = function(e) conditionMessage(e)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(list(nlmixr2est.outerHessianSweep = FALSE), {
      .f <- suppressMessages(suppressWarnings(nlmixr2(
        one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          fast = TRUE,
          adjointGrad = TRUE,
          outerOpt = .probe,
          rxControl = rxode2::rxControl(method = "liblsoda")
        )
      )))
    })
    skip_if(!isTRUE(.f$env$nAdjSeeded > 0L), "the adjoint was not seeded (rxode2 without the matching slots)")
    expect_match(.msg, "analytical outer Hessian unavailable (status -4): ", fixed = TRUE)
    # not the bare "outside the scope": the missing second-order rows are named
    expect_match(.msg, "f2empty", fixed = TRUE)
  })

  test_that("the blocks of the base states are declared for FOCEI and AGQ sweeps and do not change the Hessian", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        concBlk <- center / v
        concBlk ~ add(add.sd)
      })
    }
    .setup <- .foceiHessianSweepSetup
    .hess <- function(blocks, est, ctl, ...) {
      .h <- .f <- NULL
      .map <- NULL
      local_mocked_bindings(
        .foceiHessianSweepSetup = function(am) {
          .r <- .setup(am)
          .map <<- .r$hsBlk
          if (blocks) .r else .r[names(.r) != "hsBlk"]
        }
      )
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(
        list(nlmixr2est.outerHessianSweep = TRUE),
        .f <- suppressMessages(suppressWarnings(nlmixr2(
          .mod,
          nlmixr2data::theo_sd,
          est,
          ctl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11, atolSens = 1e-11, rtolSens = 1e-11),
            ...
          )
        )))
      )
      list(h = .h, map = .map, n = .f$env$nHessSweep)
    }
    # FOCEi sweeps the whole data set, AGQ one subject at a time
    for (.case in list(list("focei", foceiControl), list("agq", agqControl, nAGQ = 3L))) {
      .on <- do.call(.hess, c(list(TRUE), .case))
      .off <- do.call(.hess, c(list(FALSE), .case))
      # two blocks over depot, center and the three tangent states
      expect_equal(sum(.on$map >= 0L), 3L)
      # both matrices are the sweep's, not the differenced third order's
      expect_gt(.on$n, 0L)
      expect_gt(.off$n, 0L)
      expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
      expect_equal(.on$h, .off$h, tolerance = 1e-8)
    }
  })
})
