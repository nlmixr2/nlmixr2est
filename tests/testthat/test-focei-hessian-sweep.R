nmTest({
  test_that("the one-sweep trust Hessian equals the one from finite-differenced third-order sensitivities", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    hess <- function(opt) {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.h)) {
          fn(par)
          gr(par)
          .h <<- control$hessian(par)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(opt, {
        suppressMessages(suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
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
      .h
    }
    .sweep <- hess(list(nlmixr2est.outerHessianSweep = TRUE))
    .main <- hess(list(nlmixr2est.outerHessianSweep = FALSE))
    expect_true(is.matrix(.sweep) && all(is.finite(.sweep)))
    expect_equal(dim(.sweep), dim(.main))
    # every block: structural (mu-referenced, covariate, eta-less), residual, omega
    expect_lt(max(abs(.sweep - .main)) / max(abs(.main)), 1e-7)
  })

  test_that("FOCE (variance frozen at eta = 0, and foce+): the sweep Hessian equals main's", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wcl <- 0.3
        add.sd <- 0.7
        prop.sd <- 0.1
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    hess <- function(opt, tol, foce) {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.h)) {
          fn(par)
          gr(par)
          .h <<- control$hessian(par)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(opt, {
        suppressMessages(suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            interaction = FALSE,
            foce = foce,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(
              method = "liblsoda",
              atol = tol,
              rtol = tol,
              atolSens = tol,
              rtolSens = tol
            )
          )
        )))
      })
      .h
    }
    for (.cfg in list(list(1e-11, "nonmem"), list(1e-8, "nonmem"), list(1e-11, "foce+"), list(1e-8, "foce+"))) {
      .tol <- .cfg[[1]]
      .sweep <- hess(list(nlmixr2est.outerHessianSweep = TRUE), .tol, .cfg[[2]])
      .main <- hess(list(nlmixr2est.outerHessianSweep = FALSE), .tol, .cfg[[2]])
      expect_true(is.matrix(.sweep) && all(is.finite(.sweep)))
      expect_equal(dim(.sweep), dim(.main))
      # structural (mu-referenced, covariate, eta-less), residual and omega blocks
      expect_lt(max(abs(.sweep - .main)) / max(abs(.main)), if (.tol < 1e-10) 1e-7 else 1e-5)
    }
  })

  test_that("two endpoints and a record covariate: the sweep Hessian equals main's", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    # the companion's output rows read the observation's record: its endpoint (CMT) and its covariate value
    two <- function() {
      ini({
        tka <- 0.3
        tcl <- -1
        tv <- 1.5
        tkin <- 0.5
        tkout <- -0.5
        tic <- 2
        tr <- 1
        tw <- 0.3
        eta.cl ~ 0.1
        eta.r ~ 0.1
        add.sd <- 0.2
        prop.sd <- 0.1
        add.e <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        kin <- exp(tkin)
        kout <- exp(tkout)
        ic <- exp(tic)
        cc <- center / v
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp
        resp(0) <- exp(tr + eta.r)
        cp <- cc * exp(tw * WTT)
        cp ~ add(add.sd) + prop(prop.sd) | cpc
        e <- resp
        e ~ add(add.e) | resp
      })
    }
    set.seed(5)
    .sm <- rxode2::rxode2("d/dt(depot) = -ka*depot; d/dt(center) = ka*depot - cl/v*center; cc = center/v; d/dt(resp) = kin*(1 - cc/(ic + cc)) - kout*resp; resp(0) = r0")
    .tt <- c(0.5, 1, 2, 4, 8, 12, 24)
    .dat <- do.call(
      rbind,
      lapply(1:6, function(i) {
        .p <- c(
          ka = exp(0.3),
          cl = exp(-1 + rnorm(1, 0, 0.3)),
          v = exp(1.5),
          kin = exp(0.5),
          kout = exp(-0.5),
          ic = exp(2),
          r0 = exp(1 + rnorm(1, 0, 0.3))
        )
        .s <- as.data.frame(rxode2::rxSolve(.sm, .p, rxode2::et(amt = 100, cmt = "depot") |> rxode2::et(.tt)))
        .w <- round(runif(15, -1, 1), 2)
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_, WTT = .w[1]),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "cpc",
            DV = pmax(.s$cc * exp(0.3 * .w[2:8]) * (1 + rnorm(7, 0, 0.1)) + rnorm(7, 0, 0.2), 1e-3),
            WTT = .w[2:8]
          ),
          data.frame(
            ID = i,
            TIME = .tt,
            EVID = 0L,
            AMT = 0,
            CMT = "resp",
            DV = pmax(.s$resp + rnorm(7, 0, 0.3), 1e-3),
            WTT = .w[9:15]
          )
        )
      })
    )
    .dat <- .dat[order(.dat$ID, .dat$TIME, -.dat$EVID), ]
    run <- function(opt) {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.h)) {
          fn(par)
          gr(par)
          .h <<- control$hessian(par)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(opt, {
        suppressMessages(suppressWarnings(nlmixr2(
          two,
          .dat,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(
              method = "liblsoda",
              atol = 1e-10,
              rtol = 1e-10,
              atolSens = 1e-10,
              rtolSens = 1e-10
            )
          )
        )))
      })
      .h
    }
    .full <- run(list(nlmixr2est.outerHessianSweep = FALSE))
    .sweep <- run(list(nlmixr2est.outerHessianSweep = TRUE))
    expect_true(is.matrix(.sweep) && all(is.finite(.sweep)))
    expect_lt(max(abs(.sweep - .full)) / max(abs(.full)), 1e-6)
  })

  test_that("a trust fit the sweep does not cover says why once and keeps main's exact Hessian", {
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
    .h <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.h)) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .fit <- function(...) {
      .m <- character(0)
      withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        withCallingHandlers(
          suppressWarnings(nlmixr2(
            one,
            nlmixr2data::theo_sd,
            "focei",
            foceiControl(
              print = 0L,
              calcTables = FALSE,
              covMethod = "",
              sigdig = 3L,
              fast = TRUE,
              outerOpt = "trust",
              maxOuterIterations = 2L,
              ...
            )
          )),
          message = function(m) {
            .m <<- c(.m, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        )
      })
      .m
    }
    .msg <- .fit(rxControl = rxode2::rxControl(method = "rk4"))
    expect_equal(
      sum(grepl("outer Hessian sweep: the 'rk4' solver is not covered", .msg, fixed = TRUE)),
      1L
    )
    expect_false(any(grepl("outer Hessian sweep", .fit(), fixed = TRUE)))
  })

  test_that("the sweep option, main's route and a gradient-only fit each get their own model and Hessian in one session", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.47
        tcl <- 1.02
        tvc <- 3.47
        add.sd <- 0.71
        eta.ka ~ 0.61
        eta.cl ~ 0.31
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        vc <- exp(tvc)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / vc * center
        cp <- center / vc
        cp ~ add(add.sd)
      })
    }
    .grid <- logical(0)
    .orig <- .foceiAnalyticAugModelDirs
    testthat::local_mocked_bindings(.foceiAnalyticAugModelDirs = function(ui, dirs, ..., minimal = FALSE) {
      .grid <<- c(.grid, minimal)
      .orig(ui, dirs, ..., minimal = minimal)
    })
    .h <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      gr(par)
      .h <<- control$hessian(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    fit <- function(sweep, opt) {
      .h <<- NULL
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressMessages(suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = opt,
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
      .h
    }
    .on <- fit(TRUE, .probe)
    .off <- fit(FALSE, .probe)
    fit(TRUE, "lbfgsb3c")
    # the sweep fit builds the minimal grid, main's route the full one, a gradient-only fit the minimal one
    expect_identical(.grid, c(TRUE, FALSE, TRUE))
    expect_false(identical(.on, .off))
    expect_lt(max(abs(.on - .off)) / max(abs(.off)), 1e-7)
    # a repeat of either fit reads its own cached model, not the other's
    .on2 <- fit(TRUE, .probe)
    .off2 <- fit(FALSE, .probe)
    expect_identical(.grid, c(TRUE, FALSE, TRUE))
    expect_identical(.on2, .on)
    expect_identical(.off2, .off)
  })

  test_that("an rxode2 without the sweep: the option says so once and main's route runs", {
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
    testthat::local_mocked_bindings(.foceiHessianSweep = function() FALSE)
    .grid <- logical(0)
    .orig <- .foceiAnalyticAugModelDirs
    testthat::local_mocked_bindings(.foceiAnalyticAugModelDirs = function(ui, dirs, ..., minimal = FALSE) {
      .grid <<- c(.grid, minimal)
      .orig(ui, dirs, ..., minimal = minimal)
    })
    .m <- character(0)
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 3L,
            fast = TRUE,
            outerOpt = "trust",
            maxOuterIterations = 2L
          )
        )),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    expect_equal(
      sum(grepl("outer Hessian sweep: the installed rxode2 does not provide the sweep", .m, fixed = TRUE)),
      1L
    )
    # "auto" with a sweep the rxode2 cannot serve is the BFGS update: no consumer of theta-theta rows, so only
    # the minimal grid is built (main's full grid is for an explicit outerTrustHessian = "analytic")
    expect_true(length(.grid) > 0L && all(.grid))
  })

  test_that("a subject the engine refuses at run time: the Hessian call names the reason and trust continues with BFGS, once", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    # a growing state overflows at a large rate: the sweep's solve of that point is refused
    grow <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tg <- -6
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        g <- exp(tg)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(aux) <- g * aux
        aux(0) <- 1
        cp <- center / v + 1e-300 * aux
        cp ~ add(add.sd)
      })
    }
    .msg <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      gr(par)
      .bad <- par
      .bad[4L] <- 40
      .msg <<- tryCatch(
        {
          control$hessian(.bad)
          "no error"
        },
        error = function(e) conditionMessage(e)
      )
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressMessages(suppressWarnings(nlmixr2(
        grow,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          fast = TRUE,
          outerOpt = .probe,
          rxControl = rxode2::rxControl(method = "liblsoda")
        )
      )))
    })
    expect_match(.msg, "analytical outer Hessian unavailable (status -", fixed = TRUE)
    # whichever stage refuses (the inner problem, the engine's sweep, the sensitivities) says so
    expect_match(.msg, "analytical outer Hessian unavailable (status -4): ", fixed = TRUE)
  })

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
    # without the covariance step: the optimizer's own sharing (the covariance step also shares, so its counts are not read)
    .o <- fit(TRUE, TRUE, "trust", "")
    # each trust point's gradient came from the Hessian's own forward solve
    expect_gt(.o$f$env$nShareGrad, 0L)
    expect_equal(.o$f$env$nShareHess, .o$f$env$nShareGrad)
    .a <- fit(TRUE, TRUE, "trust", "r")
    .b <- fit(FALSE, TRUE, "trust", "r")
    # the covariance step's R came from the sweep
    expect_true(isTRUE(.a$f$env$covRSweep))
    expect_gt(.a$f$env$nAdjSeeded, 0L)
    expect_gt(.a$f$env$covCalls[["sweep"]], 0L)
    expect_equal(.a$f$objf, .b$f$objf, tolerance = 1e-6)
    expect_equal(.a$f$parFixedDf$SE, .b$f$parFixedDf$SE, tolerance = 1e-5)
  })

  test_that("an adjointGrad FOCEI trust point takes its gradient from the Hessian's sweep solve: the adjoint gradient, one solve", {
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
    .g <- list()
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      foceiGradShareSweep(TRUE)
      .g$share <<- gr(par)
      .g$hessian <<- control$hessian(par)
      foceiGradShareSweep(FALSE)
      .g$adjoint <<- gr(par)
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
          covMethod = "",
          sigdig = 8L,
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          outerOpt = .probe,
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
    skip_if(!isTRUE(.f$env$nAdjSeeded > 0L), "the adjoint was not seeded (rxode2 without the matching slots)")
    # the gradient call ran the sweep solve and the Hessian call took it; the second gradient call is the adjoint's
    expect_equal(.f$env$nShareGrad, 1L)
    expect_equal(.f$env$nShareHess, 1L)
    expect_equal(.f$env$nAdjSeeded, 1L)
    expect_true(is.matrix(.g$hessian) && all(is.finite(.g$hessian)))
    expect_lt(max(abs(.g$share - .g$adjoint)) / max(abs(.g$adjoint)), 1e-8)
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
    # the callback names the scope, or the missing second-order rows (with #2201)
    expect_match(.msg, "outside the analytic Hessian's scope|f2empty")
  })

  .refusingCtl <- function(method, env) {
    list(
      outerTrustHessian = method,
      fast = TRUE,
      outerRecord = NULL,
      hessian = function(x, relStep) {
        env$n <- env$n + 1L
        stop(
          "analytical outer Hessian unavailable (status -4): the engine refused subject 3 in the backward sweep",
          call. = FALSE
        )
      }
    )
  }

  test_that("the trust curvature supplier warns with the reason and keeps BFGS for the rest of the fit", {
    .env <- new.env()
    .env$n <- 0L
    # an explicit "analytic" says so; the "auto" default falls back to BFGS silently (the sweep is on by default)
    .cur <- .trustOuterCurvature(
      .refusingCtl("analytic", .env),
      function(x) sum(x^2),
      function(x) 2 * x,
      1e-3,
      c(-1, -1),
      c(1, 1)
    )
    expect_warning(
      .cur$hessian(c(0.1, 0.2), c(0.2, 0.4)),
      "the engine refused subject 3 in the backward sweep; trust continues with BFGS for the rest of the fit",
      fixed = TRUE
    )
    expect_true(.cur$fallback)
    expect_equal(.cur$method, "bfgs")
    expect_silent(.cur$hessian(c(0.1, 0.2), c(0.2, 0.4)))
    expect_equal(.env$n, 1L)
  })

  test_that("the trust curvature supplier falls back quietly when \"auto\" picked the exact Hessian", {
    .env <- new.env()
    .env$n <- 0L
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      .cur <- .trustOuterCurvature(
        .refusingCtl("auto", .env),
        function(x) sum(x^2),
        function(x) 2 * x,
        1e-3,
        c(-1, -1),
        c(1, 1)
      )
    })
    expect_equal(.cur$method, "analytic")
    expect_silent(.cur$hessian(c(0.1, 0.2), c(0.2, 0.4)))
    expect_true(.cur$fallback)
    expect_equal(.cur$method, "bfgs")
    expect_silent(.cur$hessian(c(0.1, 0.2), c(0.2, 0.4)))
    expect_equal(.env$n, 1L)
  })

  # (concSweep: a name no other test file's model uses, so an earlier file's cached outer model is not reused and
  # the grid checks below see this model built)
  .sweepModel <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wcl <- 0.3
      add.sd <- 0.7
      prop.sd <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      concSweep <- center / v
      concSweep ~ add(add.sd) + prop(prop.sd)
    })
  }
  # est, the control function and its arguments; returns the Hessian at the start, the messages and which grids were built
  .sweepProbe <- function(sweep, est, ctl, tol = 1e-11, sigdig = 8L, cores = 1L, method = "liblsoda", hmin = 0, ...) {
    .h <- NULL
    .m <- character(0)
    .grid <- logical(0)
    .orig <- .foceiAnalyticAugModelDirs
    testthat::local_mocked_bindings(.foceiAnalyticAugModelDirs = function(ui, dirs, ..., minimal = FALSE) {
      .grid <<- c(.grid, minimal)
      .orig(ui, dirs, ..., minimal = minimal)
    })
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.h)) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          .sweepModel,
          nlmixr2data::theo_sd,
          est,
          ctl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = sigdig,
            fast = TRUE,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(
              method = method,
              hmin = hmin,
              cores = cores,
              atol = tol,
              rtol = tol,
              atolSens = tol,
              rtolSens = tol
            ),
            ...
          )
        )),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    list(h = .h, msg = .m, grid = .grid)
  }

  test_that("AGQ: the sweep Hessian equals main's (nodes and mode), at tight and at fit tolerance, on one thread or four", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    for (.n in 2:3) {
      .on <- .sweepProbe(TRUE, "agq", agqControl, nAGQ = .n)
      .off <- .sweepProbe(FALSE, "agq", agqControl, nAGQ = .n)
      expect_false(any(grepl("outer Hessian sweep", .on$msg, fixed = TRUE)))
      # the sweep fit builds the minimal grid, main's route the full one (the nodes' own first-order model and a
      # model another fit of this session built are not asked for again)
      if (.n == 2L) {
        expect_true(any(.on$grid))
        expect_false(any(.off$grid))
      }
      expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
      expect_false(identical(.on$h, .off$h))
      expect_lt(max(abs(.on$h - .off$h)) / max(abs(.off$h)), 1e-7)
    }
    .on <- .sweepProbe(TRUE, "agq", agqControl, nAGQ = 2L, tol = 1e-6, sigdig = 3L)
    .off <- .sweepProbe(FALSE, "agq", agqControl, nAGQ = 2L, tol = 1e-6, sigdig = 3L)
    expect_lt(max(abs(.on$h - .off$h)) / max(abs(.off$h)), 1e-5)
    # the rows of the threads are independent: one and four threads give the same matrix
    .on4 <- .sweepProbe(TRUE, "agq", agqControl, nAGQ = 2L, cores = 4L)
    expect_equal(.on4$h, .sweepProbe(TRUE, "agq", agqControl, nAGQ = 2L, cores = 1L)$h, tolerance = 1e-12)
  })

  test_that("which solvers the sweep serves: the error-controlled ones, both parts of a composite", {
    .why <- function(...) .foceiHessianSweepSolverWhy(rxode2::rxControl(...))
    # (ros54p: newer than the oldest rxode2 supported)
    .new <- intersect("ros54p", names(rxode2::odeMethodToInt(NULL)))
    for (.m in c("liblsoda", "lsoda", "dop853", "ros4", "cvode", "vern65", "sdirk43", "f1412", "bdf", .new)) {
      expect_null(.why(method = .m), info = .m)
    }
    expect_null(.why(method = "dop853+ros4"))
    for (.m in c("rk4", "ab", "radauiia5", "euler", "h10", "indLin")) {
      expect_match(.why(method = .m), paste0("the '", .m, "' solver is not covered"), fixed = TRUE)
    }
    expect_match(.why(method = "dop853+radauiia5"), "the 'radauiia5' solver is not covered", fixed = TRUE)
  })

  test_that("a fit on another error-controlled solver: the sweep Hessian equals main's", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    skip_on_cran()
    .same <- function(method, est = "focei", ctl = foceiControl, ...) {
      .on <- .sweepProbe(TRUE, est, ctl, method = method, ...)
      .off <- .sweepProbe(FALSE, est, ctl, method = method, ...)
      expect_false(any(grepl("outer Hessian sweep", .on$msg, fixed = TRUE)), info = method)
      expect_true(is.matrix(.on$h) && all(is.finite(.on$h)), info = method)
      # the sweep formed it, not main's route
      expect_false(identical(.on$h, .off$h), info = method)
      expect_lt(max(abs(.on$h - .off$h)) / max(abs(.off$h)), 1e-7, label = method)
    }
    for (.m in c("dop853", "lsoda", "ros4", "cvode", "dop853+ros4")) {
      .same(.m)
    }
    # hmin is dop54's initial step; as liblsoda's smallest step it would stop the sweep's solve
    .same("dop54", hmin = 0.05)
    .same("dop853", "foce", foceControl)
    .same("dop853", "agq", agqControl, nAGQ = 2L)
    .same("dop54", "agq", agqControl, nAGQ = 2L, hmin = 0.05)
    expect_equal(
      .sweepProbe(TRUE, "focei", foceiControl, method = "dop853", cores = 4L)$h,
      .sweepProbe(TRUE, "focei", foceiControl, method = "dop853", cores = 1L)$h,
      tolerance = 1e-12
    )
  })

  test_that("innerHessian = 'conditional' with the FOCEI determinant: the sweep Hessian equals main's", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .on <- .sweepProbe(TRUE, "focei", foceiControl, innerHessian = "conditional", innerOpt = "trust")
    .off <- .sweepProbe(FALSE, "focei", foceiControl, innerHessian = "conditional", innerOpt = "trust")
    expect_false(any(grepl("outer Hessian sweep", .on$msg, fixed = TRUE)))
    expect_true(any(.on$grid))
    expect_false(any(.off$grid))
    expect_lt(max(abs(.on$h - .off$h)) / max(abs(.off$h)), 1e-7)
  })

  test_that("a trust fit on AGQ takes no more steps and reaches main's objective with the sweep Hessian", {
    skip_on_cran()
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .fit <- function(sweep) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressMessages(suppressWarnings(nlmixr2(
          .sweepModel,
          nlmixr2data::theo_sd,
          "agq",
          agqControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 3L,
            fast = TRUE,
            nAGQ = 2L,
            outerOpt = "trust",
            # "auto" is the BFGS update when the sweep is off; pin the exact Hessian on both routes
            outerTrustHessian = "analytic"
          )
        )))
      })
    }
    .on <- .fit(TRUE)
    .off <- .fit(FALSE)
    .it <- function(f) max(f$parHistData$iter[f$parHistData$type %in% c("Unscaled", "Scaled")])
    # the exact Hessian reaches the same optimum in no more steps than the BFGS update ("auto" with the sweep off)
    expect_lte(.it(.on), .it(.off))
    expect_equal(.on$objf, .off$objf, tolerance = 1e-6)
    expect_equal(.on$theta, .off$theta, tolerance = 1e-5)
  })

  test_that("AGQ with an active agqLow/agqHi clamp: the sweep Hessian equals main's and the gradient's differences", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    # main's Hessian and central differences of the analytic gradient, at the start
    .fdProbe <- function(...) {
      .h <- NULL
      .fd <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.h)) {
          fn(par)
          gr(par)
          .h <<- control$hessian(par)
          .fd <<- vapply(
            seq_along(par),
            function(j) {
              .p <- par
              .p[j] <- .p[j] + 1e-5
              .m <- par
              .m[j] <- .m[j] - 1e-5
              fn(.p)
              .gp <- gr(.p)
              fn(.m)
              (.gp - gr(.m)) / 2e-5
            },
            numeric(length(par))
          )
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(list(nlmixr2est.outerHessianSweep = FALSE), {
        suppressMessages(suppressWarnings(nlmixr2(
          .sweepModel,
          nlmixr2data::theo_sd,
          "agq",
          agqControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            nAGQ = 3L,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(
              method = "liblsoda",
              atol = 1e-11,
              rtol = 1e-11,
              atolSens = 1e-11,
              rtolSens = 1e-11
            ),
            ...
          )
        )))
      })
      list(h = .h, fd = .fd)
    }
    .free <- .sweepProbe(FALSE, "agq", agqControl, nAGQ = 3L)$h
    # the node log-weights of theo_sd lie around -10 to -20 at the start: each bound clamps some of them
    for (.a in list(list(agqLow = -10), list(agqHi = -15), list(agqLow = -14, agqHi = -9))) {
      .on <- do.call(.sweepProbe, c(list(TRUE, "agq", agqControl, nAGQ = 3L), .a))
      .off <- do.call(.fdProbe, .a)
      expect_false(any(grepl("outer Hessian sweep", .on$msg, fixed = TRUE)))
      expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
      # the clamp is active: the Hessian is not the free grid's
      expect_gt(max(abs(.off$h - .free)) / max(abs(.free)), 0.1)
      expect_lt(max(abs(.on$h - .off$h)) / max(abs(.off$h)), 1e-9)
      expect_lt(max(abs(.off$h - .off$fd)) / max(abs(.off$h)), 1e-6)
    }
  })

  test_that("what stays uncovered says why once: the conditional determinant, AGQ without interaction", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .say <- function(est, ctl, ...) {
      .m <- character(0)
      withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        withCallingHandlers(
          suppressWarnings(nlmixr2(
            .sweepModel,
            nlmixr2data::theo_sd,
            est,
            ctl(
              print = 0L,
              calcTables = FALSE,
              covMethod = "",
              sigdig = 3L,
              fast = TRUE,
              outerOpt = "trust",
              maxOuterIterations = 2L,
              ...
            )
          )),
          message = function(m) {
            .m <<- c(.m, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        )
      })
      .m
    }
    .m <- .say("focei", foceiControl, detHessian = "conditional")
    expect_equal(
      sum(grepl("outer Hessian sweep: the conditional determinant Hessian is not covered", .m, fixed = TRUE)),
      1L
    )
    .m <- .say("agq", agqControl, nAGQ = 2L, interaction = FALSE)
    expect_equal(
      sum(grepl("outer Hessian sweep: AGQ without interaction is not covered", .m, fixed = TRUE)),
      1L
    )
  })
  test_that("a linCmt() model says that it is a linCmt() model, once, and keeps main's Hessian", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    skip_if_not_installed("rxode2lincmt")
    lin <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }
    .m <- character(0)
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          lin,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            fast = TRUE,
            outerOpt = "trust",
            maxOuterIterations = 2L
          )
        )),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    })
    expect_equal(sum(grepl("outer Hessian sweep: a linCmt() model is not covered", .m, fixed = TRUE)), 1L)
    expect_true(any(grepl("closed-form solution", .m, fixed = TRUE)))
    expect_false(any(grepl("a dosing modifier that reads a direction", .m, fixed = TRUE)))
  })

  test_that("a theta-dependent extended mu-reference is served; a scale it cannot carry is named as the reason", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    skip_on_cran()
    # the scale 1 / (THETA[2] * WT) moves with a covariate too, which the curvature of the thetas alone cannot carry
    .cm <- list(ETA_1_ = list(scaleSE = symengine::S("1/(THETA_2_*WT)")))
    expect_identical(.foceiHessianSweepCurv(.cm, c("ETA_1_", "THETA_2_")), NA)
    .cm <- list(ETA_1_ = list(scaleSE = symengine::S("1/THETA_2_")))
    expect_equal(.foceiHessianSweepCurv(.cm, c("ETA_1_", "THETA_2_"))(c(0, 2)), matrix(c(0, 0, -0.25, 0), 2, 2))
    .say <- function(model) {
      .msg <- character(0)
      withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        withCallingHandlers(
          suppressWarnings(nlmixr2(
            model,
            nlmixr2data::theo_sd,
            "focei",
            foceiControl(
              print = 0L,
              calcTables = FALSE,
              covMethod = "",
              fast = TRUE,
              outerOpt = "trust",
              maxOuterIterations = 2L
            )
          )),
          message = function(m) {
            .msg <<- c(.msg, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        )
      })
      .msg
    }
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 2.7
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- tcl * exp(eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    expect_false(any(grepl("outer Hessian sweep", .say(.m), fixed = TRUE)))
    # its own model, so the declined build is not the one another fit reads from the model cache
    .m2 <- function() {
      ini({
        tka <- 0.45
        tcl <- 2.7
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- tcl * exp(eta.cl)
        v <- exp(tv)
        d/dt(gut) <- -ka * gut
        d/dt(blood) <- ka * gut - cl / v * blood
        cp <- blood / v
        cp ~ add(add.sd)
      })
    }
    local_mocked_bindings(.foceiHessianSweepCurv = function(...) NA)
    .msg <- .say(.m2)
    expect_equal(
      sum(grepl(
        "outer Hessian sweep: an extended mu-referenced scale that reads a theta and a covariate",
        .msg,
        fixed = TRUE
      )),
      1L
    )
    expect_false(any(grepl("a dosing modifier that reads a direction", .msg, fixed = TRUE)))
  })

  test_that("the persisted focei model key follows the data's dose kinds when the sweep is asked for", {
    .m <- function() {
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
    .mk <- function(facts) {
      .u <- rxode2::rxUiDecompress(rxode2::assertRxUi(.m))
      .u$control <- foceiControl(print = 0L)
      rxode2::rxAssignControlValue(.u, "hessianSweepFacts", facts)
      .u
    }
    testthat::local_mocked_bindings(.foceiHessianSweepPlan = function(ui, ...) list(ask = TRUE, why = NULL))
    .dig <- function(u) rxUiGet.foceiModelDigest(list(u))
    .bolus <- .mk(list(evPairs = TRUE))
    .ss2 <- .mk(list(evPairs = TRUE, anySs = TRUE, anySs2 = TRUE))
    expect_false(identical(.dig(.bolus), .dig(.ss2)))
    expect_identical(.dig(.bolus), .dig(.mk(list(evPairs = TRUE))))
  })

  test_that("the sweep Hessian equals main's with a theta-scaled eta and with a covariate on a variance-only eta", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    skip_on_cran()
    # cl <- tcl * exp(eta.cl): the extended mu-referenced scale 1/tcl moves with tcl: the sweep adds (dc/dtheta) df/deta
    scaled <- function() {
      ini({
        tka <- 0.45
        tcl <- 2.7
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- tcl * exp(eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # eta.sd moves only the variance (df/deta = 0): the covariate's scale comes from dR/deta
    varOnly <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tsd <- -0.3
        wsd <- 0.2
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.sd ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        sd <- exp(tsd + eta.sd + wsd * log(WT / 70))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(sd)
      })
    }
    hess <- function(mod, opt) {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.h)) {
          fn(par)
          gr(par)
          .h <<- control$hessian(par)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(opt, {
        suppressMessages(suppressWarnings(nlmixr2(
          mod,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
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
      .h
    }
    # an eta-less covariate coefficient declared before the theta it scales
    covFirst <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        wv <- 0.5
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + wv * log(WT / 70))
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # the scaled model's whole Hessian against central differences of the analytic gradient
    .fdHess <- function(mod) {
      .out <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.out)) {
          fn(par)
          gr(par)
          .h <- control$hessian(par)
          .fd <- matrix(0, length(par), length(par))
          for (.j in seq_along(par)) {
            .e <- 1e-4 * max(abs(par[.j]), 0.1)
            .p <- par
            .m <- par
            .p[.j] <- .p[.j] + .e
            .m[.j] <- .m[.j] - .e
            .fd[, .j] <- (gr(.p) - gr(.m)) / (2 * .e)
          }
          .out <<- list(sweep = .h, fd = (.fd + t(.fd)) / 2)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        suppressMessages(suppressWarnings(nlmixr2(
          mod,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 8L,
            fast = TRUE,
            outerOpt = .probe,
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
      .out
    }
    .fd <- .fdHess(scaled)
    .sc <- sqrt(abs(diag(.fd$fd)))
    expect_lt(max(abs(.fd$sweep - .fd$fd) / outer(.sc, .sc)), 1e-3)
    for (.m in list(scaled = scaled, varOnly = varOnly, covFirst = covFirst)) {
      .sweep <- hess(.m, list(nlmixr2est.outerHessianSweep = TRUE))
      .main <- hess(.m, list(nlmixr2est.outerHessianSweep = FALSE))
      expect_true(is.matrix(.sweep) && all(is.finite(.sweep)))
      # the sweep ran (a decline gives main's Hessian bit for bit)
      expect_false(identical(.sweep, .main))
      expect_lt(max(abs(.sweep - .main)) / max(abs(.main)), 1e-7)
    }
  })

  test_that("by default a trust fit the sweep declines keeps BFGS: no exact Hessian, even on the full grid", {
    skip_if_not(.foceiSweepEngine())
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
    .fit <- function(..., model = one, sweep = NULL) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        suppressMessages(suppressWarnings(nlmixr2(
          model,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 3L,
            fast = TRUE,
            outerOpt = "trust",
            maxOuterIterations = 3L,
            ...
          )
        )))
      })
    }
    .fixed <- rxode2::rxControl(method = "rk4")
    # the minimal grid, and the full grid a conditional inner Hessian builds
    for (.f in list(.fit(rxControl = .fixed), .fit(innerHessian = "conditional", rxControl = .fixed))) {
      expect_identical(.f$env$optReturn$hessianEvaluations, 0L)
    }
    # declines the plan's data facts do not see: an ll() endpoint, and a companion that does not build
    .ll <- rxode2::model(one, cp ~ add(add.sd) + dnorm())
    .time <- rxode2::model(one, cl <- exp(tcl + eta.cl) * (1 + 0.01 * t))
    for (.m in list(.ll, .time)) {
      .f <- .fit(model = .m)
      expect_identical(.f$env$optReturn$hessianEvaluations, 0L)
      expect_equal(.f$objf, .fit(model = .m, sweep = FALSE)$objf)
    }
    # a fit the sweep serves keeps BFGS by default, and reads the exact Hessian when the option asks
    expect_identical(.fit()$env$optReturn$hessianEvaluations, 0L)
    .served <- .fit(sweep = TRUE)
    expect_gt(.served$env$optReturn$hessianEvaluations, 0L)
    expect_false(isTRUE(.served$env$optReturn$hessianFallback))
  })

  test_that("a trust 'auto' fit whose sweep plan declines says it keeps the BFGS update", {
    skip_if_not(.foceiSweepEngine())
    withr::local_options(list(nlmixr2est.outerHessianSweep = TRUE))
    .one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .m <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        .one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          fast = TRUE,
          outerOpt = "trust",
          maxOuterIterations = 2L,
          covMethod = "",
          rxControl = rxode2::rxControl(method = "rk4")
        )
      )),
      message = function(m) {
        .m <<- c(.m, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    .said <- grep("outer Hessian sweep", .m, value = TRUE)
    expect_true(length(.said) > 0L && all(grepl("keeping the BFGS update", .said)))
    expect_identical(.f$env$optReturn$hessianEvaluations, 0L)
  })

  test_that("the model key separates trust 'auto' from 'analytic' when the sweep is asked for", {
    .ui <- function(h) {
      .u <- rxode2::rxUiDecompress(rxode2::rxode2(function() {
        ini({
          tcl <- 1
          eta.cl ~ 0.3
          add.sd <- 0.7
        })
        model({
          cl <- exp(tcl + eta.cl)
          cl ~ add(add.sd)
        })
      }))
      rxode2::rxAssignControlValue(.u, "outerOptTxt", "trust")
      rxode2::rxAssignControlValue(.u, "outerTrustHessian", h)
      rxode2::rxAssignControlValue(.u, "fast", TRUE)
      .u
    }
    # the cache keys themselves: the plan and the grid agree here, so only the "auto" flag differs
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      .a <- .ui("auto")
      .b <- .ui("analytic")
      expect_true(.foceiHessianSweepPlan(.a)$ask && .foceiHessianSweepPlan(.b)$ask)
      expect_false(identical(rxUiGet.foceiModelDigest(list(.a)), rxUiGet.foceiModelDigest(list(.b))))
    })
    expect_true(.foceiOuterAutoTrust(.ui("auto")))
    expect_true(.foceiOuterAutoTrust(.ui(NULL)))
    expect_false(.foceiOuterAutoTrust(.ui("analytic")))
  })

  test_that("the sweep's plan declines what the Hessian entry refuses: priors and an estimated lambda", {
    .ui <- function(model) rxode2::rxUiDecompress(rxode2::rxode2(model))
    .m <- function() {
      ini({
        tcl <- 1
        eta.cl ~ 0.3
        add.sd <- 0.7
        lambda <- c(-2, 1, 2)
      })
      model({
        cl <- exp(tcl + eta.cl)
        cl ~ add(add.sd) + boxCox(lambda)
      })
    }
    expect_match(.foceiHessianSweepWhy(.ui(.m)), "boxCox / yeoJohnson lambda is not covered")
    .fixed <- rxode2::ini(.ui(.m), lambda <- fix(1))
    expect_false(grepl("lambda", paste0("", .foceiHessianSweepWhy(.fixed))))
    .prior <- .ui(.m)
    rxode2::rxAssignControlValue(.prior, "priorSpec", list(1))
    expect_match(.foceiHessianSweepWhy(.prior), "priors is not covered")
  })

  test_that("an explicit covMethod = \"analytic\" is kept unless the option asks for the sweep", {
    skip_if_not(.foceiSweepEngine())
    .fit <- function(opt, ...) {
      .m <- character(0)
      withr::with_options(list(nlmixr2est.outerHessianSweep = opt), {
        .f <- withCallingHandlers(
          suppressWarnings(nlmixr2(
            .sweepModel,
            nlmixr2data::theo_sd,
            "focei",
            foceiControl(print = 0L, calcTables = FALSE, fast = TRUE, ...)
          )),
          message = function(m) {
            .m <<- c(.m, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        )
      })
      list(fit = .f, msg = .m)
    }
    .said <- "R is from the exact sweep Hessian"
    # the sweep on by default: the requested observed-information covariance stays
    .a <- .fit(NULL, covMethod = "analytic")
    expect_false(isTRUE(.a$fit$env$covRSweep))
    expect_identical(.a$fit$env$covRSource, "analytic")
    expect_false(any(grepl(.said, .a$msg, fixed = TRUE)))
    # the option set explicitly: the sweep's R replaces it, and the fit says so
    .b <- .fit(TRUE, covMethod = "analytic")
    skip_if_not(isTRUE(.b$fit$env$covRSweep), "the sweep did not serve this covariance")
    expect_equal(sum(grepl(.said, .b$msg, fixed = TRUE)), 1L)
  })

  test_that("by default only trust \"auto\" asks for the sweep: a curvature or optimizer asked for by name does not", {
    skip_if_not(.foceiSweepEngine())
    .ask <- function(..., option = NULL) {
      withr::with_options(list(nlmixr2est.outerHessianSweep = option), {
        .ui <- rxode2::rxUiDecompress(nlmixr2est::nlmixr2(.sweepModel))
        .c <- foceiControl(fast = TRUE, ...)
        assign("control", .c, envir = .ui)
        .foceiHessianSweepPlan(.ui, caller = "focei")$ask
      })
    }
    expect_true(.ask())
    expect_false(.ask(outerTrustHessian = "analytic"))
    expect_false(.ask(outerTrustHessian = "hybrid"))
    expect_false(.ask(outerOpt = function(...) NULL))
    expect_true(.ask(outerTrustHessian = "analytic", option = TRUE))
    expect_true(.ask(outerOpt = function(...) NULL, option = TRUE))
  })
})

test_that("the cached model of an adjointGrad fit tells trust (sweep serves, no adjoint model) from a custom optimizer, and a declined sweep leaves no adjoint model", {
  skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
  skip_on_cran()
  mk <- function(scaled) {
    if (scaled) {
      function() {
        ini({
          tka <- 0.45
          tcl <- 1
          lemax <- -4
          tv <- 3.45
          add.sd <- 0.7
          eta.ka ~ 0.6
          eta.cl ~ 0.3
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl) * (1 + exp(lemax) * WT)
          v <- exp(tv)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
    } else {
      function() {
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
    }
  }
  probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    fn(par)
    gr(par)
    try(control$hessian(par), silent = TRUE)
    list(x = par, convergence = 0L, message = "probe")
  }
  fit <- function(scaled, opt) {
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressMessages(suppressWarnings(nlmixr2(
        mk(scaled),
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          outerOpt = opt,
          outerTrustHessian = "analytic",
          rxControl = rxode2::rxControl(method = "liblsoda")
        )
      )))
    })
  }
  # trust first: the sweep's own solve serves the gradients, the adjoint is not seeded
  .t <- fit(FALSE, "trust")
  expect_equal(unlist(.t$env$nAdjSeeded)[1], 0)
  # a custom optimizer with the same plan reads the same cache: it must still get the adjoint gradient
  .c <- fit(FALSE, probe)
  skip_if(!isTRUE(.c$env$nAdjSeeded > 0L), "the adjoint was not seeded (rxode2 without the matching slots)")
  expect_gt(unlist(.c$env$nAdjSeeded)[1], 0)
  # a sweep that declines the model (a moving scale that reads a covariate) leaves no adjoint model without a Hessian
  .s <- fit(TRUE, probe)
  expect_equal(unlist(.s$env$nAdjSeeded)[1], 0)
  # the declined fit starts again as the plain call: it reads the same exact Hessian (no status -4) and gives the same fit
  .hess <- NULL
  .probeH <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    fn(par)
    gr(par)
    .hess <<- control$hessian(par)
    list(x = par, convergence = 0L, message = "probe")
  }
  .r <- fit(TRUE, .probeH)
  .hr <- .hess
  .hess <- NULL
  .p <- withr::with_options(
    list(nlmixr2est.outerHessianSweep = TRUE),
    suppressMessages(suppressWarnings(nlmixr2(
      mk(TRUE),
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        adjointGrad = FALSE,
        etaPolish = "none",
        outerOpt = .probeH,
        outerTrustHessian = "analytic",
        rxControl = rxode2::rxControl(method = "liblsoda")
      )
    )))
  )
  expect_true(is.matrix(.hr))
  # two separate fits of the same sweep: vectorised sums can run in another order with another memory
  # alignment, which moves the last bits (CI: relative differences below 1e-14)
  expect_equal(.hr, .hess, tolerance = 1e-12)
  expect_equal(.r$objf, .p$objf, tolerance = 1e-12)
})

test_that("a custom optimizer keeps the adjoint when the sweep is planned but its option was not set", {
  skip_on_cran()
  # the plan of a sweep that is on by default (nlmixr2/nlmixr2est#2207), with no sweep model behind it
  testthat::local_mocked_bindings(
    .foceiHessianSweepPlan = function(ui, ...) list(ask = TRUE, why = NULL),
    .foceiAdjointSweepModel = function(ui, ...) NULL
  )
  probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    fn(par)
    gr(par)
    list(x = par, convergence = 0L, message = "probe")
  }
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
  two <- function() {
    ini({
      lka <- 0.45
      lcl <- 1
      lv <- 3.45
      add.err <- 0.7
      bsv.ka ~ 0.6
      bsv.cl ~ 0.3
    })
    model({
      ka <- exp(lka + bsv.ka)
      cl <- exp(lcl + bsv.cl)
      v <- exp(lv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.err)
    })
  }
  fit <- function(model, option) {
    withr::with_options(list(nlmixr2est.outerHessianSweep = option), {
      suppressMessages(suppressWarnings(nlmixr2(
        model,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          fast = TRUE,
          adjointGrad = TRUE,
          etaPolish = "none",
          outerOpt = probe,
          rxControl = rxode2::rxControl(method = "liblsoda")
        )
      )))
    })
  }
  skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
  .default <- fit(one, NULL)
  expect_gt(sum(.default$env$nAdjSeeded), 0)
  # the option set explicitly: the sweep was asked for, its model declined, so the fit runs the forward route
  .asked <- fit(two, TRUE)
  expect_equal(sum(.asked$env$nAdjSeeded), 0)
})
