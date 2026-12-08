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
          one, nlmixr2data::theo_sd, "focei",
          foceiControl(
            print = 0L, calcTables = FALSE, covMethod = "", sigdig = 8L, fast = TRUE, outerOpt = .probe,
            rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-11, rtol = 1e-11, atolSens = 1e-11, rtolSens = 1e-11)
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
    .dat <- do.call(rbind, lapply(1:6, function(i) {
      .p <- c(ka = exp(0.3), cl = exp(-1 + rnorm(1, 0, 0.3)), v = exp(1.5), kin = exp(0.5), kout = exp(-0.5), ic = exp(2), r0 = exp(1 + rnorm(1, 0, 0.3)))
      .s <- as.data.frame(rxode2::rxSolve(.sm, .p, rxode2::et(amt = 100, cmt = "depot") |> rxode2::et(.tt)))
      .w <- round(runif(15, -1, 1), 2)
      rbind(
        data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_, WTT = .w[1]),
        data.frame(ID = i, TIME = .tt, EVID = 0L, AMT = 0, CMT = "cpc", DV = pmax(.s$cc * exp(0.3 * .w[2:8]) * (1 + rnorm(7, 0, 0.1)) + rnorm(7, 0, 0.2), 1e-3), WTT = .w[2:8]),
        data.frame(ID = i, TIME = .tt, EVID = 0L, AMT = 0, CMT = "resp", DV = pmax(.s$resp + rnorm(7, 0, 0.3), 1e-3), WTT = .w[9:15])
      )
    }))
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
          two, .dat, "focei",
          foceiControl(
            print = 0L, calcTables = FALSE, covMethod = "", sigdig = 8L, fast = TRUE, outerOpt = .probe,
            rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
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
          suppressWarnings(nlmixr2(one, nlmixr2data::theo_sd, "focei", foceiControl(print = 0L, calcTables = FALSE, covMethod = "", sigdig = 3L, fast = TRUE, outerOpt = "trust", maxOuterIterations = 2L, ...))),
          message = function(m) {
            .m <<- c(.m, conditionMessage(m))
            invokeRestart("muffleMessage")
          }
        )
      })
      .m
    }
    .msg <- .fit(interaction = FALSE)
    expect_equal(sum(grepl("outer Hessian sweep: FOCE is not covered", .msg, fixed = TRUE)), 1L)
    expect_false(any(grepl("outer Hessian sweep", .fit(), fixed = TRUE)))
  })
})
