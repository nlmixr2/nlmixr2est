# foceiControl(fast="auto"): the analytic outer gradient for closed-form models (#1223)
nmTest({
  .theoAlg <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      k <- cl / v
      cp <- WT * 4.02 * ka / (v * (ka - k)) * (exp(-k * TIME) - exp(-ka * TIME))
      cp ~ add(add.sd)
    })
  }
  .theoOde <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .theoLin <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .dObs <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$EVID == 0, ]
  .env <- function(data = .dObs) list2env(list(data = data))
  .resolve <- function(model, control = foceiControl(), type = "foceiControl", data = .dObs) {
    .ui <- rxode2::rxode2(model)
    suppressMessages(.foceiResolveFastAuto(control, .ui, .env(data), type))
  }

  test_that("fast defaults to \"auto\" and validates", {
    expect_identical(foceiControl()$fast, "auto")
    expect_identical(foceiControl()$outerOptTxt, "bobyqa")
    expect_error(foceiControl(fast = "yes"))
    expect_false(foceiControl(fast = FALSE)$fast)
  })

  test_that("a closed-form model resolves to the fast=TRUE gradient and optimizer", {
    .ctl <- .resolve(.theoAlg)
    expect_true(.ctl$fast)
    expect_identical(.ctl$outerOptTxt, "trust")
    expect_identical(.ctl$outerOptTxt, foceiControl(fast = TRUE)$outerOptTxt)
    expect_equal(.ctl$rel.tol, 10^(-.ctl$sigdig - 2))
    .foce <- .resolve(.theoAlg, foceControl(), type = "foceControl")
    expect_true(.foce$fast)
    expect_identical(.foce$outerOptTxt, "nlminb")
    expect_identical(.foce$outerOptTxt, foceControl(fast = TRUE)$outerOptTxt)
    expect_true(.resolve(.theoAlg, type = "mfoceiControl")$fast)
  })

  test_that("a linCmt() model resolves to fast=TRUE when it can be differentiated twice (#2096)", {
    .d <- nlmixr2data::theo_sd
    .ctl <- .resolve(.theoLin, data = .d)
    expect_identical(.ctl$fast, .foceiLinCmtSecondOrderOk(rxode2::rxode2(.theoLin)))
    expect_identical(.ctl$outerOptTxt, if (.ctl$fast) "trust" else "bobyqa")
    # the second-order reads do not follow a modeled lag, and f() is not a linCmtB() argument
    .withLine <- function(line) {
      .f <- .theoLin
      .b <- body(.f)
      .m <- .b[[3]][[2]]
      .m[[length(.m) + 1L]] <- .m[[length(.m)]]
      .m[[length(.m) - 1L]] <- str2lang(line)
      .b[[3]][[2]] <- .m
      body(.f) <- .b
      .f
    }
    # the resolution itself, whatever rxode2 is installed
    local_mocked_bindings(.foceiLinCmtHasSecondOrder = function() TRUE)
    expect_true(.resolve(.theoLin, data = .d)$fast)
    expect_false(.resolve(.withLine("alag(depot) <- 0.2"), data = .d)$fast)
    expect_false(.resolve(.withLine("f(depot) <- 0.9"), data = .d)$fast)
    # a linCmt() model with ODE states is not closed form
    expect_false(.resolve(.withLine("d/dt(eff) <- cp - eff"), data = .d)$fast)
  })

  test_that("an explicit gradient-based outerOpt is kept", {
    .ctl <- .resolve(.theoAlg, foceiControl(outerOpt = "lbfgsb3c"))
    expect_true(.ctl$fast)
    expect_identical(.ctl$outerOptTxt, "lbfgsb3c")
  })

  test_that("everything else resolves to fast=FALSE", {
    .ctl <- .resolve(.theoOde)
    expect_false(.ctl$fast)
    expect_identical(.ctl$outerOptTxt, "bobyqa")
    # derivative-free outerOpt, explicit or not
    expect_false(.resolve(.theoAlg, foceiControl(outerOpt = "bobyqa"))$fast)
    expect_false(.resolve(.theoAlg, foceiControl(outerOpt = "newuoa"))$fast)
    # a quasi-Newton inner Hessian is only used without the analytic gradient
    expect_false(.resolve(.theoAlg, foceiControl(hessianMethod = "bfgs", innerOpt = "trust"))$fast)
    expect_true(.resolve(.theoAlg, foceiControl(hessianMethod = "fd"))$fast)
    # methods without the auto choice, and the output pass ("")
    for (.t in c("laplaceControl", "agqControl", "foControl", "posthocControl", "impmapControl", "")) {
      expect_false(.resolve(.theoAlg, type = .t)$fast, info = .t)
    }
    # mixtures have no analytic outer gradient
    .theoMix <- function() {
      ini({
        tka <- 0.45
        tcl1 <- 1
        tcl2 <- 2
        tv <- 3.45
        p1 <- 0.3
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv)
        ke <- cl / v
        cp <- WT * 4.02 * ka / (v * (ka - ke)) * (exp(-ke * TIME) - exp(-ka * TIME))
        cp ~ add(add.sd)
      })
    }
    expect_false(.resolve(.theoMix)$fast)
    # quadrature under est="focei" is left to fast=FALSE, as est="agq" is
    expect_false(.resolve(.theoAlg, foceiControl(nAGQ = 3))$fast)
    expect_false(.resolve(.theoAlg, foceiControl(fo = TRUE))$fast)
    # one estimated parameter is fit by stats::optimize, which takes no gradient
    .one <- foceiControl()
    .one$outerOptTxt <- "stats::optimize"
    expect_false(.resolve(.theoAlg, .one)$fast)
    # more than one estimated lambda stays on finite differences
    .twoLam <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
        add.sd2 <- 0.7
        lam1 <- 0.5
        lam2 <- 0.5
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        ke <- cl / v
        cp <- WT * 4.02 * ka / (v * (ka - ke)) * (exp(-ke * TIME) - exp(-ka * TIME))
        cp2 <- 2 * cp
        cp ~ add(add.sd) + boxCox(lam1)
        cp2 ~ add(add.sd2) + boxCox(lam2)
      })
    }
    expect_false(.resolve(.twoLam)$fast)
    # a fixed mu-referenced theta declines the analytic setup
    expect_false(.resolve(.theoAlg |> rxode2::ini(tka = fix(0.45)))$fast)
    # a theta prior keeps the mu-referenced families off the fast path
    .theoPrior <- .theoAlg |> rxode2::ini(prior(tcl) ~ dnorm(1, 0.1))
    expect_false(.resolve(.theoPrior, type = "mfoceiControl")$fast)
    expect_true(.resolve(.theoPrior)$fast)
    # censored data is out of the analytic scope
    .dc <- .dObs
    .dc$CENS <- 0L
    .dc$CENS[1] <- 1L
    expect_false(.resolve(.theoAlg, data = .dc)$fast)
    # explicit fast=FALSE / fast=TRUE are left alone
    expect_false(.resolve(.theoAlg, foceiControl(fast = FALSE))$fast)
    .ctl <- .resolve(.theoOde, foceiControl(fast = TRUE))
    expect_true(.ctl$fast)
    expect_identical(.ctl$outerOptTxt, "trust")
  })

  test_that("a fast=\"auto\" closed-form focei fit matches the bobyqa optimum", {
    skip_on_cran()
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    .fast <- suppressMessages(nlmixr2(.theoAlg, .dObs, "focei", control = .ctl))
    expect_true(.fast$control$fast)
    expect_identical(.fast$control$outerOptTxt, "trust")
    .slow <- suppressMessages(nlmixr2(.theoAlg, .dObs, "focei", control = c(.ctl, list(fast = FALSE))))
    expect_false(.slow$control$fast)
    expect_identical(.slow$control$outerOptTxt, "bobyqa")
    expect_lt(abs(.fast$objective - .slow$objective), 0.05)
    # the analytic gradient ran, and the fit reads it back
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    expect_false(is.null(.foceiGradDirect(.fast)))
    # ... and is right: against central differences away from the optimum
    .off <- .fast$finalUi |> rxode2::ini(tka = 0.2, tcl = 1.2, tv = 3.2)
    .ofv <- function(ui, ...) {
      suppressWarnings(suppressMessages(nlmixr2(
        ui,
        .dObs,
        "focei",
        control = c(.ctl, list(maxOuterIterations = 0L, ...))
      )))
    }
    .g <- .foceiGradDirect(.ofv(.off, fast = TRUE))
    .base <- c(tka = 0.2, tcl = 1.2, tv = 3.2)
    .h <- 1e-3
    .fd <- vapply(
      names(.base),
      function(.n) {
        .at <- function(.v) .ofv(do.call(rxode2::ini, c(list(.off), stats::setNames(list(.v), .n))))$objf
        (.at(.base[[.n]] + .h) - .at(.base[[.n]] - .h)) / (2 * .h)
      },
      numeric(1)
    )
    expect_equal(unname(.g[names(.base)]), unname(.fd), tolerance = 0.01)
  })
  test_that("a fast=\"auto\" closed-form foce fit matches the bobyqa optimum", {
    skip_on_cran()
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    .fast <- suppressMessages(nlmixr2(.theoAlg, .dObs, "foce", control = .ctl))
    expect_true(.fast$control$fast)
    expect_identical(.fast$control$outerOptTxt, "nlminb")
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    .slow <- suppressMessages(nlmixr2(.theoAlg, .dObs, "foce", control = c(.ctl, list(fast = FALSE))))
    expect_lt(abs(.fast$objective - .slow$objective), 0.05)
  })
  test_that("fast=\"auto\" fits: an ODE model keeps bobyqa, mfocei uses the gradient", {
    skip_on_cran()
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    .ode <- suppressMessages(nlmixr2(
      .theoOde,
      nlmixr2data::theo_sd,
      "focei",
      control = c(.ctl, list(maxOuterIterations = 2L))
    ))
    expect_false(.ode$control$fast)
    expect_identical(.ode$control$outerOptTxt, "bobyqa")
    # with its covariance, which the mu families recompute on the full model
    .mu <- suppressWarnings(suppressMessages(
      nlmixr2(.theoAlg, .dObs, "mfocei", control = list(print = 0, calcTables = FALSE))
    ))
    expect_true(.mu$control$fast)
    expect_gt(.mu$env$nAnalyticGradDirect, 0)
    expect_true(is.matrix(.mu$cov))
    expect_true(all(is.finite(.mu$cov)))
    # the full-model recompute runs with the fast the fit resolved to
    .seen <- new.env(parent = emptyenv())
    local_mocked_bindings(nlmixr2 = function(object, data, est, control, ...) {
      .seen$control <- control
      stop("captured")
    })
    .foceiRecomputeCov(.mu, "focei", .mu$foceiControl)
    expect_true(do.call(foceiControl, .seen$control)$fast)
  })
  # analytic outer gradient at `base` against central differences of the objective
  .linGradCheck <- function(ui, base, data, ctl) {
    .ofv <- function(ui) {
      suppressWarnings(suppressMessages(nlmixr2(
        ui,
        data,
        "focei",
        control = c(ctl, list(maxOuterIterations = 0L, fast = TRUE))
      )))
    }
    .f0 <- .ofv(ui)
    expect_true(.f0$control$fast)
    .g <- .foceiGradDirect(.f0)
    .h <- 1e-3
    .fd <- vapply(
      names(base),
      function(.n) {
        .at <- function(.v) .ofv(do.call(rxode2::ini, c(list(ui), stats::setNames(list(.v), .n))))$objf
        (.at(base[[.n]] + .h) - .at(base[[.n]] - .h)) / (2 * .h)
      },
      numeric(1)
    )
    list(analytic = unname(.g[names(base)]), fd = unname(.fd))
  }
  test_that("a fast=\"auto\" linCmt() fit uses the analytic gradient with the hybrid curvature (#2096)", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    .d <- nlmixr2data::theo_sd
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    # reseeding every 2nd curvature call keeps the count below from depending on how fast theo_sd converges
    .fast <- suppressMessages(nlmixr2(.theoLin, .d, "focei", control = c(.ctl, list(outerTrustHybridEvery = 2L))))
    expect_true(.fast$control$fast)
    expect_identical(.fast$control$outerOptTxt, "trust")
    # the hybrid curvature reseeds from the exact outer Hessian (BFGS alone reads it at most once, at the end)
    expect_gte(.fast$env$optReturn$hessianEvaluations, 2L)
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    .slow <- suppressMessages(nlmixr2(.theoLin, .d, "focei", control = c(.ctl, list(fast = FALSE))))
    expect_false(.slow$control$fast)
    expect_lt(.fast$objective - .slow$objective, 0.05)
    expect_true(.fast$control$outerTrustAutoHybrid)
    # a modeled lag has no second-order reads, so the curvature stays BFGS
    .lag <- .theoLin
    .b <- body(.lag)
    .m <- .b[[3]][[2]]
    .m[[length(.m) + 1L]] <- .m[[length(.m)]]
    .m[[length(.m) - 1L]] <- str2lang("alag(depot) <- 0.1")
    .b[[3]][[2]] <- .m
    body(.lag) <- .b
    .lagFit <- suppressWarnings(suppressMessages(
      nlmixr2(.lag, .d, "focei", control = c(.ctl, list(fast = TRUE, maxOuterIterations = 0L)))
    ))
    expect_false(isTRUE(.lagFit$control$outerTrustAutoHybrid))
    # the gradient is right: against central differences away from the optimum
    .base <- c(tka = 0.2, tcl = 1.2, tv = 3.2)
    .off <- do.call(rxode2::ini, c(list(.fast$finalUi), as.list(.base)))
    .chk <- .linGradCheck(.off, .base, .d, .ctl)
    expect_equal(.chk$analytic, .chk$fd, tolerance = 0.01)
    # ... and so is the exact outer Hessian the hybrid curvature reseeds from
    .seen <- new.env(parent = emptyenv())
    .probe <- function(par, fn, gr, lower, upper, control) {
      fn(par)
      .seen$h <- control$hessian(par)
      .gr <- function(x) {
        fn(x)
        gr(x)
      }
      .seen$fd <- vapply(
        seq_along(par),
        function(.i) {
          .e <- replace(numeric(length(par)), .i, 1e-4)
          (.gr(par + .e) - .gr(par - .e)) / 2e-4
        },
        numeric(length(par))
      )
      fn(par)
      list(x = par, convergence = 0L, message = "outer Hessian probe")
    }
    suppressWarnings(suppressMessages(nlmixr2(
      .off,
      .d,
      "focei",
      control = c(.ctl, list(fast = TRUE, outerOpt = .probe))
    )))
    expect_equal(.seen$h, (.seen$fd + t(.seen$fd)) / 2, tolerance = 1e-4)
  })
  test_that("the linCmt() analytic gradient divides by a product volume (#2096)", {
    skip_on_cran()
    # an rxode2 that splices tv*exp(eta.v) ungrouped into the cross derivatives fails the probe
    skip_if_not(
      .foceiLinCmtHasSecondOrder() && isTRUE(.foceiLinCmtSubsGroupOk()),
      "rxode2 without second-order linCmt() or with the Subs() grouping bug"
    )
    .prod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 30
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- tv * exp(eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    .base <- c(tka = 0.2, tcl = 1.2, tv = 25)
    .off <- do.call(rxode2::ini, c(list(rxode2::rxode2(.prod)), as.list(.base)))
    .chk <- .linGradCheck(.off, .base, nlmixr2data::theo_sd, .ctl)
    expect_equal(.chk$analytic, .chk$fd, tolerance = 0.01)
  })
  test_that("a fast=\"auto\" closed-form Poisson fit uses the ll() analytic gradient", {
    skip_on_cran()
    .pois <- function() {
      ini({
        te0 <- log(5)
        eta.e0 ~ 0.3
      })
      model({
        e0 <- exp(te0 + eta.e0)
        effect <- e0
        effect ~ dpois(effect)
      })
    }
    .pd <- data.frame(ID = rep(1:20, each = 3), TIME = rep(c(0, 1, 2), 20))
    .pd$DV <- rxode2::rxWithSeed(1223, rxode2::rxpois(5, n = 60))
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE)
    .fast <- suppressMessages(nlmixr2(.pois, .pd, "focei", control = .ctl))
    expect_true(.fast$control$fast)
    expect_identical(.fast$control$outerOptTxt, "trust")
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    .slow <- suppressMessages(nlmixr2(.pois, .pd, "focei", control = c(.ctl, list(fast = FALSE))))
    expect_lt(abs(.fast$objective - .slow$objective), 0.05)
  })
  test_that("a fit's control re-resolves fast=\"auto\" when it is reused", {
    .ctl <- .resolve(.theoAlg)
    expect_true(.ctl$fast)
    .re <- do.call(foceiControl, .ctl)
    expect_identical(.re$fast, "auto")
    expect_identical(.re$outerOptTxt, "bobyqa")
    expect_equal(.re$rel.tol, 10^(-.re$sigdig))
    # an ODE model refit from that control is not upgraded
    expect_false(.resolve(.theoOde, .re)$fast)
    # nor is a method without the auto choice
    expect_identical(suppressMessages(getValidNlmixrControl(.ctl, "laplace"))$fast, "auto")
    # an explicit outerOpt stays; a *f wrapper still forces fast=TRUE
    .ctl2 <- .resolve(.theoAlg, foceiControl(outerOpt = "lbfgsb3c"))
    expect_identical(do.call(foceiControl, .ctl2)$outerOptTxt, "lbfgsb3c")
    expect_true(getValidNlmixrControl(.ctl, "foceif")$fast)
    # an explicit fast=TRUE is not touched
    expect_true(do.call(foceiControl, foceiControl(fast = TRUE))$fast)
    # nor is a fast set on the reused control
    # ... and its defaulted optimizer follows that fast
    .set <- .ctl
    .set$fast <- FALSE
    .set <- do.call(foceiControl, .set)
    expect_false(.set$fast)
    expect_identical(.set$outerOptTxt, "bobyqa")
    .ode <- .resolve(.theoOde)
    .ode$fast <- TRUE
    .ode <- do.call(foceiControl, .ode)
    expect_true(.ode$fast)
    expect_identical(.ode$outerOptTxt, "trust")
    # a resolved derived control converts with its optimizer defaulted again
    .foce <- .resolve(.theoAlg, foceControl(), type = "foceControl")
    expect_identical(.foce$outerOptTxt, "nlminb")
    .lap <- suppressMessages(getValidNlmixrControl(.foce, "laplace"))
    expect_identical(.lap$fast, "auto")
    expect_identical(.lap$outerOptTxt, "bobyqa")
    expect_equal(.lap$rel.tol, 10^(-.lap$sigdig))
    # an explicit bobyqa on a derived control survives conversion and stays off fast
    .bob <- suppressMessages(getValidNlmixrControl(foceControl(outerOpt = "bobyqa"), "mfocei"))
    expect_false(isTRUE(.bob$outerOptDefault))
    expect_false(.resolve(.theoAlg, .bob, type = "mfoceiControl")$fast)
    # deparsed as asked for
    expect_identical(deparse1(rxUiDeparse(.ctl, "ctl")), "ctl <- foceiControl()")
    # including a control its constructor cannot rebuild (np), resolved to FALSE
    .np <- npagControl(cycles = 3L)
    .np$fast <- FALSE
    .np$fastAuto <- FALSE
    expect_identical(deparse1(rxUiDeparse(.np, "ctl")), "ctl <- npagControl(cycles = 3L)")
  })
})
