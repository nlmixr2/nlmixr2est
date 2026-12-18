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

  test_that("an explicit gradient-based outerOpt is kept", {
    .ctl <- .resolve(.theoAlg, foceiControl(outerOpt = "lbfgsb3c"))
    expect_true(.ctl$fast)
    expect_identical(.ctl$outerOptTxt, "lbfgsb3c")
  })

  test_that("everything else resolves to fast=FALSE", {
    for (.m in list(.theoOde, .theoLin)) {
      .ctl <- .resolve(.m)
      expect_false(.ctl$fast)
      expect_identical(.ctl$outerOptTxt, "bobyqa")
    }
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

  test_that("conditional Hessians and the analytic trust Hessian wait for fast=\"auto\" (#2097)", {
    expect_identical(foceiControl(innerHessian = "conditional")$innerHessian, "conditional")
    expect_identical(foceiControl(detHessian = "conditional")$detHessian, "conditional")
    expect_identical(foceiControl(outerOpt = "trust", outerTrustHessian = "analytic")$outerTrustHessian, "analytic")
    expect_identical(foceiControl(outerOpt = "nlminb", outerTrustHessian = "analytic")$outerTrustHessian, "analytic")
    # still refused at construction when fast=FALSE or the other requirements fail
    expect_error(foceiControl(fast = FALSE, innerHessian = "conditional"), "requires fast")
    expect_error(foceiControl(interaction = FALSE, innerHessian = "conditional"), "requires fast")
    expect_error(foceiControl(fast = FALSE, detHessian = "conditional"), "requires fast")
    # kept when auto resolves to fast=TRUE
    .ctl <- .resolve(.theoAlg, foceiControl(innerHessian = "conditional", detHessian = "conditional"))
    expect_true(.ctl$fast)
    expect_identical(.ctl$innerHessian, "conditional")
    expect_identical(.ctl$detHessian, "conditional")
    .trust <- .resolve(.theoAlg, foceiControl(outerOpt = "trust", outerTrustHessian = "analytic"))
    expect_true(.trust$fast)
    expect_identical(.trust$outerTrustHessian, "analytic")
    # declined with a warning when auto resolves to fast=FALSE
    .ode <- foceiControl(innerHessian = "conditional", detHessian = "conditional")
    expect_warning(
      expect_warning(.ode <- .resolve(.theoOde, .ode), "innerHessian=\"conditional\" needs fast=TRUE"),
      "detHessian=\"conditional\" needs fast=TRUE"
    )
    expect_false(.ode$fast)
    expect_identical(.ode$innerHessian, "focei")
    expect_identical(.ode$detHessian, "focei")
    # nlminb has no demotion of its own: declined here
    expect_warning(
      .nlm <- .resolve(.theoOde, foceiControl(outerOpt = "nlminb", outerTrustHessian = "analytic")),
      "nlminb uses BFGS"
    )
    expect_false(.nlm$fast)
    expect_identical(.nlm$outerTrustHessian, "auto")
    # trust keeps the request for .trustOuterMethod() to demote with its own warning
    expect_no_warning(.tr <- .resolve(.theoOde, foceiControl(outerOpt = "trust", outerTrustHessian = "analytic")))
    expect_identical(.tr$outerTrustHessian, "analytic")
    expect_warning(expect_identical(.trustOuterMethod(.tr), "bfgs"), "needs fast=TRUE")
    # the default Laplace detHessian (detHessFd) is not the user's and is kept
    .lap <- foceiControl()
    .lap$detHessian <- "conditional"
    .lap$detHessFd <- TRUE
    expect_no_warning(.lap <- .resolve(.theoOde, .lap))
    expect_identical(.lap$detHessian, "conditional")
  })

  test_that("a defaulted covGrad follows the resolved fast; an explicit one is kept", {
    expect_false(foceiControl()$covGrad)
    expect_true(.resolve(.theoAlg)$covGrad)
    expect_false(.resolve(.theoOde)$covGrad)
    expect_false(.resolve(.theoAlg, foceiControl(covGrad = FALSE))$covGrad)
    expect_true(.resolve(.theoOde, foceiControl(covGrad = TRUE))$covGrad)
    expect_error(foceiControl(covGrad = "yes"), "covGrad")
    # the resolved trust carries its gradient flag, so a rebuild with fast pinned keeps fast
    .ctl <- .resolve(.theoAlg)
    expect_true(.ctl$outerOptGradient)
    .ctl$fastAuto <- NULL
    expect_true(expect_no_warning(do.call(foceiControl, .ctl))$fast)
  })

  test_that("fast=\"auto\" fits keep or decline the conditional Hessians (#2097)", {
    skip_on_cran()
    .ctl <- list(print = 0, covMethod = "", calcTables = FALSE, maxOuterIterations = 2L)
    .fast <- suppressMessages(nlmixr2(
      .theoAlg,
      .dObs,
      "focei",
      control = c(.ctl, list(innerHessian = "conditional", outerTrustHessian = "analytic"))
    ))
    expect_true(.fast$control$fast)
    expect_identical(.fast$control$innerHessian, "conditional")
    expect_identical(.fast$control$outerTrustHessian, "analytic")
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    # the fit collects the decline into $runInfo
    .ode <- suppressWarnings(suppressMessages(nlmixr2(
      .theoOde,
      nlmixr2data::theo_sd,
      "focei",
      control = c(.ctl, list(innerHessian = "conditional"))
    )))
    expect_true(any(grepl("innerHessian=\"conditional\" needs fast=TRUE", .ode$runInfo, fixed = TRUE)))
    expect_false(.ode$control$fast)
    expect_identical(.ode$control$innerHessian, "focei")
    expect_true(is.finite(.ode$objective))
    # Laplace never resolves fast="auto" to TRUE: declined before its endpoint form is picked
    .lap <- suppressWarnings(suppressMessages(nlmixr2(
      .theoAlg,
      .dObs,
      "laplace",
      control = c(.ctl, list(innerHessian = "conditional"))
    )))
    expect_true(any(grepl("innerHessian=\"conditional\" needs fast=TRUE", .lap$runInfo, fixed = TRUE)))
    expect_false(.lap$control$fast)
    expect_identical(.lap$control$innerHessian, "focei")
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
