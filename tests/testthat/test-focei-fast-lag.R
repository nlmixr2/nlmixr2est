# The analytic outer gradient through lag()/diff() of a calculated variable (#2597)
nmTest({
  .lagIni <- quote({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    tf <- 0.1
    eta.cl ~ 0.1
    eta.f ~ 0.1
    add.sd <- 0.7
  })
  .mk <- function(model, ini = .lagIni) {
    .f <- function() {
      ini({})
      model({})
    }
    .b <- body(.f)
    .b[[2]][[2]] <- ini
    .b[[3]][[2]] <- model
    body(.f) <- .b
    .f
  }
  # f() and the initial value read the lagged variable
  .modF <- .mk(quote({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    bio <- exp(tf + eta.f)
    prev <- lag0(bio, 1)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl / v * central
    f(depot) <- bio
    central(0) <- bio
    cp <- central / v * (1 + 0.1 * prev)
    cp ~ add(add.sd)
  }))
  # reassigned lagged variables, a lag of a lag, diff() and an if block
  .modRe <- .mk(quote({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl / v * central
    c0 <- central / v
    if (time > 5) {
      c0 <- c0 * exp(eta.f)
    }
    c1 <- c0 * lag0(c0)
    c0 <- c0^2
    cp <- central / v + 0.01 * c0 + 0.1 * lag0(c0) + tf * lag0(c1) + 0.1 * diff0(c0)
    cp ~ add(add.sd)
  }))
  # an ODE reads the variable; the residual variance moves with its lag
  .modR <- .mk(quote({
    ka <- exp(tka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.f)
    c0 <- central / v
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - cl * c0
    cp <- 0.5 * c0 + tf * lag0(c0) * c0
    cp ~ prop(add.sd)
  }))
  .dat <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID <= 6, ]

  .fit0 <- function(mod, est, fast, ini = NULL, ...) {
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(mod))
    if (!is.null(ini)) {
      .d <- .ui$iniDf
      .d$est <- ini
      rxode2::ini(.ui) <- .d
    }
    .ctl <- switch(est, focei = foceiControl, foce = foceControl, agq = agqControl)
    .args <- list(
      print = 0,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      sigdig = 6,
      epsilon = 1e-10,
      fast = fast,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11),
      ...
    )
    suppressWarnings(suppressMessages(nlmixr2(.ui, .dat, est = est, control = do.call(.ctl, .args))))
  }

  .checkGrad <- function(mod, est, ...) {
    .fit <- .fit0(mod, est, TRUE, ...)
    .r <- .foceiObjGradRefit(.fit, .uiPinTheta(.fit$ui, .fit))
    expect_gt(.r$nAnalyticGradDirect, 0)
    .g <- .r$gradient
    expect_false(is.null(.g))
    .ini <- rxode2::rxode2(mod)$iniDf
    .h <- 1e-3
    .fd <- vapply(
      which(!is.na(.ini$ntheta)),
      function(i) {
        .o <- vapply(
          c(.h, -.h),
          function(.d) {
            .p <- .ini$est
            .p[i] <- .p[i] + .d
            .fit0(mod, est, FALSE, .p, ...)$objf
          },
          numeric(1)
        )
        (.o[1] - .o[2]) / (2 * .h)
      },
      numeric(1)
    )
    expect_equal(as.numeric(.g[.ini$name[!is.na(.ini$ntheta)]]), .fd, tolerance = 1e-3)
  }

  test_that("the FOCEi gradient chains through a lagged variable that f() reads", {
    .checkGrad(.modF, "focei")
  })

  test_that("the FOCE gradient chains through reassigned lagged variables", {
    .checkGrad(.modRe, "foce")
  })

  test_that("the FOCEi and AGQ gradients chain through a lag in the residual variance", {
    .checkGrad(.modR, "focei")
    .checkGrad(.modR, "agq", nAGQ = 3)
  })

  test_that("a fast fit keeps the analytic gradient and reaches the same objective", {
    .ctl <- function(fast) foceiControl(print = 0, covMethod = "", calcTables = FALSE, fast = fast)
    .slow <- suppressMessages(nlmixr2(.modR, .dat, est = "focei", control = .ctl(FALSE)))
    .fast <- suppressMessages(nlmixr2(.modR, .dat, est = "focei", control = .ctl(TRUE)))
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    expect_lt(.fast$objf, .slow$objf + 0.01)
  })

  test_that("the exact outer Hessian of a lag model is the gradient's derivative", {
    .got <- NULL
    .opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .hess <- control$hessian(par)
      .ref <- vapply(
        seq_along(par),
        function(i) {
          .p <- .m <- par
          .p[i] <- .p[i] + 1e-3
          .m[i] <- .m[i] - 1e-3
          fn(.p)
          .gp <- gr(.p)
          fn(.m)
          (.gp - gr(.m)) / 2e-3
        },
        numeric(length(par))
      )
      .got <<- list(hess = .hess, ref = .ref)
      list(x = par, objective = fn(par), convergence = 0L, message = "")
    }
    suppressWarnings(suppressMessages(nlmixr2(
      .modR,
      .dat,
      est = "focei",
      control = foceiControl(
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = .opt,
        sigdig = 6,
        epsilon = 1e-10,
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11)
      )
    )))
    expect_false(is.null(.got))
    .ref <- (.got$ref + t(.got$ref)) / 2
    expect_lt(norm(.got$hess - .ref, "F") / norm(.ref, "F"), 5e-3)
  })

  .why <- function(line, data = .dat, mod = .modR) {
    .foceiLagOuterWhy(eval(bquote(rxode2::model(rxode2::rxode2(mod), .(line), append = TRUE))), data = data)
  }

  test_that("a lag model whose derivative is not formed is declined", {
    expect_null(.foceiLagOuterWhy(rxode2::rxode2(.modR), data = .dat))
    expect_null(.foceiLagOuterWhy(rxode2::rxode2(.modF), data = .dat))
    expect_match(.foceiLagOuterWhy(rxode2::rxode2(.modR), "vae"), "outside the FOCEi family")
    # a record that moves with a parameter
    expect_match(.why(quote(alag(depot) <- exp(tf))), "estimated alag")
    expect_match(.why(quote(dur(depot) <- exp(tf))), "estimated alag")
    expect_match(.why(quote(mtime(tsw) <- exp(tf))), "estimated event time")
    expect_null(.why(quote(alag(depot) <- 0.1)))
    # an infusion's stop moves with f()
    .inf <- .dat
    .inf$RATE <- ifelse(.inf$AMT > 0, 100, 0)
    expect_match(.foceiLagOuterWhy(rxode2::rxode2(.modF), data = .inf), "infusion")
    expect_null(.foceiLagOuterWhy(rxode2::rxode2(.modR), data = .inf))
    # the history value itself in a dosing modifier
    expect_match(.why(quote(f(depot) <- lag0(c0))), "dosing modifier")
    # a residual-error parameter in the lagged variable
    .modSd <- .mk(quote({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.f)
      d/dt(central) <- -cl / v * central
      c0 <- central / v * (1 + add.sd)
      cp <- c0 + tka * tf * lag0(c0)
      cp ~ add(add.sd)
    }))
    expect_match(.foceiLagOuterWhy(rxode2::rxode2(.modSd), data = .dat), "residual-error parameter")
  })

  test_that("a declined lag model says why and is fit by finite differences", {
    .mod <- rxode2::model(rxode2::rxode2(.modR), alag(depot) <- exp(tf - 3), append = TRUE)
    .fit <- NULL
    expect_message(
      .fit <- suppressWarnings(nlmixr2(
        .mod,
        .dat,
        est = "focei",
        control = foceiControl(print = 0, covMethod = "", calcTables = FALSE, fast = TRUE, maxOuterIterations = 0L)
      )),
      "estimated alag"
    )
    expect_false(.fit$control$fast)
  })

  test_that("a lagged variable stops the mu-reference proof that cannot see through it", {
    .s <- rxode2::rxode2(.modR)$loadPruneSens
    expect_null(.foceiMuRefExprs(.s, rxode2::rxStateOde(.s)))
  })
})
