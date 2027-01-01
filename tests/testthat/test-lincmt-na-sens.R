# an analytic eta sensitivity that is not a number is never read as a slope of 0: the finite differences of the
# failed-sensitivity route serve the subject, and the fit says so

nmTest({
  # the value is right, the derivative that rxode2 is given is NA
  .naFun <- function() {
    rxode2::rxFun("rxNaSensId", "x", "double rxNaSensId(double x) { return x; }")
    rxode2::rxFun("rxNaSensD", "x", "double rxNaSensD(double x) { return NA_REAL; }")
    rxode2::rxD("rxNaSensId", list(function(x) paste0("rxNaSensD(", x, ")")))
  }
  .data <- do.call(
    rbind,
    lapply(1:3, function(i) {
      .t <- c(1.13, 2.37, 4.11, 7.9, 9.5, 11.3, 18.7) + i / 100
      data.frame(
        ID = i,
        TIME = c(0, .t),
        EVID = c(1, 0 * .t),
        AMT = c(100, 0 * .t),
        CMT = "central",
        DV = c(NA, 7 * exp(-0.09 * .t) + 0.4 * sin(i + .t))
      )
    })
  )
  .fit <- function(par, eta, est) {
    .m <- eval(parse(
      text = paste0(
        "function() {\n ini({ tcl <- -0.1; tv <- 2.3; tp <- -0.7; eta.cl ~ 0.1; eta.p ~ 0.1; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl + eta.cl); v <- exp(tv)\n ",
        par,
        "(central) <- exp(tp + ",
        eta,
        ")\n cp <- linCmt(cl, v)\n cp ~ add(add.sd) })\n}"
      )
    ))
    .ctl <- if (est == "laplace") laplaceControl else foceiControl
    suppressMessages(suppressWarnings(nlmixr2(
      .m,
      .data,
      est,
      .ctl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
    )))
  }

  test_that("an NA sensitivity of a linCmt() dose parameter takes differences", {
    skip_on_cran()
    .naFun()
    withr::defer({
      rxode2::rxRmFun("rxNaSensId")
      rxode2::rxRmFun("rxNaSensD")
    })
    for (.p in c("alag", "f")) {
      for (.e in c("focei", "laplace")) {
        .ref <- .fit(.p, "eta.p", .e)
        .na <- .fit(.p, "rxNaSensId(eta.p)", .e)
        .info <- paste(.p, .e)
        expect_equal(.na$eta$eta.p, .ref$eta$eta.p, tolerance = 1e-2, info = .info)
        expect_equal(.na$objf, .ref$objf, tolerance = 1e-3, info = .info)
        expect_true(any(grepl("eta sensitivity not a number", .na$runInfo)), info = .info)
        expect_false(any(grepl("slope 0", .na$runInfo)), info = .info)
        expect_false(any(grepl("eta sensitivity not a number", .ref$runInfo)), info = .info)
      }
    }
  })

  test_that("the fused theta gradient does not read the prediction model's solve of such a subject", {
    skip_on_cran()
    .naFun()
    withr::defer({
      foceiLikUnload()
      rxode2::rxRmFun("rxNaSensId")
      rxode2::rxRmFun("rxNaSensD")
    })
    .theta <- function(eta) {
      .m <- eval(str2lang(paste0(
        "function() {\n ini({ tcl <- -0.1; tv <- 2.3; eta.s ~ 0.1; add.sd <- 0.4 })\n",
        " model({ cl <- exp(tcl); v <- exp(tv)\n d/dt(central) <- -cl / v * central\n cp <- central / v * exp(",
        eta,
        ")\n cp ~ add(add.sd) })\n}"
      )))
      suppressMessages(suppressWarnings(foceiLikLoad(.m, .data, "focei", scale = "natural", combSens = TRUE)))
      .r <- foceiLikCondBatchThetaGrad_(matrix(c(0.1, -0.1, 0.2), 3, 1), 1L)
      foceiLikUnload()
      .r
    }
    .ref <- .theta("eta.s")
    .na <- .theta("rxNaSensId(eta.s)")
    expect_equal(.na$nBad, 0L)
    expect_equal(.na$value, .ref$value, tolerance = 1e-5)
    expect_equal(.na$gradEta, .ref$gradEta, tolerance = 1e-3)
    expect_equal(.na$dTheta, .ref$dTheta, tolerance = 1e-4)
    # the differences ran: the gradient is not the analytic one to the last digit
    expect_false(identical(.na$gradEta, .ref$gradEta))
  })

  .odeMod <- function(eta) {
    eval(str2lang(paste0(
      "function() {\n ini({ tcl <- -0.1; eta.cl ~ 0.05; eta.s ~ 0.05; add.sd <- 0.4 })\n",
      " model({ cl <- exp(tcl + eta.cl); v <- 13.5\n d/dt(central) <- -cl / v * central\n",
      " cp <- central / v * exp(",
      eta,
      ")\n cp ~ add(add.sd) })\n}"
    )))
  }

  test_that("the vae reads the predictions of such a subject from the prediction model's solve", {
    skip_on_cran()
    .naFun()
    withr::defer({
      rxode2::rxRmFun("rxNaSensId")
      rxode2::rxRmFun("rxNaSensD")
    })
    .eta <- matrix(c(0.1, -0.1, 0.2, 0.05, 0.1, -0.2), 3)
    .preds <- function(eta) {
      .ui <- rxode2::assertRxUi(.odeMod(eta))
      suppressMessages(.vaeInnerSetup(.ui, .data, NULL, vaeControl(print = 0L)))
      on.exit(.vaeInnerFree())
      vaeInnerLik(.eta, 1L, TRUE, TRUE)
    }
    .ref <- .preds("eta.s")
    .na <- .preds("rxNaSensId(eta.s)")
    expect_equal(.na$obj, .ref$obj, tolerance = 1e-4)
    expect_equal(.na$f, .ref$f, tolerance = 1e-4)
    # the frozen states of the residual step are the prediction model's too
    .fit <- function(eta) {
      suppressMessages(suppressWarnings(nlmixr2(
        .odeMod(eta),
        .data,
        "vae",
        vaeControl(print = 0L, calcTables = FALSE, covMethod = "", itersBurnIn = 5L, iters = 20L)
      )))
    }
    .ref <- .fit("eta.s")
    .na <- .fit("rxNaSensId(eta.s)")
    expect_true(any(grepl("eta sensitivity not a number", .na$runInfo)))
    expect_equal(.na$theta, .ref$theta, tolerance = 1e-3)
  })

  test_that("the residual moment of npag and npb reads the prediction model's solve of such a subject", {
    skip_on_cran()
    .naFun()
    withr::defer({
      rxode2::rxRmFun("rxNaSensId")
      rxode2::rxRmFun("rxNaSensD")
    })
    .ctl <- list(
      npag = npagControl(print = 0L, calcTables = FALSE, covMethod = "", cycles = 5L),
      npb = npbControl(print = 0L, calcTables = FALSE, covMethod = "", burnin = 20L, nsamp = 20L)
    )
    for (.e in names(.ctl)) {
      .fit <- function(eta) suppressMessages(suppressWarnings(nlmixr2(.odeMod(eta), .data, .e, .ctl[[.e]])))
      .ref <- .fit("eta.s")
      .na <- .fit("rxNaSensId(eta.s)")
      expect_true(any(grepl("eta sensitivity not a number", .na$runInfo)), info = .e)
      expect_equal(.na$theta, .ref$theta, tolerance = 1e-3, info = .e)
    }
  })
})
