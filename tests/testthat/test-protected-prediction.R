nmTest({
  # A prediction rxode2's protected arithmetic freezes (log(0) before the first dose) is a constant to the
  # derivatives of f and of R, in every model a fit builds (#2435).  The reference writes the constant out.
  .mod <- function(err = "add(add.sd)", ini = "", pred = "log(center / v)", ref = FALSE) {
    if (ref) {
      pred <- sub("log(center / v)", "(log(center / v * (1 - FZ) + FZ) - 36.04365338911715 * FZ)", pred, fixed = TRUE)
    }
    eval(parse(
      text = sprintf(
        "function() {
          ini({
            tka <- 0.45
            tcl <- 1
            tv <- 3.45
            add.sd <- 0.5
            %s
            eta.cl ~ 0.2
            eta.v ~ 0.1
          })
          model({
            ka <- exp(tka)
            cl <- exp(tcl + eta.cl)
            v <- exp(tv + eta.v)
            d / dt(depot) <- -ka * depot
            d / dt(center) <- ka * depot - cl / v * center
            lcp <- %s
            lcp ~ %s
          })
        }",
        ini,
        pred,
        err
      )
    ))
  }
  .prop <- "add(add.sd) + prop(prop.sd)"
  .propIni <- "prop.sd <- 0.1"

  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 4, ]
  .dat$FZ <- as.integer(.dat$TIME == 0)
  .obs <- .dat$EVID == 0
  .dat$DV[.obs] <- ifelse(.dat$FZ[.obs] == 1, -35.5, log(pmax(.dat$DV[.obs], 0.1)))
  .shift <- function(by) {
    .dat$DV[.obs] <- .dat$DV[.obs] + by
    .dat
  }
  # M3 rows at the frozen prediction and at the moving ones
  .cens <- function(dat, frozen, moving) {
    dat$CENS <- as.integer(.obs & (dat$FZ == 1 | dat$DV < moving))
    dat$DV[dat$CENS == 1] <- ifelse(dat$FZ[dat$CENS == 1] == 1, frozen, moving)
    dat
  }

  .fit <- function(m, est = "focei", dat = .dat, ...) {
    .ctl <- if (est == "laplace") laplaceControl else foceiControl
    .arg <- list(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 8,
      etaPolish = "none",
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    )
    suppressMessages(suppressWarnings(nlmixr2(m, dat, est, do.call(.ctl, utils::modifyList(.arg, list(...))))))
  }
  .same <- function(f, f0, info) {
    expect_equal(f$objf, f0$objf, tolerance = 1e-7, info = info)
    expect_equal(as.matrix(f$eta[, -1]), as.matrix(f0$eta[, -1]), tolerance = 1e-5, info = info)
  }
  .grad <- function(f, f0, info) {
    .g <- lapply(list(f, f0), nlmixr2ObjGrad, theta = f0$theta * 1.02, omega = f0$omega * 1.1)
    expect_gt(attr(.g[[1]], "nAnalyticGradDirect"), 0)
    expect_equal(.g[[1]]$gradient, .g[[2]]$gradient, tolerance = 1e-5, info = info)
  }

  test_that("the inner model's d(f)/d(eta) and d(R)/d(eta) are 0 where the prediction is frozen", {
    skip_on_cran()
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod(.prop, .propIni)))
    assign("control", foceiControl(), envir = .ui)
    .m <- suppressMessages(rxode2::rxode2(
      paste0(.uiGetThetaEtaParams(.ui, TRUE), "\n", suppressMessages(rxUiGet.foceiEnv(list(.ui)))$..inner)
    ))
    .p <- c("THETA[1]" = 0.45, "THETA[2]" = 1, "THETA[3]" = 3.45, "THETA[4]" = 0.5, "THETA[5]" = 0.1)
    .solve <- function(eta) {
      rxode2::rxSolve(
        .m,
        c(.p, "ETA[1]" = 0.1, "ETA[2]" = eta),
        .dat[.dat$ID == 1, ],
        returnType = "data.frame",
        atol = 1e-12,
        rtol = 1e-12
      )
    }
    .r <- .solve(0.1)
    .fd <- (.solve(0.1 + 1e-4) - .solve(0.1 - 1e-4)) / 2e-4
    expect_equal(.r$rx_pred_[1], log(.Machine$double.eps))
    for (.v in c("rx_pred_", "rx_r_")) {
      .d <- .r[[paste0("rx__sens_", .v, "_BY_ETA_2___")]]
      expect_equal(.d[1], 0)
      expect_true(all(.d[-1] != 0))
      expect_equal(.d, .fd[[.v]], tolerance = 1e-6)
    }
  })

  test_that("focei and foce modes, objective and gradient are those of the constant", {
    skip_on_cran()
    .log <- "log(center / v)"
    for (.c in list(
      list("focei", "add(add.sd)", "", .log, .dat),
      list("focei", .prop, .propIni, .log, .dat),
      list("foce", .prop, .propIni, .log, .dat),
      # the shift keeps the base of a power error positive
      list("focei", "add(add.sd) + pow(prop.sd, pw)", "prop.sd <- 0.1\npw <- 0.8", paste(.log, "+ 40"), .shift(40))
    )) {
      .f <- .fit(.mod(.c[[2]], .c[[3]], .c[[4]]), .c[[1]], .c[[5]], fast = TRUE)
      .f0 <- .fit(.mod(.c[[2]], .c[[3]], .c[[4]], ref = TRUE), .c[[1]], .c[[5]], fast = TRUE)
      .same(.f, .f0, paste(.c[[1]], .c[[2]]))
      .grad(.f, .f0, paste(.c[[1]], .c[[2]]))
    }
  })

  test_that("the adjoint gradient takes the frozen prediction as a constant", {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    # the prediction can also read a fixed mtime() variable
    for (.pred in c("log(center / v)", "log(center / v) + 0.1 * (t > t1)")) {
      .m <- lapply(c(FALSE, TRUE), function(ref) {
        .t <- paste(deparse(.mod(.prop, .propIni, .pred, ref)), collapse = "\n")
        if (grepl("t1", .pred, fixed = TRUE)) {
          .t <- sub("lcp <- ", "mtime(t1) <- 3\nlcp <- ", .t, fixed = TRUE)
        }
        eval(parse(text = .t))
      })
      .f <- .fit(.m[[1]], fast = TRUE, adjointGrad = TRUE)
      expect_true(.f$control$adjointGrad)
      expect_gt(.f$env$nAdjSeeded, 0)
      .f0 <- .fit(.m[[2]], fast = TRUE)
      .same(.f, .f0, .pred)
      .grad(.f, .f0, .pred)
    }
  })

  test_that("the exact outer Hessian, swept or not, takes the frozen prediction as a constant", {
    skip_on_cran()
    .hess <- function(m, sweep) {
      .h <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
        list(x = par, par = par, convergence = 0L, message = "probe", value = fn(par))
      }
      withr::with_options(list(nlmixr2est.outerHessianSweep = sweep), {
        .fit(m, fast = TRUE, outerOpt = .probe, maxOuterIterations = 10L)
      })
      .h
    }
    .h0 <- .hess(.mod(.prop, .propIni, ref = TRUE), FALSE)
    expect_true(is.matrix(.h0) && all(is.finite(.h0)))
    expect_equal(.hess(.mod(.prop, .propIni), FALSE), .h0, tolerance = 1e-5)
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    .swept <- FALSE
    .orig <- .foceiHessianSweepSetup
    local_mocked_bindings(.foceiHessianSweepSetup = function(am) {
      .r <- .orig(am)
      .swept <<- .swept || !is.null(.r$hsTrans)
      .r
    })
    expect_equal(.hess(.mod(.prop, .propIni), TRUE), .h0, tolerance = 1e-5)
    expect_true(.swept)
  })

  test_that("the outer model's sweep and adjoint companions define the masks", {
    skip_on_cran()
    .t <- .foceiDropParam("param(rx_llg_1_)\nparam(a, rx_llc_1_, b)\nd/dt(x)=-a*x", c("rx_llg_1_", "rx_llc_1_"))
    expect_identical(.t, "param(a, b)\nd/dt(x)=-a*x")
    expect_identical(.foceiMaskCompanion("d/dt(x)=0", NULL), "d/dt(x)=0")
    expect_identical(.foceiMaskCompanion("d/dt(x)=0", list(lines = "rx_llg_1_~1")), "rx_llg_1_~1\nd/dt(x)=0")
  })

  .part <- "log(center / v) - 0.01 * v"

  test_that("a censored row takes no derivative from the frozen part of its prediction", {
    skip_on_cran()
    # v still moves the prediction, so the row as a whole is not frozen (rx_llflat_<dir>_, #2228)
    for (.c in list(c("add(add.sd)", ""), c("add(add.sd) + dnorm()", ""), c("add(add.sd) + dt(nu)", "nu <- fix(5)"))) {
      .d <- .cens(.dat, -36.5, 0.5)
      .f <- .fit(.mod(.c[1], .c[2], .part), dat = .d, fast = FALSE)
      .f0 <- .fit(.mod(.c[1], .c[2], .part, ref = TRUE), dat = .d, fast = FALSE)
      .same(.f, .f0, .c[1])
    }
  })

  test_that("the censoring arguments of the outer ll() model are masked", {
    skip_on_cran()
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod(pred = .part)))
    assign("control", laplaceControl(fast = TRUE), envir = .ui)
    rxode2::rxAssignControlValue(.ui, "foceiOuterCens", TRUE)
    .dirs <- c("ETA_1_", "ETA_2_", "THETA_1_", "THETA_2_")
    .am <- suppressMessages(.foceiAnalyticAugModelDirs(.ui, .dirs, llik = TRUE, third = TRUE))
    .f <- sub("^rx_u([0-9]+)_$", "rx_u\\1", .am$cols$lap$cens[1])
    .p <- c(THETA_1_ = 0.45, THETA_2_ = 1, THETA_3_ = 3.45, THETA_4_ = 0.5, ETA_1_ = 0.1, ETA_2_ = 0.1)
    .r <- rxode2::rxSolve(.am$augMod, .p, .dat[.dat$ID == 1, ], returnType = "data.frame")
    # only -0.01 * v moves on the first row
    .v <- -0.01 * exp(3.45 + 0.1)
    expect_equal(.r[[paste0(.f, "f1_ETA_2_")]][1], .v)
    expect_equal(.r[[paste0(.f, "f2_ETA_2__ETA_2_")]][1], .v)
    expect_true(all(abs(.r[[paste0(.f, "f1_ETA_2_")]][-1] - .v) > 1e-3))
  })

  test_that("an ar() residual and a lag()ged prediction are masked too", {
    skip_on_cran()
    for (.c in list(
      list("add(add.sd) + ar(rho)", "rho <- c(0, 0.3, 1)", "log(center / v)"),
      list("add(add.sd)", "", "log(center / v) + 0.1 * lag0(v0, 1)")
    )) {
      .m <- lapply(c(FALSE, TRUE), function(ref) {
        .f <- .mod(.c[[1]], .c[[2]], .c[[3]], ref)
        # the lagged variable has a frozen term of its own
        .v0 <- if (ref) "v0 <- log(center / v * (1 - FZ) + FZ) - 36.04365338911715 * FZ" else "v0 <- log(center / v)"
        eval(parse(text = sub("lcp <- ", paste0(.v0, "\nlcp <- "), paste(deparse(.f), collapse = "\n"), fixed = TRUE)))
      })
      .same(.fit(.m[[1]], fast = FALSE), .fit(.m[[2]], fast = FALSE), .c[[1]])
    }
  })

  test_that("the analytic covariance is that of the constant", {
    skip_on_cran()
    .cov <- function(ref) .fit(.mod(.prop, .propIni, ref = ref), fast = TRUE, covMethod = "analytic")
    .f <- .cov(FALSE)
    .f0 <- .cov(TRUE)
    expect_identical(.f$covMethod, .f0$covMethod)
    expect_match(.f$covMethod, "analytic")
    expect_equal(.f$cov, .f0$cov, tolerance = 1e-4)
  })

  test_that("the theta sensitivities impmap and advi read are masked", {
    skip_on_cran()
    .sens <- function(ref) {
      # without its eta, tv has a sensitivity of its own
      .m <- paste(deparse(.mod(.prop, .propIni, ref = ref)), collapse = "\n")
      .m <- sub("eta.v ~ 0.1", "", sub("tv + eta.v", "tv", .m, fixed = TRUE), fixed = TRUE)
      .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(eval(parse(text = .m))))
      .s <- suppressMessages(.impmapThetaSensModel(.ui))
      .p <- c("THETA[1]" = 0.45, "THETA[2]" = 1, "THETA[3]" = 3.45, "THETA[4]" = 0.5, "THETA[5]" = 0.1)
      .p <- c(.p, "ETA[1]" = 0.1)
      .r <- rxode2::rxSolve(.s, .p, .dat, returnType = "data.frame", atol = 1e-10, rtol = 1e-10)
      .r[
        startsWith(names(.r), "rx_") &
          !startsWith(names(.r), "rx__sens_center") &
          !startsWith(names(.r), "rx__sens_depot")
      ]
    }
    .a <- .sens(FALSE)
    expect_true(any(grepl("BY_THETA", names(.a))))
    expect_equal(.a, .sens(TRUE), tolerance = 1e-6)
  })
})
