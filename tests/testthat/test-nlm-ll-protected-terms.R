nmTest({
  # An nlm-family theta gradient has no derivative of a term rxode2's protected arithmetic freezes (#2434).

  # events (DV = 1) at zero hazard (FZ = 1): the switch is off, or no drug yet
  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 3, ]
  .i <- seq_len(nrow(.dat))
  .dat$ON <- as.integer(.i %% 4 != 0)
  .dat$DV <- as.integer(.dat$EVID == 0 & .i %% 2 == 0)
  .dat$FZ <- as.integer(.dat$ON == 0 | .dat$TIME == 0)
  .dat$LATE <- as.integer(.dat$TIME > 4)

  # the same log-density with the frozen log() written as the constant it is
  .ref <- function(m) {
    .t <- paste(deparse(m), collapse = "\n")
    .r <- sub("DV * log(haz)", "DV * (log(haz * (1 - FZ) + FZ) - 36.04365338911715 * FZ)", .t, fixed = TRUE)
    stopifnot(!identical(.r, .t))
    eval(parse(text = .r))
  }

  # value and theta columns of the gradient model, and the central differences of the value
  .grad <- function(m, th, sens = "nlm", dat = .dat, h = 1e-5) {
    # built for the interpolation it is solved with: the linCmt() carry needs it
    .ui <- rxode2::.copyUi(rxode2::assertRxUi(m))
    assign(
      "control",
      if (sens == "nls") {
        nlsControl(rxControl = rxode2::rxControl(covsInterpolation = "nocb"))
      } else {
        nlmControl(rxControl = rxode2::rxControl(covsInterpolation = "nocb"))
      },
      envir = .ui
    )
    .mod <- suppressMessages(suppressWarnings(if (sens == "nls") .ui$nlsSensModel else .ui$nlmSensModel))$thetaGrad
    .solve <- function(t) {
      rxode2::rxSolve(
        .mod,
        stats::setNames(t, paste0("THETA[", seq_along(t), "]")),
        dat,
        addCov = TRUE,
        covsInterpolation = "nocb",
        returnType = "data.frame",
        atol = 1e-12,
        rtol = 1e-12
      )
    }
    .r <- .solve(th)
    .fd <- vapply(
      seq_along(th),
      function(.k) {
        .d <- replace(numeric(length(th)), .k, h)
        (.solve(th + .d)$rx_pred_ - .solve(th - .d)$rx_pred_) / (2 * h)
      },
      numeric(nrow(.r))
    )
    list(
      value = .r$rx_pred_,
      grad = unname(as.matrix(.r[paste0("rx__sens_rx_pred__BY_THETA_", seq_along(th), "___")])),
      fd = unname(.fd),
      text = rxode2::rxModelVars(.mod)$model[["normModel"]]
    )
  }

  # the columns are compared with those of the reference model and with differences
  .expectMasked <- function(m, th, ..., info = NULL) {
    .g <- .grad(m, th, ...)
    .g0 <- .grad(.ref(m), th, ...)
    expect_match(.g$text, "rx_ll(v[0-9]+_)?g_1_", info = info)
    expect_equal(.g$value, .g0$value, tolerance = 1e-8, info = info)
    expect_equal(.g$grad, .g0$grad, tolerance = 1e-6, info = info)
    expect_equal(.g$grad, .g$fd, tolerance = 1e-5, info = info)
  }

  .ode <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tlh <- -1.2
    })
    model({
      d / dt(depot) <- -1.5 * depot
      d / dt(center) <- 1.5 * depot - exp(tcl) / exp(tv) * center
      haz <- exp(tlh) * center / exp(tv) * ON
      d / dt(cumhaz) <- haz
      ll(err) ~ DV * log(haz) - cumhaz
    })
  }

  test_that("a frozen term beside a moving one has no theta derivative", {
    skip_on_cran()
    .expectMasked(.ode, c(1, 3.45, -1.2))
  })

  test_that("a lag()ged variable's frozen term has no theta derivative", {
    skip_on_cran()
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tlh <- -1.2
      })
      model({
        d / dt(depot) <- -1.5 * depot
        d / dt(center) <- 1.5 * depot - exp(tcl) / exp(tv) * center
        cp <- center / exp(tv)
        haz <- exp(tlh) * cp * ON
        w <- DV * log(haz) - cp / 5
        ll(err) ~ w + 0.3 * lag0(w, 1) - 0.1 * lag0(cp, 1) * exp(tlh)
      })
    }
    .expectMasked(.m, c(1, 3.45, -1.2))
  })

  test_that("a frozen term of a linCmt() log-density has no theta derivative, with or without the carry", {
    skip_on_cran()
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlh <- -1.2
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        cp <- linCmt()
        haz <- exp(tlh) * cp * ON
        ll(err) ~ DV * log(haz) - exp(tlh) * cp / 5
      })
    }
    .expectMasked(.m, c(0.45, 1, 3.45, -1.2), info = "plain")
    # a time-varying covariate on a linCmt() parameter takes the sensitivity carry, which needs
    # a single linCmt() call in the log-density
    .carry <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlh <- -1.2
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + 0.3 * LATE)
        v <- exp(tv)
        cp <- linCmt()
        haz <- exp(tlh) * cp * ON
        ll(err) ~ DV * log(haz) - exp(tlh)
      })
    }
    expect_match(.grad(.carry, c(0.45, 1, 3.45, -1.2))$text, "rx_lcCarry", fixed = TRUE)
    .expectMasked(.carry, c(0.45, 1, 3.45, -1.2), info = "carry")
  })

  test_that("a frozen Gaussian prediction has no theta derivative in nlm or nls", {
    skip_on_cran()
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        d / dt(center) <- -exp(tcl) / exp(tv) * center
        lcp <- log(center / exp(tv))
        lcp ~ add(add.sd)
      })
    }
    .d <- .dat
    .d$CMT <- "center"
    .d$DV <- log(.d$DV + 1)
    # nothing has been dosed on the first record of each subject
    .d <- rbind(transform(.d[.d$EVID == 0 & .d$TIME == 0, ], TIME = -1), .d)
    .d <- .d[order(.d$ID, .d$TIME), ]
    for (.sens in c("nlm", "nls")) {
      .th <- if (.sens == "nlm") c(1, 3.45, 0.7) else c(1, 3.45)
      .g <- .grad(.m, .th, sens = .sens, dat = .d)
      expect_match(.g$text, "rx_llg_1_", fixed = TRUE, info = .sens)
      expect_equal(.g$grad, .g$fd, tolerance = 1e-5, info = .sens)
    }
  })

  test_that("an nlm fit of a frozen term matches the fit of the constant", {
    skip_on_cran()
    .ctl <- nlmControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      solveType = "grad",
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10)
    )
    .fit <- function(m) suppressMessages(suppressWarnings(nlmixr2(m, .dat, "nlm", .ctl)))
    .f <- .fit(.ode)
    .f0 <- .fit(.ref(.ode))
    expect_equal(.f$theta, .f0$theta, tolerance = 1e-5)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-7)
  })
})
