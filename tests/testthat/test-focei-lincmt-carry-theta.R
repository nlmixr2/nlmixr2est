test_that("theta-side carry: eligibility, emission and FD (#1003)", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())

  modTheta <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^0.75
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  modThetaNoCov <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl)
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  buildTxt <- function(mod, carry, method = "nlm", interp = "nocb") {
    ui <- suppressMessages(nlmixr2est::nlmixr2(mod))
    u <- rxode2::.copyUi(ui)
    # built for the interpolation it is solved with
    .rc <- rxode2::rxControl(covsInterpolation = interp)
    ctl <- if (method == "nlm") {
      nlmixr2est::nlmControl(linCmtSensCarry = carry, rxControl = .rc)
    } else {
      nlmixr2est::nlsControl(linCmtSensCarry = carry, rxControl = .rc)
    }
    assign("control", ctl, envir = u)
    e <- suppressMessages(if (method == "nlm") u$nlmEnv else u$nlsEnv)
    if (method == "nlm") e$..nlmS else e$..nlsS
  }

  # mechanism: the covariate theta's line is substituted, and only then
  txtC <- buildTxt(modTheta, "auto")
  txtN <- buildTxt(modTheta, "none")
  # rxOptExpr() may share the call under a CSE name with the second-order linCmt() stack
  expect_true(any(grepl("(rx_lcConc_|rx_expr_cse_[0-9]+)~linCmtB", strsplit(txtC, "\n")[[1]])))
  expect_true(any(grepl("rx_lcCarryS0r0_", strsplit(txtC, "\n")[[1]])))
  expect_false(any(grepl("rx_lcCarry|rx_lcConc_", strsplit(txtN, "\n")[[1]])))

  # a model with no covariate on any slot is byte-identical with carry on/off
  expect_identical(buildTxt(modThetaNoCov, "auto"), buildTxt(modThetaNoCov, "none"))

  # FD on theta through the generated gradient model
  ev <- .carryEv()
  ev$dv <- ifelse(ev$evid == 0, c(0, 2, 0, 1.5, 0, 1.2, 0, 0.9)[seq_len(nrow(ev))], 0)
  pars <- c(`THETA[1]` = log(2), `THETA[2]` = log(20), `THETA[3]` = 0.5)
  fdErr <- function(txt, interp = "nocb") {
    m <- suppressWarnings(rxode2::rxode2(txt))
    # under midpoint the model reads wt's hidden copies too
    .ev <- .rxFoceiLinCmtCarryAliasData(ev, if (interp == "midpoint") "wt" else character(0))
    slv <- function(q) {
      rxode2::rxSolve(m, params = q, events = .ev, returnType = "data.frame", covsInterpolation = interp)
    }
    r0 <- slv(pars)
    h <- 1e-5
    vapply(
      1:3,
      function(k) {
        got <- r0[[paste0("rx__sens_rx_pred__BY_THETA_", k, "___")]]
        if (is.null(got)) {
          return(0)
        } # nls carries no residual-sd column
        tn <- paste0("THETA[", k, "]")
        a <- pars
        a[tn] <- a[tn] + h
        b <- pars
        b[tn] <- b[tn] - h
        fd <- (slv(a)$rx_pred_ - slv(b)$rx_pred_) / (2 * h)
        max(abs(got - fd) / (abs(fd) + 1e-8))
      },
      numeric(1)
    )
  }
  errC <- fdErr(txtC)
  errN <- fdErr(txtN)
  expect_true(all(errC < 1e-6))
  # the naive covariate-theta gradient is visibly wrong on the same data
  expect_true(errN[1] > 1e-3)

  # nls: same substitution and FD for the covariate theta
  txtCnls <- buildTxt(modTheta, "auto", "nls")
  expect_true(any(grepl("(rx_lcConc_|rx_expr_cse_[0-9]+)~linCmtB", strsplit(txtCnls, "\n")[[1]])))
  errCnls <- fdErr(txtCnls)
  expect_true(all(errCnls[1:2] < 1e-6))

  # locf and midpoint read the covariate over each interval
  for (.i in c("locf", "midpoint")) {
    expect_true(all(fdErr(buildTxt(modTheta, "auto", interp = .i), .i) < 1e-6), label = .i)
    expect_true(all(fdErr(buildTxt(modTheta, "auto", "nls", .i), .i)[1:2] < 1e-6), label = paste("nls", .i))
  }
})

test_that("theta-side carry eligibility keeps bias-to-false rules", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())

  # a non-separable theta (estimated allometric exponent) is rejected
  modExp <- function() {
    ini({
      tcl <- log(2)
      texp <- 0.75
      tv <- log(20)
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^texp
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  ui <- suppressMessages(nlmixr2est::nlmixr2(modExp))
  s <- suppressMessages(ui$nlmThetaS)
  thetaVars <- paste0("THETA_", seq_len(s$..maxTheta), "_")
  fp <- .rxFoceiCarryPredCall(s)
  expect_false(is.null(fp))
  pairs <- .rxCarryThetaEligible(list(ui), s, thetaVars, fp)
  # two estimated thetas share the cl slot, so BOTH are rejected (one
  # direction per slot; the non-separable texp could not qualify anyway)
  expect_identical(nrow(pairs), 0L)

  # fixing the exponent leaves tcl alone in the slot: eligible again
  modExpFix <- function() {
    ini({
      tcl <- log(2)
      texp <- fix(0.75)
      tv <- log(20)
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^texp
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  ui2 <- suppressMessages(nlmixr2est::nlmixr2(modExpFix))
  s2 <- suppressMessages(ui2$nlmThetaS)
  thetaVars2 <- paste0("THETA_", seq_len(s2$..maxTheta), "_")
  fp2 <- .rxFoceiCarryPredCall(s2)
  pairs2 <- .rxCarryThetaEligible(list(ui2), s2, thetaVars2, fp2)
  expect_true("tcl" %in% pairs2$etaName)
})

test_that("the theta carry takes the one linCmt() call that several endpoints share", {
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_on_cran()

  mod <- function() {
    ini({
      tcl <- log(3)
      tv <- log(30)
      sd <- 0.3
      sd2 <- 0.3
    })
    model({
      cl <- exp(tcl) * wt
      v <- exp(tv)
      cp <- linCmt()
      cp2 <- cp * 2
      cp ~ add(sd)
      cp2 ~ add(sd2)
    })
  }
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      time <- c(1, 2, 3, 4, 6, 8)
      wt <- c(1, 1, 1.5, 1.5, 1.5, 1) + i / 10
      dv <- 3 * exp(-0.1 * time) + 0.1 * sin(time * i)
      rbind(
        data.frame(id = i, time = 0, evid = 1, amt = 100, wt = wt[1], dv = 0, cmt = "central"),
        data.frame(id = i, time = time, evid = 0, amt = 0, wt = wt, dv = dv, cmt = "cp"),
        data.frame(id = i, time = time, evid = 0, amt = 0, wt = wt, dv = 2 * dv + 0.05, cmt = "cp2")
      )
    })
  )
  d <- d[order(d$id, d$time, d$evid != 1), ]

  # nlm's gradient at the initial estimates and central differences
  ui <- rxode2::assertRxUi(mod)
  ctl <- nlmControl(print = 0L, solveType = "grad")
  ret <- new.env(parent = emptyenv())
  .foceiPreProcessData(d, ret, ui, ctl$rxControl)
  on.exit(.nlmFreeEnv())
  p <- setNames(ui$nlmParIni, ui$nlmParName)
  x <- .nlmSetupEnv(p, ui, ret$dataSav, ui$nlmSensModel, ctl)$par.ini + 0
  fd <- vapply(
    seq_along(x),
    function(i) {
      e <- replace(numeric(length(x)), i, 1e-5)
      (nlmSolveR(x + e) - nlmSolveR(x - e)) / 2e-5
    },
    numeric(1)
  )
  expect_equal(as.numeric(attr(.nlmixrNlmFunC(x), "gradient")), fd, tolerance = 1e-4)
})

test_that("a model without etas fits with linear covariate interpolation", {
  skip_on_cran()

  mod <- function() {
    ini({
      tv <- log(3)
      sd <- 0.3
    })
    model({
      v <- exp(tv)
      d/dt(central) <- -0.05 * wt * central
      cp <- central / v
      cp ~ add(sd)
    })
  }
  d <- data.frame(id = rep(1:4, each = 4), time = rep(0:3, 4), evid = rep(c(1, 0, 0, 0), 4))
  d$amt <- 10 * d$evid
  d$wt <- 1 + d$time / 10
  d$dv <- ifelse(d$evid == 1, 0, 3 * exp(-0.05 * d$time))
  ctl <- nlmControl(print = 0L, rxControl = rxode2::rxControl(covsInterpolation = "linear"))
  expect_error(suppressMessages(suppressWarnings(nlmixr2(mod, d, "nlm", ctl))), NA)
})
