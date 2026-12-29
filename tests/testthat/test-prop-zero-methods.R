test_that("every model-building control takes propZero = 'focei' or 'legacy' (#1625)", {
  for (.ctl in list(
    foceiControl,
    laplaceControl,
    foControl,
    nlmControl,
    nlminbControl,
    nlsControl,
    optimControl,
    bobyqaControl,
    newuoaControl,
    uobyqaControl,
    n1qn1Control,
    lbfgsb3cControl,
    trustControl,
    vaeControl,
    emviControl,
    saemControl
  )) {
    expect_equal(.ctl()$propZero, "focei")
    expect_equal(.ctl(propZero = "legacy")$propZero, "legacy")
    expect_error(.ctl(propZero = "zero"))
  }
})

test_that(".foceiZeroGuard adds FOCEi's zero rule after the residual SD", {
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(function() {
    ini({
      tcl <- 1
      prop.sd <- 0.1
    })
    model({
      cl <- exp(tcl)
      v <- 70
      linCmt() ~ prop(prop.sd)
    })
  }))
  .lines <- list(quote(rx_rll_ ~ sqrt((rx_pred_f_ * prop.sd)^2)), quote(rx_pred_ ~ llikNorm(DV, rx_pred_, rx_rll_)))
  .ui$control <- nlmControl()
  .g <- .foceiZeroGuard(.lines, .ui)
  # three lines after the SD: the two hard switches and the linear blend
  expect_length(.g, 5L)
  expect_false(any(vapply(.g, function(x) identical(x[[1]], quote(`if`)), logical(1))))
  # an SD of 0 becomes 1, a tiny one the square root of FOCEi's variance floor
  .ev <- function(x) {
    rx_rll_ <- x
    for (.i in 2:4) {
      eval(str2lang(paste(gsub("~", "<-", deparse(.g[[.i]])), collapse = "\n")))
    }
    rx_rll_
  }
  # the rule as written before the linear form: values must agree everywhere
  .old <- function(v, floor) {
    if (v * 1e30 <= 0) {
      1
    } else if (v * 1e30 < floor * 1e30) {
      floor
    } else {
      v
    }
  }
  .fl <- sqrt(.foceiRFloor)
  for (.v in c(-1, -1e-300, -0, 0, 1e-300, .fl / 2, .fl * (1 - 1e-15), .fl, .fl * (1 + 1e-15), 1e-5, 0.2, 1e30, Inf)) {
    expect_identical(.ev(.v), .old(.v, .fl), info = format(.v))
  }
  # NaN passes through the old rule (every comparison with NaN is false in the model code)
  expect_true(is.na(.ev(NaN)))
  # -Inf: the old rule gave 1; the linear form gives NaN (0 * -Inf).  It cannot be reached: the
  # value is a standard deviation (sqrt of a square) or a power of a prediction, never -Inf,
  # and a branch-free clamp of v would need max()/ifelse(), which symengine differentiates
  # into unevaluated Derivative() terms.
  expect_true(is.nan(.ev(-Inf)))
  expect_equal(.ev(0), 1)
  expect_equal(.ev(1e-30), sqrt(.foceiRFloor))
  expect_equal(.ev(0.2), 0.2)
  # the legacy rule leaves the lines alone, and a constant SD needs no guard
  .ui$control <- nlmControl(propZero = "legacy")
  expect_identical(.foceiZeroGuard(.lines, .ui), .lines)
  # but not for the Gaussian endpoints a Laplace fit rewrites to their log-density (#2589)
  .pd <- .ui$predDf
  .pd$distribution <- "dnorm"
  assign(".predDfFocei", .pd, envir = .ui)
  expect_identical(.foceiZeroGuard(.lines, .ui), .lines)
  assign(".predDfFocei", structure(.pd, laplaceGauss = TRUE), envir = .ui)
  expect_identical(.foceiZeroGuard(.lines, .ui), .g)
  rm(".predDfFocei", envir = .ui)
  .ui$control <- nlmControl()
  expect_length(.foceiZeroGuard(list(quote(rx_rll_ ~ 1)), .ui), 1L)
  # the variance form used by nls guards rx_r_ at the variance floor itself
  .gr <- .foceiZeroGuard(list(quote(rx_r_ ~ (rx_pred_f_ * prop.sd)^2)), .ui, "rx_r_")
  expect_length(.gr, 4L)
  .evR <- function(x) {
    rx_r_ <- x
    for (.i in 2:4) {
      eval(str2lang(paste(gsub("~", "<-", deparse(.gr[[.i]])), collapse = "\n")))
    }
    rx_r_
  }
  # the floor as the model text writes it (15 significant digits)
  .flR <- as.numeric(deparse(.foceiRFloor))
  for (.v in c(-1, -0, 0, 1e-300, .flR / 2, .flR * (1 - 1e-15), .flR, .flR * (1 + 1e-15), 1e-30, 0.2, Inf)) {
    expect_identical(.evR(.v), .old(.v, .flR), info = format(.v))
  }
})

.zeroGuardSE <- function() {
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(function() {
    ini({
      tcl <- 1
      prop.sd <- 0.1
    })
    model({
      cl <- exp(tcl)
      v <- 70
      linCmt() ~ prop(prop.sd)
    })
  }))
  .ui$control <- nlmControl()
  .g <- .foceiZeroGuard(list(quote(rx_rll_ ~ f * prop.sd)), .ui)
  .txt <- paste(
    c("f = a*exp(eta)", vapply(.g, function(x) paste(gsub("~", "=", deparse(x)), collapse = ""), ""), "y = rx_rll_"),
    collapse = "\n"
  )
  rxode2::rxS(.txt)
}

test_that("every derivative of the guarded SD is the unguarded one times (1 - lt) (#1625)", {
  skip_if_not_installed("symengine")
  .s <- .zeroGuardSE()
  .d <- .s$y
  for (.k in 1:3) {
    .d <- symengine::D(.d, "eta")
    .ch <- as.character(.d)
    .t <- eval(bquote(rxode2::rxFromSE(.(.ch))))
    expect_false(grepl("Derivative|Subs|tanh|ifelse", .t), info = .t)
    # f = a * exp(eta), rx_rll_ = f * prop.sd: every eta derivative is f * prop.sd, masked below the floor
    .at <- function(a) eval(str2lang(.t), list(a = a, eta = 0, prop.sd = 0.1))
    expect_equal(.at(1), 0.1, info = .t)
    expect_equal(.at(1e-25), 0, info = .t)
    expect_equal(.at(0), 0, info = .t)
  }
})

test_that("the zero guard adds no derivative text to the sensitivities (#1625)", {
  skip_if_not_installed("symengine")
  # needs rxode2's constant treatment of 1e30-scaled switches (nlmixr2/rxode2#2667)
  skip_if_not(exists(".rxSEhardStep", envir = asNamespace("rxode2")))
  .s <- .zeroGuardSE()
  .d1 <- symengine::D(symengine::D(symengine::D(.s$y, "eta"), "eta"), "eta")
  expect_false(grepl("Derivative(", as.character(.d1), fixed = TRUE))
  # the mask itself: with the switches off the derivative is the unguarded one, with them on it is 0
  .sw <- grep("^rx_hs_", symengine::free_symbols(.d1), value = TRUE)
  expect_gt(length(.sw), 0L)
  .at <- function(val) {
    .l <- stats::setNames(rep(list(symengine::S(as.character(val))), length(.sw)), .sw)
    .l <- c(.l, list(a = symengine::S("1"), eta = symengine::S("0"), prop.sd = symengine::S("0.1")))
    as.numeric(as.character(symengine::evalf(do.call(symengine::subs, c(list(.d1), .l)))))
  }
  # f = a * exp(eta), rx_rll_ = f * prop.sd: third derivative in eta at eta = 0 is a * prop.sd
  expect_equal(.at(0), 0.1)
  expect_equal(.at(1), 0)
})

nmTest({
  # pre-dose observations have a prediction of exactly 0, so a prop() error has
  # residual variance 0 there
  .testSeed(42)
  .times <- c(1.5, 2, 4, 8, 12, 24)
  .d <- do.call(
    rbind,
    lapply(1:8, function(i) {
      .eta <- rnorm(1, 0, 0.3)
      .f <- 320 / 70 * exp(-exp(log(4) + .eta) / 70 * (.times - 1))
      rbind(
        data.frame(ID = i, TIME = 0, DV = 0.1 * i, AMT = 0, EVID = 0),
        data.frame(ID = i, TIME = 1, DV = NA_real_, AMT = 320, EVID = 1),
        data.frame(ID = i, TIME = .times, DV = .f * (1 + rnorm(length(.times), 0, 0.1)), AMT = 0, EVID = 0)
      )
    })
  )
  .pre <- .d$EVID == 0 & .d$TIME == 0
  .d2 <- .d
  .d2$DV[.pre] <- 50 * .d2$DV[.pre]
  .mod <- function() {
    ini({
      tcl <- log(4)
      prop.sd <- 0.1
    })
    model({
      cl <- exp(tcl)
      v <- 70
      linCmt() ~ prop(prop.sd)
    })
  }
  # -2LL of the closed-form model with FOCEi's rule (SD 1 at a zero prediction)
  .obs <- .d[.d$EVID == 0, ]
  .ref <- function(p) {
    .f <- ifelse(.obs$TIME < 1, 0, 320 / 70 * exp(-exp(p[1]) / 70 * (.obs$TIME - 1)))
    .sd <- p[2] * .f
    .sd[.sd == 0] <- 1
    sum(log(2 * pi) + 2 * log(.sd) + ((.obs$DV - .f) / .sd)^2)
  }

  test_that("nlm takes a zero residual variance as 1 with an exact gradient (#1625)", {
    .fit <- function(propZero) {
      suppressMessages(nlmixr2(
        .mod,
        .d,
        est = "nlm",
        control = nlmControl(print = 0, calcTables = FALSE, covMethod = "", propZero = propZero)
      ))
    }
    .f <- .fit("focei")
    # the guard's comparison must not perturb the gradient: same optimum as the
    # true -2LL, and as rxode2ll's llikNorm() (which also takes SD 0 as 1)
    .opt <- stats::optim(c(1.3, 0.2), .ref, method = "L-BFGS-B", lower = c(-Inf, 1e-4), control = list(factr = 1))
    expect_equal(unname(.f$theta), .opt$par, tolerance = 1e-4)
    .l <- .fit("legacy")
    expect_equal(.f$theta, .l$theta, tolerance = 1e-5)
    expect_equal(.f$objf, .l$objf, tolerance = 1e-5)
  })

  test_that("nls takes a zero residual variance as 1 (#1625)", {
    .fit <- function(d, propZero) {
      suppressMessages(nlmixr2(
        .mod,
        d,
        est = "nls",
        control = nlsControl(print = 0, calcTables = FALSE, propZero = propZero)
      ))
    }
    .f <- .fit(.d, "focei")
    expect_true(is.finite(.f$objf))
    # those rows' variance holds no parameter, so their DV cannot move the fit
    expect_equal(.fit(.d2, "focei")$theta[["tcl"]], .f$theta[["tcl"]], tolerance = 1e-6)
    # the legacy rule divided by DBL_EPSILON there, which wrecks the fit
    expect_gt(.fit(.d, "legacy")$theta[["prop.sd"]], 1e6)
  })

  test_that("nls leaves replaced-variance rows out of its residual SD and logLik (#1793)", {
    for (.alg in c("LM", "port", "default")) {
      .fit <- function(d) {
        suppressMessages(nlmixr2(
          .mod,
          d,
          est = "nls",
          control = nlsControl(algorithm = .alg, print = 0, calcTables = FALSE)
        ))
      }
      .f <- .fit(.d)
      .r <- .fit(.d[!.pre, ])
      # the flag marks the pre-dose rows, one per subject
      expect_identical(sum(.f$env$nls$zeroVar), sum(.pre), info = .alg)
      # the replaced rows still enter the optimizer's convergence test
      expect_equal(.f$theta, .r$theta, tolerance = 1e-4, info = .alg)
      expect_equal(as.numeric(logLik(.f)), as.numeric(logLik(.r)), tolerance = 1e-6, info = .alg)
      expect_equal(attr(logLik(.f), "nobs"), attr(logLik(.r), "nobs"), info = .alg)
      expect_equal(.f$objDf$OBJF, .r$objDf$OBJF, tolerance = 1e-6, info = .alg)
      expect_equal(BIC(.f), BIC(.r), tolerance = 1e-6, info = .alg)
      # minpack.lm's J'J is from its last accepted step, which the path moves
      expect_equal(.f$cov, .r$cov, tolerance = 1e-3, info = .alg)
    }
    # a variance that is only floored (prediction about 1e-22) is still counted
    .late <- rbind(.d, data.frame(ID = 8, TIME = 900, DV = 0, AMT = 0, EVID = 0))
    .f <- suppressMessages(nlmixr2(.mod, .late, est = "nls", control = nlsControl(print = 0, calcTables = FALSE)))
    expect_identical(sum(.f$env$nls$zeroVar), sum(.pre))
    expect_equal(attr(logLik(.f), "nobs"), sum(.late$EVID == 0) - sum(.pre))
  })
})
