.mu7Ini <- function(tv = "tv <- 30", extra = character(0)) {
  c(
    "tka <- log(1.5)",
    "tcl <- log(2.7)",
    tv,
    extra,
    "eta.ka ~ 0.1",
    "eta.cl ~ 0.1",
    "eta.v ~ 0.1",
    "add.sd <- 0.7"
  )
}

.mu7Lines <- function(v) {
  c("ka <- exp(tka + eta.ka)", "cl <- exp(tcl + eta.cl)", v, "linCmt() ~ add(add.sd)")
}

.mu7Run <- function(v, tv = "tv <- 30", extra = character(0), ...) {
  .muRwRun(.muRwModel(.mu7Lines(v), .mu7Ini(tv, extra)), ...)
}

.mu7Item <- function(x) paste0(.muLabel(7), " item: ", x)

test_that("mu7: the sign of a typical value comes from its bounds and start", {
  expect_equal(.muNatSign(-Inf, Inf, 30), structure(1, forced = TRUE))
  expect_equal(.muNatSign(-Inf, Inf, -30), structure(-1, forced = TRUE))
  expect_identical(.muNatSign(0, Inf, 30), 1)
  expect_identical(.muNatSign(1, 100, 30), 1)
  expect_identical(.muNatSign(-Inf, 0, -30), -1)
  expect_identical(.muNatSign(-100, -1, -30), -1)
  expect_equal(.muNatSign(-Inf, 100, 30), structure(1, forced = TRUE))
  expect_equal(.muNatSign(-100, Inf, -30), structure(-1, forced = TRUE))
  # finite bounds on both sides of 0, or a zero start, are refused
  expect_null(.muNatSign(-100, 100, 30))
  expect_null(.muNatSign(-1, 1, -0.5))
  expect_null(.muNatSign(-Inf, Inf, 0))
  expect_null(.muNatSign(0, Inf, 0))
  expect_null(.muNatSign(-Inf, 0, 0))
})

test_that("mu7: the bounds carry over to the log scale", {
  expect_equal(.muNatLogBounds(0, Inf, 1, TRUE), c(-Inf, Inf))
  expect_equal(.muNatLogBounds(2, 100, 1, TRUE), log(c(2, 100)))
  expect_equal(.muNatLogBounds(-100, 0, -1, TRUE), c(-Inf, log(100)))
  expect_equal(.muNatLogBounds(-100, -2, -1, TRUE), log(c(2, 100)))
  # an open bound with the sign forced by the start
  expect_equal(.muNatLogBounds(-Inf, 100, structure(1, forced = TRUE), TRUE), c(-Inf, log(100)))
  expect_equal(.muNatLogBounds(-100, Inf, structure(-1, forced = TRUE), TRUE), c(-Inf, log(100)))
  # a method that ignores bounds
  expect_equal(.muNatLogBounds(2, 100, 1, FALSE), c(-Inf, Inf))
})

test_that("mu7: the log transforms back-transform and carry the delta-method Jacobian", {
  .pos <- list(type = "log", lower = 0, upper = Inf)
  .neg <- list(type = "nlog", lower = -Inf, upper = 0)
  expect_equal(.boundedTransformBack(.pos, log(30)), 30)
  expect_equal(.boundedTransformBack(.neg, log(30)), -30)
  # d(exp(x))/dx = exp(x); d(-exp(x))/dx = -exp(x)
  expect_equal(.boundedTransformDeriv(.pos, 30), 30)
  expect_equal(.boundedTransformDeriv(.neg, -30), -30)
  # bounds are widened to hold the estimate
  expect_equal(.boundedTransformBounds(list(type = "log", lower = 40, upper = 100), 30), c(30, 100))
})

test_that("mu7: natural-scale typical values are mu-referenced, with notes from their bounds", {
  skip_on_cran()
  .cases <- list(
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- 30",
      line = "v <- exp(rxBoundedTr.tv + eta.v)",
      notes = c(.mu7Item("log(tv)"), "mu-referencing forces 'tv' to be positive")
    ),
    list(
      v = "v <- exp(eta.v) * tv",
      tv = "tv <- c(0, 30)",
      line = "v <- exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(tv)")
    ),
    list(
      v = "v <- (tv) * (exp(eta.v))",
      tv = "tv <- c(0, 30, 100)",
      line = "v <- exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(tv)"),
      bnd = c(-Inf, log(100))
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(-Inf, 30, 100)",
      line = "v <- exp(rxBoundedTr.tv + eta.v)",
      notes = c(.mu7Item("log(tv)"), "mu-referencing forces 'tv' to be positive"),
      bnd = c(-Inf, log(100))
    ),
    list(
      v = "v <- tv * exp(eta.v) * WT/70",
      tv = "tv <- c(0, 30)",
      line = "v <- exp(rxBoundedTr.tv + eta.v) * 0.0142857142857143 * WT",
      notes = .mu7Item("log(tv)")
    ),
    list(
      v = "v <- tv * exp(eta.v + b*WT)",
      tv = "tv <- c(0, 30)",
      line = "v <- exp(rxBoundedTr.tv + eta.v + WT * b)",
      notes = .mu7Item("log(tv)"),
      extra = "b <- 0.01"
    ),
    # negative typical values: -exp()
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(-Inf, -30, 0)",
      line = "v <- -exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(-tv)")
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- -30",
      line = "v <- -exp(rxBoundedTr.tv + eta.v)",
      notes = c(.mu7Item("log(-tv)"), "mu-referencing forces 'tv' to be negative")
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(-100, -30, -1)",
      line = "v <- -exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(-tv)"),
      bnd = c(0, log(100))
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(2, 30, 100)",
      line = "v <- exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(tv)"),
      bnd = log(c(2, 100))
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(-100, -30, 0)",
      line = "v <- -exp(rxBoundedTr.tv + eta.v)",
      notes = .mu7Item("log(-tv)"),
      bnd = c(-Inf, log(100))
    ),
    list(
      v = "v <- tv * exp(eta.v)",
      tv = "tv <- c(-100, -30, Inf)",
      line = "v <- -exp(rxBoundedTr.tv + eta.v)",
      notes = c(.mu7Item("log(-tv)"), "mu-referencing forces 'tv' to be negative"),
      bnd = c(-Inf, log(100))
    )
  )
  for (.c in .cases) {
    .r <- .mu7Run(.c$v, .c$tv, if (is.null(.c$extra)) character(0) else .c$extra)
    .lab <- paste(.c$v, .c$tv)
    expect_identical(.r$mu[["rxBoundedTr.tv"]], "eta.v", label = .lab)
    expect_identical(.r$lines[[3]], .c$line, label = .lab)
    expect_setequal(.r$notes, .c$notes)
    expect_true(.r$restored, label = .lab)
    .tr <- .r$ui$boundedTransforms[[1]]
    expect_identical(.tr$name, "tv", label = .lab)
    .w <- .r$ui$iniDf$name == "rxBoundedTr.tv"
    expect_equal(.boundedTransformBack(.tr, .r$ui$iniDf$est[.w]), .tr$initOrig, label = .lab)
    .bnd <- if (is.null(.c$bnd)) c(-Inf, Inf) else .c$bnd
    expect_equal(c(.r$ui$iniDf$lower[.w], .r$ui$iniDf$upper[.w]), .bnd, label = .lab)
  }
})

test_that("mu7: bounds a method does not enforce stay open, with a note", {
  skip_on_cran()
  .r <- .mu7Run(
    "v <- tv * exp(eta.v)",
    "tv <- c(2, 30, 100)",
    est = "mfocei",
    control = mfoceiControl(print = 0, outerOpt = "uobyqa")
  )
  expect_identical(.r$mu[["rxBoundedTr.tv"]], "eta.v")
  expect_setequal(.r$notes, c(.mu7Item("log(tv)"), "bounds of 'tv' not enforced when mu-referenced"))
  .w <- .r$ui$iniDf$name == "rxBoundedTr.tv"
  expect_equal(c(.r$ui$iniDf$lower[.w], .r$ui$iniDf$upper[.w]), c(-Inf, Inf))
  expect_true(.r$restored)
  # turning the transform off does not make the optimizer honor bounds
  .r <- .mu7Run(
    "v <- tv * exp(eta.v)",
    "tv <- c(2, 30, 100)",
    est = "mfocei",
    control = mfoceiControl(print = 0, outerOpt = "uobyqa", boundedTransform = FALSE)
  )
  expect_true("bounds of 'tv' not enforced when mu-referenced" %in% .r$notes)
})

test_that("mu7: the log bounds hold the typical value in saem and mfocei", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .ctl <- list(saem = saemControl(print = 0, nBurn = 50, nEm = 50), mfocei = mfoceiControl(print = 0))
  for (.est in names(.ctl)) {
    # theo_sd's V is near 32
    .fit <- suppressMessages(suppressWarnings(
      nlmixr2(.muRwModel(.mu7Lines("v <- tv * exp(eta.v)"), .mu7Ini("tv <- c(40, 50, 100)")), .d, .est, .ctl[[.est]])
    ))
    expect_equal(fixef(.fit)[["tv"]], 40, tolerance = 1e-4, label = .est)
    expect_false(any(grepl("not enforced", .fit$runInfo, fixed = TRUE)), label = .est)
    # saem's M-step holds the bound, so it is not reported as ignored
    expect_false(any(grepl("ignored in 'saem'", .fit$runInfo, fixed = TRUE)), label = .est)
    .fit <- suppressMessages(suppressWarnings(
      nlmixr2(
        .muRwModel(.mu7Lines("v <- -tv * exp(eta.v)"), .mu7Ini("tv <- c(-100, -50, -40)")),
        .d,
        .est,
        .ctl[[.est]]
      )
    ))
    expect_equal(fixef(.fit)[["tv"]], -40, tolerance = 1e-4, label = .est)
  }
})

test_that("mu7 combines with mu6 and mu5 on one line", {
  skip_on_cran()
  .r <- .mu7Run("v <- tv * exp(eta.v) * (WT/70)^b", "tv <- c(0, 30)", "b <- 0.5")
  expect_identical(.r$mu[["rxBoundedTr.tv"]], "eta.v")
  expect_true("b" %in% .r$cov)
  expect_setequal(.r$notes, c(.mu7Item("log(tv)"), paste0(.muLabel(6), " item: (WT/70)^b")))
  expect_true(.r$restored)
  .r <- .mu7Run("v <- tv * (WT/70)^b * exp(eta.v)", "tv <- c(0, 30)", "b <- 0.5")
  expect_true("b" %in% .r$cov)
  expect_true(.r$restored)
  .r <- .mu7Run("v <- tv * exp(eta.v) * (1 + s*SEX)", "tv <- c(0, 30)", "s <- 0.1")
  expect_identical(.r$mu[["rxBoundedTr.tv"]], "eta.v")
  expect_true("rxBoundedTr.s" %in% .r$cov)
  expect_identical(.r$lines[[3]], "v <- exp(rxBoundedTr.tv + eta.v + rxBoundedTr.s * SEX)")
  expect_true(.r$restored)
})

test_that("mu7: forms that are not exact or not mu-referenced are left alone", {
  skip_on_cran()
  .same <- function(v, tv = "tv <- 30", extra = character(0), ...) {
    .r <- .mu7Run(v, tv, extra, ...)
    expect_false(any(grepl(.muLabel(7), .r$notes, fixed = TRUE)), label = paste(v, tv))
    expect_false("rxBoundedTr.tv" %in% names(.r$mu), label = paste(v, tv))
    expect_true(.r$restored, label = paste(v, tv))
  }
  # finite bounds on both sides of 0
  .same("v <- tv * exp(eta.v)", "tv <- c(-100, 30, 100)")
  # used in another line
  .same("v <- tv * exp(eta.v) + 0 * tv")
  # an exp() that already holds a typical value
  .same("v <- tv * exp(tcl + eta.v)", "tv <- 30")
  # divided by the theta or the exp()
  .same("v <- exp(eta.v) / tv")
  .same("v <- tv / exp(eta.v)")
  # fixed
  .same("v <- tv * exp(eta.v)", "tv <- fix(30)")
  # a zero start has no sign and no log
  .same("v <- tv * exp(eta.v)", "tv <- 0")
  .same("v <- tv * exp(eta.v)", "tv <- c(-Inf, 0, Inf)")
  # non-mu method, muRefCovAlg = FALSE, fast = TRUE
  .same("v <- tv * exp(eta.v)", est = "focei", control = foceiControl(print = 0))
  .same("v <- tv * exp(eta.v)", control = saemControl(print = 0, muRefCovAlg = FALSE))
  .same("v <- tv * exp(eta.v)", est = "mfocei", control = mfoceiControl(print = 0, fast = TRUE))
})

test_that("mu7: positive and negative typical values fit with back-transformed SEs", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .fitPair <- function(lines, ini, muLines, muIni) {
    list(
      fit = suppressMessages(suppressWarnings(
        nlmixr2(.muRwModel(lines, ini), .d, "mfocei", mfoceiControl(print = 0))
      )),
      ref = suppressMessages(suppressWarnings(
        nlmixr2(.muRwModel(muLines, muIni), .d, "mfocei", mfoceiControl(print = 0))
      ))
    )
  }
  # positive: the reference is the same model written exp(tv + eta.v)
  .p <- .fitPair(
    .mu7Lines("v <- tv * exp(eta.v)"),
    .mu7Ini("tv <- c(0, 30)"),
    .mu7Lines("v <- exp(tv + eta.v)"),
    .mu7Ini("tv <- log(30)")
  )
  expect_identical(.p$fit$ui$lstExpr[[3]], str2lang("v <- tv * exp(eta.v)"))
  expect_true(any(grepl(.mu7Item("log(tv)"), .p$fit$runInfo, fixed = TRUE)))
  expect_equal(.p$fit$objf, .p$ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.p$fit)[["tv"]], exp(fixef(.p$ref)[["tv"]]), tolerance = 1e-6)
  # delta method: SE(tv) = SE(log tv) * tv (finite-difference covariances on two scales)
  expect_equal(
    .p$fit$parFixedDf["tv", "SE"],
    .p$ref$parFixedDf["tv", "SE"] * exp(fixef(.p$ref)[["tv"]]),
    tolerance = 0.05
  )
  expect_equal(.p$fit$iniDf$lower[.p$fit$iniDf$name == "tv"], 0)
  # negative: cl <- -ncl with ncl <- tn * exp(eta.cl)
  .negLines <- function(ncl) {
    c("ka <- exp(tka + eta.ka)", ncl, "cl <- -ncl", "v <- exp(tv + eta.v)", "linCmt() ~ add(add.sd)")
  }
  .negIni <- function(tn) {
    c("tka <- log(1.5)", tn, "tv <- log(30)", "eta.ka ~ 0.1", "eta.cl ~ 0.1", "eta.v ~ 0.1", "add.sd <- 0.7")
  }
  .n <- .fitPair(
    .negLines("ncl <- tn * exp(eta.cl)"),
    .negIni("tn <- c(-Inf, -2.7, 0)"),
    .negLines("ncl <- -exp(tn + eta.cl)"),
    .negIni("tn <- log(2.7)")
  )
  expect_identical(.n$fit$ui$lstExpr[[2]], str2lang("ncl <- tn * exp(eta.cl)"))
  expect_true(any(grepl(.mu7Item("log(-tn)"), .n$fit$runInfo, fixed = TRUE)))
  expect_equal(.n$fit$objf, .n$ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.n$fit)[["tn"]], -exp(fixef(.n$ref)[["tn"]]), tolerance = 1e-6)
  expect_equal(
    .n$fit$parFixedDf["tn", "SE"],
    .n$ref$parFixedDf["tn", "SE"] * exp(fixef(.n$ref)[["tn"]]),
    tolerance = 0.05
  )
  expect_equal(.n$fit$iniDf$upper[.n$fit$iniDf$name == "tn"], 0)
})

test_that("tables of a transformed fit report the model as written", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .d$SEX <- as.integer(.d$ID %% 2)
  .f <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- c(0, 30)
      s <- 0.2
      b <- 0.5
      fr <- c(0, 0.9, 1)
      eta.ka ~ 0.1
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka) * fr
      cl <- exp(tcl + eta.cl) * (1 + s * SEX)
      v <- tv * exp(eta.v) * (WT / 70)^b
      linCmt() ~ add(add.sd)
    })
  }
  for (.est in c("saem", "mfocei")) {
    .ctl <- if (.est == "saem") saemControl(print = 0, nBurn = 50, nEm = 50) else mfoceiControl(print = 0)
    .fit <- suppressMessages(suppressWarnings(nlmixr2(.f, .d, .est, .ctl)))
    .th <- fixef(.fit)
    .eta <- .fit$eta[match(.fit$ID, .fit$eta$ID), ]
    .sex <- .d$SEX[match(.fit$ID, .d$ID)]
    expect_equal(.fit$cl, exp(.th[["tcl"]] + .eta$eta.cl) * (1 + .th[["s"]] * .sex), tolerance = 1e-6, label = .est)
    .wt <- .d$WT[match(.fit$ID, .d$ID)]
    expect_equal(.fit$ka, exp(.th[["tka"]] + .eta$eta.ka) * .th[["fr"]], tolerance = 1e-6, label = .est)
    expect_equal(.fit$v, .th[["tv"]] * exp(.eta$eta.v) * (.wt / 70)^.th[["b"]], tolerance = 1e-6, label = .est)
  }
})

test_that("mu7 with IOV: linCmt() tables, and saem keeps its two-level IOV", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .d$OCC <- ifelse(.d$TIME < 5, 1L, 2L)
  .ini <- function(tv) {
    sprintf(
      "tka <- log(1.5); tcl <- log(2.7); %s; b <- 0.5; eta.ka ~ 0.1; eta.cl ~ 0.1; eta.v ~ 0.1; add.sd <- 0.7; iov.v ~ 0.05 | OCC",
      tv
    )
  }
  .mod <- function(tv, v) {
    eval(str2lang(sprintf(
      "function() {ini({%s}); model({ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); %s; linCmt() ~ add(add.sd)})}",
      .ini(tv),
      v
    )))
  }
  .nat <- .mod("tv <- 30", "v <- tv * exp(eta.v + iov.v) * (WT/70)^b")
  .mu <- .mod("tv <- log(30)", "v <- exp(tv + eta.v + iov.v + b * log(WT/70))")
  .wt <- function(fit) .d$WT[match(fit$ID, .d$ID)]
  for (.est in c("mfocei", "saem")) {
    .ctl <- if (.est == "saem") {
      saemControl(print = 0, nBurn = 50, nEm = 50, iovMethod = "twoLevel", seed = 42)
    } else {
      mfoceiControl(print = 0)
    }
    .a <- suppressMessages(suppressWarnings(nlmixr2(.nat, .d, .est, .ctl)))
    .b <- suppressMessages(suppressWarnings(nlmixr2(.mu, .d, .est, .ctl)))
    expect_false(any(grepl("iovMethod='theta'", .a$runInfo, fixed = TRUE)), label = .est)
    expect_true(.mu7Item("log(tv)") %in% .a$runInfo, label = .est)
    expect_equal(.a$objf, .b$objf, tolerance = 1e-6, label = .est)
    .th <- fixef(.a)
    .thB <- fixef(.b)
    expect_equal(.th[["tv"]], exp(.thB[["tv"]]), tolerance = 1e-6, label = .est)
    expect_equal(.th[["b"]], .thB[["b"]], tolerance = 1e-6, label = .est)
    expect_false(anyNA(.a$IPRED), label = .est)
    expect_equal(.a$IPRED, .b$IPRED, tolerance = 1e-6, label = .est)
    expect_equal(
      .a$v,
      .th[["tv"]] * exp(.a$eta.v + .a$iov.v) * (.wt(.a) / 70)^.th[["b"]],
      tolerance = 1e-6,
      label = .est
    )
  }
})

test_that("mu7 with IOV: saem collapsed IOV is judged on the rewritten model (#1818)", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .d$OCC <- ifelse(.d$TIME < 5, 1L, 2L)
  .mod <- function(tv, v) {
    eval(str2lang(sprintf(
      "function() {ini({tka <- log(1.5); tcl <- log(2.7); %s; eta.ka ~ 0.1; eta.cl ~ 0.1; eta.v ~ 0.1; add.sd <- 0.7; iov.v ~ 0.05 | OCC}); model({ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); %s; linCmt() ~ add(add.sd)})}",
      tv,
      v
    )))
  }
  .nat <- .mod("tv <- 30", "v <- tv * exp(eta.v + iov.v)")
  .mu <- .mod("tv <- log(30)", "v <- exp(tv + eta.v + iov.v)")
  .ctl <- saemControl(print = 0, nBurn = 50, nEm = 50, iovMethod = "collapsed", seed = 42)
  .a <- suppressMessages(suppressWarnings(nlmixr2(.nat, .d, "saem", .ctl)))
  .b <- suppressMessages(suppressWarnings(nlmixr2(.mu, .d, "saem", .ctl)))
  expect_false(any(grepl("iovMethod='theta'", .a$runInfo, fixed = TRUE)))
  expect_true(.mu7Item("log(tv)") %in% .a$runInfo)
  expect_false(any(grepl("log(rx.tv.", .a$runInfo, fixed = TRUE)))
  expect_equal(.a$objf, .b$objf, tolerance = 1e-6)
  expect_equal(fixef(.a)[["tv"]], exp(fixef(.b)[["tv"]]), tolerance = 1e-6)
  expect_equal(.a$omega, .b$omega, tolerance = 1e-6)
  expect_equal(.a$IPRED, .b$IPRED, tolerance = 1e-6)
  expect_equal(.a$iov, .b$iov, tolerance = 1e-6)
  # a declared positive bound is the user's, not forced by the rewrite
  .c <- suppressMessages(suppressWarnings(nlmixr2(
    .mod("tv <- c(0, 30)", "v <- tv * exp(eta.v + iov.v)"),
    .d,
    "saem",
    .ctl
  )))
  expect_false(any(grepl("forces 'tv'", .c$runInfo, fixed = TRUE)))
  expect_false(any(grepl("iovMethod='theta'", .c$runInfo, fixed = TRUE)))
  expect_equal(.c$objf, .b$objf, tolerance = 1e-6)
})

test_that("mu7 collapsed IOV declines a line the expansion cannot drop the occasion eta from (#1818)", {
  .d <- nlmixr2data::theo_sd
  .d$OCC <- ifelse(.d$TIME < 5, 1L, 2L)
  .ctl <- saemControl(iovMethod = "collapsed")
  .mod <- function(v, extra = "") {
    rxode2::rxUiDecompress(rxode2::rxode2(eval(str2lang(sprintf(
      "function() {ini({tka <- log(1.5); tcl <- log(2.7); tv <- 30; %seta.ka ~ 0.1; eta.cl ~ 0.1; eta.v ~ 0.1; add.sd <- 0.7; iov.v ~ 0.05 | OCC}); model({ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); %s; linCmt() ~ add(add.sd)})}",
      extra,
      v
    )))))
  }
  expect_null(.iovNativeDecline(.mod("v <- tv * exp(eta.v + iov.v)"), "saem", .d, .ctl))
  .why <- .iovNativeDecline(.mod("v <- tv * exp(eta.v) * exp(iov.v)"), "saem", .d, .ctl)
  expect_equal(.why, "collapsed IOV needs theta, eta and iov on one line")
  expect_lt(nchar(paste0(.why, "; used iovMethod='theta'")), 75L)
  # the occasion eta read through an intermediate is not on the eta's line
  .why <- .iovNativeDecline(.mod("f <- exp(iov.v); v <- tv * exp(eta.v) * f"), "saem", .d, .ctl)
  expect_equal(.why, "collapsed IOV needs theta, eta and iov on one line")
  # a mu6 covariate the rewrite adds on the same theta
  .why <- .iovNativeDecline(.mod("v <- tv * exp(eta.v + iov.v) * (WT/70)^wt", "wt <- 0.75; "), "saem", .d, .ctl)
  expect_equal(.why, "collapsed IOV cannot do a covariate on that theta")
})
