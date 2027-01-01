.etaBarShrinkTab <- function(etas) {
  .ret <- as.data.frame(lapply(etas, function(.x) {
    .t <- stats::t.test(.x)
    c(
      mean(.x),
      stats::var(.x),
      stats::sd(.x),
      0,
      0,
      0,
      0,
      unname(.t$statistic),
      .t$p.value
    )
  }))
  row.names(.ret) <- c(
    "mean",
    "var",
    "sd",
    "skewness",
    "kurtosis",
    "var shrinkage (%)",
    "sd shrinkage (%)",
    "t statistic",
    "p-value"
  )
  .ret
}

test_that("eta-bar matches t.test() and flags a shifted eta", {
  .z <- stats::qnorm(stats::ppoints(40))
  .etas <- list(eta.cl = .z, eta.v = .z + 0.5)
  .r <- .etaBarDf(list(eta = .etas), .etaBarShrinkTab(.etas))
  expect_identical(names(.r), c("eta", "mean", "se", "statistic", "p.value", "n"))
  expect_identical(.r$eta, c("eta.cl", "eta.v"))
  expect_identical(.r$n, c(40L, 40L))
  for (.i in 1:2) {
    .t <- stats::t.test(.etas[[.i]])
    expect_equal(.r$mean[.i], unname(.t$estimate))
    expect_equal(.r$se[.i], .t$stderr)
    expect_equal(.r$statistic[.i], unname(.t$statistic))
    expect_equal(.r$p.value[.i], .t$p.value)
  }
  expect_gt(.r$p.value[1], 0.5)
  expect_lt(.r$p.value[2], 0.05)
  expect_true(.etaBarSignificant(.r))
  expect_false(.etaBarSignificant(.r[1, ]))
  expect_false(.etaBarSignificant(NULL))
})

test_that("zero-mean etas are flagged at about the nominal rate", {
  .flag <- withr::with_seed(
    1733,
    vapply(
      1:400,
      function(.i) {
        .etas <- list(eta.cl = stats::rnorm(30))
        .etaBarSignificant(.etaBarDf(list(eta = .etas), .etaBarShrinkTab(.etas)))
      },
      logical(1)
    )
  )
  expect_lt(abs(mean(.flag) - 0.05), 0.04)
})

test_that("fixed and uninformative etas are left out", {
  .z <- stats::qnorm(stats::ppoints(20))
  .etas <- list(eta.ka = .z, eta.cl = .z, eta.v = rep(0, 20))
  .s <- .etaBarShrinkTab(.etas[1:2])
  .s$eta.v <- c(0, 0, 0, NA, NA, 100, 100, NaN, NaN)
  .r <- .etaBarDf(list(eta = .etas), .s, skip = c("eta.ka", "eta.q"))
  expect_identical(.r$eta, "eta.cl")
  expect_null(.etaBarDf(list(eta = .etas["eta.v"]), .s))
  expect_null(.etaBarDf(list(eta = list()), NULL))
})

test_that("eta-bar statistics are read from IOV shrinkage tables", {
  .z <- stats::qnorm(stats::ppoints(20))
  .s <- list(id = .etaBarShrinkTab(list(eta.v = .z)), occ = .etaBarShrinkTab(list(iov.cl = .z + 1)))
  .r <- .etaBarDf(list(eta = list(eta.v = .z, iov.cl = .z + 1)), .s)
  expect_identical(.r$eta, c("eta.v", "iov.cl"))
  expect_equal(.r$p.value, c(.s$id["p-value", "eta.v"], .s$occ["p-value", "iov.cl"]))
})

test_that("a component-owned mixture eta counts only its component's subjects", {
  .ui <- rxode2::rxode2(function() {
    ini({
      tcl1 <- 0
      tcl2 <- 2
      p1 <- 0.5
      tv <- 3
      eta.cl1 ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.1
    })
    model({
      cl <- mix(exp(tcl1 + eta.cl1), p1, exp(tcl2))
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  })
  .own <- c(0.4, 0.9, 1.1)
  .v <- stats::qnorm(stats::ppoints(12))
  .ranef <- data.frame(ID = 1:12, eta.cl1 = c(.own, rep(0, 9)), eta.v = .v, mixnum = rep(1:2, c(3, 9)))
  .values <- .etaNormalityValues(list(ui = .ui, ranef = .ranef))
  .r <- .etaBarDf(.values, .etaBarShrinkTab(list(eta.cl1 = .own, eta.v = .v)))
  expect_identical(.r$n, c(3L, 12L))
  .t <- stats::t.test(.own)
  expect_equal(.r$se[1], .t$stderr)
  expect_equal(.r$p.value[1], .t$p.value)
})

nmTest({
  test_that("$etaBar on a fit matches t.test() on $eta", {
    .fit <- one.compartment.fit.focei
    .r <- .fit$etaBar
    expect_identical(.r$eta, c("eta.ka", "eta.cl", "eta.v"))
    for (.i in seq_along(.r$eta)) {
      .t <- stats::t.test(.fit$eta[[.r$eta[.i]]])
      expect_equal(.r$mean[.i], unname(.t$estimate))
      expect_equal(.r$se[.i], .t$stderr)
      expect_equal(.r$statistic[.i], unname(.t$statistic))
      expect_equal(.r$p.value[.i], .t$p.value)
    }
    expect_identical(.fit$etaBarSignificant, any(.r$p.value < 0.05))
    expect_true(all(c("etaBar", "etaBarSignificant") %in% names(.nmObjGetSupportedDollars())))
  })

  test_that("$etaBar leaves out fixed and zero-omega etas", {
    .mod <- suppressMessages(rxode2::ini(one.compartment, eta.ka ~ fix(0.6)))
    .fit <- suppressWarnings(.nlmixr(.mod, nlmixr2data::theo_sd, est = "focei", control = foceiControlFast))
    expect_identical(.fit$etaBar$eta, c("eta.cl", "eta.v"))
    .mod <- suppressMessages(rxode2::ini(one.compartment, eta.ka ~ 0))
    .fit <- suppressWarnings(.nlmixr(.mod, nlmixr2data::theo_sd, est = "focei", control = foceiControlFast))
    expect_setequal(.fit$etaBar$eta, c("eta.cl", "eta.v"))
    expect_true(is.logical(.fit$etaBarSignificant))
  })

  test_that("$etaBar pools occasion etas", {
    .fit <- .iovFit("focei")
    .r <- .fit$etaBar
    expect_identical(.r$eta, c("eta.v", "iov.cl"))
    expect_identical(.r$n, c(12L, 24L))
    # the pooled occasion sd averages the within-occasion variances
    .s <- .fit$shrink$occ
    expect_equal(.r$p.value[2], .s["p-value", "iov.cl"])
    expect_equal(.r$statistic[2], .s["t statistic", "iov.cl"])
    expect_equal(.r$mean / .r$se, .r$statistic)
  })
})

test_that("significant etas are noted on one runInfo line", {
  .eb <- data.frame(eta = c("eta.cl", "eta.v"), p.value = c(0.5, 0.01))
  expect_warning(.etaBarWarn(list(etaBar = .eb)), "^eta mean differs from 0 \\(p<0\\.05\\): eta.v$")
  .eb$p.value[2] <- 0.2
  expect_no_warning(.etaBarWarn(list(etaBar = .eb)))
  expect_no_warning(.etaBarWarn(list(etaBar = NULL)))
  expect_identical(.etaBarSigEtas(data.frame(eta = "eta.cl", p.value = NA_real_)), character(0))
})

nmTest({
  test_that("a fit with a shifted eta notes it in $runInfo", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 2.5
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    .f <- suppressMessages(nlmixr2(
      one.cmt,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
    ))
    expect_true(.f$etaBarSignificant)
    .msg <- grep("^eta mean differs from 0", .f$runInfo, value = TRUE)
    expect_identical(.msg, .runInfoNameMsg("eta mean differs from 0 (p<0.05): ", .etaBarSigEtas(.f$etaBar)))
  })
})

nmTest({
  test_that("$etaBar and the IOV $shrink count only the occasions a subject has (#2570)", {
    d <- nlmixr2data::theo_md
    d$occ <- ifelse(d$TIME < 144, 1, 2)
    d <- d[!(as.integer(as.character(d$ID)) <= 8 & d$occ == 2), ]
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        iov.cl ~ 0.1 | occ
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    fit <- .nlmixr(one, d, "focei", foceiControl(print = 0, maxOuterIterations = 0, covMethod = ""))
    .iov <- fit$iov$occ
    .has <- paste(.iov$ID, .iov$occ) %in% paste(d$ID, d$occ)
    .x <- .iov$iov.cl[.has]
    expect_length(.x, 16L)
    .bar <- fit$etaBar[fit$etaBar$eta == "iov.cl", ]
    expect_equal(.bar$n, 16L)
    expect_equal(.bar$mean, mean(.x))
    .occ <- fit$shrink$occ
    expect_equal(.occ["mean", "rx.iov.cl.2"], mean(.iov$iov.cl[.has & .iov$occ == 2]))
    expect_equal(.occ["mean", "iov.cl"], mean(.x))
    expect_equal(fit$etaNormality$n[fit$etaNormality$eta == "iov.cl"], 16L)
    # saem's default (compressed) fit
    fit <- .nlmixr(one, d, "saem", saemControl(print = 0, nBurn = 5, nEm = 5, calcTables = FALSE))
    .iov <- fit$iov$occ
    .has <- paste(.iov$ID, .iov$occ) %in% paste(d$ID, d$occ)
    .bar <- fit$etaBar[fit$etaBar$eta == "iov.cl", ]
    expect_equal(.bar$n, 16L)
    expect_equal(.bar$mean, mean(.iov$iov.cl[.has]))
  })
})

test_that("an occasion one subject has does not spoil the pooled shrinkage (#2570)", {
  # the table's other five rows are recomputed, not averaged
  .rows <- c("mean", "var", "sd", "skewness", "kurtosis", paste0("r", 6:10))
  .two <- data.frame(
    a = c(0.1, 0.04, 0.2, 0.5, -0.3, rep(0, 5)),
    b = c(0.3, NaN, NaN, NaN, NaN, rep(0, 5)),
    row.names = .rows
  )
  .p <- .iovShrinkPool(.two, c(12, 1), 0.09)[[1]]
  expect_equal(.p[1], (12 * 0.1 + 0.3) / 13)
  expect_equal(.p[2:5], c(0.04, 0.2, 0.5, -0.3))
  expect_equal(.iovShrinkPool(.two, c(12, 12), 0.09)[[1]][4:5], c(0.5, -0.3))
  # equal occasions: the plain average
  .two$b <- .two$a + 0.1
  expect_equal(.iovShrinkPool(.two, c(12, 12), 0.09)[[1]][c(1, 2, 4, 5)], .two$a[c(1, 2, 4, 5)] + 0.05)
})

test_that("an occasion is matched by its value, not its integer part (#2570)", {
  .d <- data.frame(id = c(1, 1, 2), occ = c(1, 2, 1.5))
  expect_identical(.iovPresentRows(.d, c(1, 1, 2, 2), c(1, 2, 1, 1.5), "occ"), c(TRUE, TRUE, FALSE, TRUE))
  # labels as the model's columns spell them
  .d$occ <- c(1e5, 2, 2)
  expect_identical(.iovPresentRows(.d, c(1, 2), c("1e+05", "1e+05"), "occ"), c(TRUE, FALSE))
})
