nmTest({
  # non-positive observed DV on a log/Box-Cox endpoint warns before fitting (#1510)
  .mk <- function(err, lam = "lam <- 0.5") {
    rxode2::rxode2(eval(parse(text = paste0(
      "function() {ini({tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7;",
      lam,
      "}); model({ka <- exp(tka); cl <- exp(tcl); v <- exp(tv);",
      "d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center;",
      "cp <- center / v;",
      err,
      "})}"
    ))))
  }
  .lnorm <- .mk("cp ~ lnorm(add.sd)", "")
  .boxCox <- .mk("cp ~ add(add.sd) + boxCox(lam)")
  .boxCox1 <- .mk("cp ~ add(add.sd) + boxCox(1)", "")
  .yj <- .mk("cp ~ add(add.sd) + yeoJohnson(lam)")

  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 2, ]
  .dat$DV[.dat$EVID == 0 & .dat$DV <= 0] <- 0.01
  .obs <- which(.dat$EVID == 0)
  .dat0 <- .dat
  .dat0$DV[.obs[2:4]] <- c(0, -1, NA)

  .run <- function(ui, data, est = "focei") {
    .preProcessDvDomainWarn(ui, est, data, NULL)
  }

  test_that("lnorm/boxCox endpoints warn with the count of DV <= 0", {
    expect_warning(.run(.lnorm, .dat0), "^2 DV <= 0 on lnorm endpoint 'cp'$")
    expect_warning(.run(.boxCox, .dat0), "^2 DV <= 0 on boxCox endpoint 'cp'$")
    expect_lt(nchar("100000 DV <= 0 on boxCox endpoint 'a_long_endpoint_name'"), 75)
  })

  test_that("all-positive DV, simulation and exempt transforms are silent", {
    expect_no_warning(.run(.lnorm, .dat))
    expect_no_warning(.run(.lnorm, .dat0, "rxSolve"))
    expect_no_warning(.run(.yj, .dat0))
    expect_no_warning(.run(.boxCox1, .dat0))
  })

  test_that("censored, MDV = 1 and dose rows are not counted", {
    .d <- .dat0
    .d$CENS <- 0L
    .d$CENS[.obs[2:3]] <- 1L
    expect_no_warning(.run(.lnorm, .d))
    .d <- .dat
    .d$DV[.d$EVID != 0] <- 0
    expect_no_warning(.run(.lnorm, .d))
    .d <- .dat0
    .d$MDV <- 0L
    .d$MDV[.obs[2:3]] <- 1L
    expect_no_warning(.run(.lnorm, .d))
    # a missing EVID with no dose is an observation
    .d <- .dat0
    .d$EVID[.obs[2]] <- NA
    expect_warning(.run(.lnorm, .d), "^2 DV <= 0")
  })

  test_that("multiple endpoints are matched by CMT or DVID", {
    .two <- rxode2::rxode2(function() {
      ini({
        tv <- 1
        a1 <- 0.7
        a2 <- 0.7
      })
      model({
        e1 <- tv
        e1 ~ add(a1)
        e2 <- tv
        e2 ~ lnorm(a2)
      })
    })
    .d <- data.frame(ID = 1, TIME = 1:4, DV = c(-1, 0, 2, -3), CMT = c("e1", "e1", "e2", "e2"))
    expect_warning(.run(.two, .d), "^1 DV <= 0 on lnorm endpoint 'e2'$")
    .d$CMT <- NULL
    .d$DVID <- c(1, 1, 2, 2)
    expect_warning(.run(.two, .d), "^1 DV <= 0 on lnorm endpoint 'e2'$")
    # a usable DVID wins over CMT, as in etTrans()
    .d$CMT <- 2
    expect_warning(.run(.two, .d), "^1 DV <= 0 on lnorm endpoint 'e2'$")
    # DVID beyond the endpoint count is rank-converted, as in etTrans()
    .d$CMT <- NULL
    .d$DVID <- c(10, 10, 20, 20)
    expect_warning(.run(.two, .d), "^1 DV <= 0 on lnorm endpoint 'e2'$")
    # an out-of-range DVID falls back to CMT
    .d$DVID <- c(1, 1, 2, 3)
    .d$CMT <- c("e1", "e1", "e2", "e2")
    expect_warning(.run(.two, .d), "^1 DV <= 0 on lnorm endpoint 'e2'$")
    .d$CMT <- NULL
    .d$DVID <- NULL
    expect_no_warning(.run(.two, .d))
  })

  test_that("the warning reaches the fit's runInfo", {
    skip_on_cran()
    fit <- suppressMessages(suppressWarnings(
      nlmixr2(.lnorm, .dat0, est = "focei", control = list(print = 0))
    ))
    expect_true(any(grepl("2 DV <= 0 on lnorm endpoint 'cp'", fit$runInfo, fixed = TRUE)))
  })

  # a clamped DV under a dnorm/t/cauchy likelihood lowers the objective, and the
  # fast and non-fast FOCEi routes clamped it differently (#1636)
  .lnormT <- .mk("cp ~ lnorm(add.sd) + dt(5)", "")
  test_that("lnorm/boxCox with a non-normal likelihood stops on DV <= 0", {
    .msg <- "^2 DV <= 0 on lnorm endpoint 'cp' with a t likelihood; drop or censor them$"
    expect_error(.run(.lnormT, .dat0), .msg)
    expect_error(.run(.mk("cp ~ lnorm(add.sd) + dcauchy()", ""), .dat0), "with a cauchy likelihood")
    expect_error(.run(.mk("cp ~ lnorm(add.sd) + dnorm()", ""), .dat0), "with a dnorm likelihood")
    expect_error(.run(.mk("cp ~ add(add.sd) + boxCox(lam) + dt(5)"), .dat0), "on boxCox endpoint")
    expect_no_error(.run(.lnormT, .dat))
    expect_no_error(.run(.lnormT, .dat0, "rxSolve"))
    expect_no_error(.run(.mk("cp ~ add(add.sd) + boxCox(1) + dt(5)", ""), .dat0))
    .d <- .dat0
    .d$CENS <- 0L
    .d$CENS[.obs[2:3]] <- 1L
    expect_no_error(.run(.lnormT, .d))
  })

  test_that("fast = TRUE and fast = FALSE stop the same way on DV <= 0 (#1636)", {
    skip_on_cran()
    for (.fast in c(FALSE, TRUE)) {
      expect_error(
        suppressMessages(nlmixr2(
          .lnormT,
          .dat0,
          est = "focei",
          control = foceiControl(print = 0L, fast = .fast, maxOuterIterations = 0L, covMethod = "", calcTables = FALSE)
        )),
        "2 DV <= 0 on lnorm endpoint 'cp' with a t likelihood",
        info = paste("fast =", .fast)
      )
    }
  })
  # observed DV outside a logit/probit endpoint's (trLow, trHi) is NaN (#1674)
  .mkB <- function(err) {
    rxode2::rxode2(eval(parse(text = paste0(
      "function() {ini({tp <- 0; add.sd <- 0.1;",
      if (grepl("lam", err)) "lam <- 0.5",
      "});",
      "model({p <- expit(tp);",
      err,
      "})}"
    ))))
  }
  .dB <- data.frame(ID = 1, TIME = 1:6, DV = c(0.2, 0, 1, 1.5, 0.5, 0.9))

  test_that("logit/probit endpoints warn with the count of DV outside bounds", {
    .msg <- "^3 DV outside \\(0, 1\\) on logit endpoint 'p'$"
    expect_warning(.run(.mkB("p ~ logitNorm(add.sd, 0, 1)"), .dB), .msg)
    .comb <- c(
      "logit + yeoJohnson" = "logitNorm(NA, 0.1, 1) + yeoJohnson(lam)",
      "logit + boxCox" = "logitNorm(NA, 0.1, 1) + boxCox(lam)",
      "probit + yeoJohnson" = "probitNorm(NA, 0.1, 1) + yeoJohnson(lam)",
      "probit + boxCox" = "probitNorm(NA, 0.1, 1) + boxCox(lam)"
    )
    # in-bounds DV above the midpoint, so boxCox adds no warning of its own
    .dHi <- .dB
    .dHi$DV <- c(0.8, 0, 1, 1.5, 0.95, 0.9)
    for (.tr in names(.comb)) {
      expect_warning(
        .run(.mkB(paste0("p ~ add(add.sd) + ", .comb[[.tr]])), .dHi),
        paste0("^3 DV outside \\(0.1, 1\\) on ", gsub("+", "\\+", .tr, fixed = TRUE), " endpoint 'p'$"),
        info = .tr
      )
    }
    expect_lt(nchar("100000 DV outside (0.001, 1000) on probit + yeoJohnson endpoint 'a_name'"), 75)
  })

  # boxCox() on a logit/probit value <= 0, i.e. DV at or below the midpoint (#2038)
  test_that("logit/probit + boxCox warn on DV at or below the midpoint", {
    .d <- .dB
    .d$DV <- c(0.2, 0.55, 0.56, 0.9, 0.1, 0.3)
    for (.tr in c("logit", "probit")) {
      .ui <- .mkB(paste0("p ~ add(add.sd) + ", .tr, "Norm(NA, 0.1, 1) + boxCox(lam)"))
      .msg <- paste0("^3 DV <= 0.55 \\(", .tr, " <= 0\\) on ", .tr, " \\+ boxCox endpoint 'p'$")
      # the DV on the lower bound is only reported as out of bounds
      expect_warning(
        expect_warning(.run(.ui, .d), .msg, info = .tr),
        "^1 DV outside \\(0.1, 1\\)",
        info = .tr
      )
      expect_no_warning(.run(.ui, .d, "rxSolve"))
    }
    expect_lt(nchar("100000 DV <= 500.0005 (probit <= 0) on probit + boxCox endpoint 'a_name'"), 75)
  })

  test_that("logit/probit + boxCox above the midpoint, yeoJohnson or lambda 1 are silent", {
    .d <- .dB
    .d$DV <- c(0.2, 0.55, 0.3, 0.9, 0.4, 0.3)
    .d2 <- .d
    .d2$DV <- c(0.56, 0.6, 0.9, 0.99, 0.7, 0.8)
    expect_no_warning(.run(.mkB("p ~ add(add.sd) + logitNorm(NA, 0.1, 1) + boxCox(lam)"), .d2))
    expect_no_warning(.run(.mkB("p ~ add(add.sd) + probitNorm(NA, 0.1, 1) + yeoJohnson(lam)"), .d))
    expect_no_warning(.run(.mkB("p ~ add(add.sd) + logitNorm(NA, 0.1, 1) + yeoJohnson(lam)"), .d))
    .fix1 <- rxode2::rxode2(function() {
      ini({
        tp <- 0
        add.sd <- 0.1
        lam <- fix(1)
      })
      model({
        p <- expit(tp)
        p ~ add(add.sd) + logitNorm(NA, 0.1, 1) + boxCox(lam)
      })
    })
    expect_no_warning(.run(.fix1, .d))
  })

  test_that("censored rows are not counted by the logit + boxCox check", {
    .d <- .dB
    .d$DV <- c(0.2, 0.3, 0.9, 0.9, 0.9, 0.9)
    .d$CENS <- c(1, -1, 0, 0, 0, 0)
    .ui <- .mkB("p ~ add(add.sd) + logitNorm(NA, 0.1, 1) + boxCox(lam)")
    expect_no_warning(.run(.ui, .d))
    .d$CENS[2] <- 0
    expect_warning(.run(.ui, .d), "^1 DV <= 0.55 \\(logit <= 0\\)")
  })

  test_that("logit/probit DV inside the bounds are silent", {
    .d <- .dB
    .d$DV <- c(0.2, 0.01, 0.99, 0.5, 0.5, 0.9)
    expect_no_warning(.run(.mkB("p ~ logitNorm(add.sd, 0, 1)"), .d))
    expect_no_warning(.run(.mkB("p ~ logitNorm(add.sd, 0, 1)"), .dB, "rxSolve"))
  })

  test_that("probitNorm() uses its own bounds", {
    .ui <- .mkB("p ~ probitNorm(add.sd, -1, 3)")
    expect_no_warning(.run(.ui, .dB))
    .d <- .dB
    .d$DV <- c(-1, 3, 2.9, -0.9, 4, 0.5)
    expect_warning(.run(.ui, .d), "^3 DV outside \\(-1, 3\\) on probit endpoint 'p'$")
  })

  test_that("censored logit/probit rows are not counted", {
    .d <- .dB
    .d$CENS <- c(0, 1, -1, 1, 0, 0)
    expect_no_warning(.run(.mkB("p ~ logitNorm(add.sd, 0, 1)"), .d))
    .d$CENS[4] <- 0
    expect_warning(.run(.mkB("p ~ logitNorm(add.sd, 0, 1)"), .d), "^1 DV outside")
  })

  test_that("a logit endpoint among several is matched by CMT or DVID", {
    .two <- rxode2::rxode2(function() {
      ini({
        tv <- 0
        a1 <- 0.7
        a2 <- 0.7
      })
      model({
        e1 <- tv
        e1 ~ add(a1)
        e2 <- expit(tv)
        e2 ~ logitNorm(a2, 0, 1)
      })
    })
    .d <- data.frame(ID = 1, TIME = 1:4, DV = c(-1, 2, 0.5, 1), CMT = c("e1", "e1", "e2", "e2"))
    expect_warning(.run(.two, .d), "^1 DV outside \\(0, 1\\) on logit endpoint 'e2'$")
    .d$CMT <- NULL
    .d$DVID <- c(1, 1, 2, 2)
    expect_warning(.run(.two, .d), "^1 DV outside \\(0, 1\\) on logit endpoint 'e2'$")
  })
})
