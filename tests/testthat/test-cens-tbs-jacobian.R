# A censored (M3/M4) row is a probability, the same on the DV's scale and on a
# transformed one, so it takes no log-Jacobian of the DV transform (#2577).
nmTest({
  .cjData <- function(type = "M3") {
    .t <- c(0.5, 1, 2, 4, 8)
    .d <- rxode2::rxWithSeed(
      2,
      {
        do.call(
          rbind,
          lapply(1:12, function(i) {
            data.frame(
              ID = i,
              TIME = .t,
              EVID = 0,
              DV = 10 * exp(0.3 * rxode2::rxnorm(n = 1) - 0.25 * .t + 0.2 * rxode2::rxnorm(n = 5))
            )
          })
        )
      }
    )
    if (type == "M2") {
      .d <- .d[.d$DV > 2, ]
      .d$CENS <- 0
      .d$LIMIT <- 2
      return(.d)
    }
    if (type == "right") {
      .d$CENS <- ifelse(.d$DV > 8, -1, 0)
      .d$DV <- pmin(.d$DV, 8)
      return(.d)
    }
    .d$CENS <- ifelse(.d$DV < 2, 1, 0)
    .d$DV <- pmax(.d$DV, 2)
    if (type == "M4") {
      .d$LIMIT <- ifelse(.d$CENS == 1, 0.5, NA_real_)
    }
    .d
  }
  .cjLog <- function(d) {
    d$DV <- log(d$DV)
    if (!is.null(d$LIMIT)) {
      d$LIMIT <- log(d$LIMIT)
    }
    d
  }
  .cjLnorm <- function() {
    ini({
      ta <- log(10)
      s <- 0.2
      eta.a ~ 0.09
    })
    model({
      f <- exp(ta + eta.a) * exp(-0.25 * time)
      f ~ lnorm(s)
    })
  }
  .cjLnormLl <- function() {
    ini({
      ta <- log(10)
      s <- 0.2
      eta.a ~ 0.09
    })
    model({
      f <- exp(ta + eta.a) * exp(-0.25 * time)
      f ~ lnorm(s) + dnorm()
    })
  }
  .cjAdd <- function() {
    ini({
      ta <- log(10)
      s <- 0.2
      eta.a ~ 0.09
    })
    model({
      f <- ta + eta.a - 0.25 * time
      f ~ add(s)
    })
  }
  .cjAddLl <- function() {
    ini({
      ta <- log(10)
      s <- 0.2
      eta.a ~ 0.09
    })
    model({
      f <- ta + eta.a - 0.25 * time
      f ~ add(s) + dnorm()
    })
  }
  .cjCtl <- list(maxOuterIterations = 0L, covMethod = "", print = 0L, calcTables = FALSE)

  test_that("lnorm() and a log-transformed DV differ by the uncensored rows' Jacobian only (#2577)", {
    for (.type in c("M3", "right", "M4", "M2")) {
      .d <- .cjData(.type)
      .u <- .d$CENS == 0
      expect_equal(all(.u), .type == "M2")
      .jac <- 2 * sum(log(.d$DV[.u]))
      .lnorm <- .nlmixr(.cjLnorm, .d, "focei", control = .cjCtl)
      .add <- .nlmixr(.cjAdd, .cjLog(.d), "focei", control = .cjCtl)
      expect_equal(.lnorm$objf - .add$objf, .jac, tolerance = 1e-6, info = .type)
      .lnorm <- .nlmixr(.cjLnormLl, .d, "laplace", control = .cjCtl)
      .add <- .nlmixr(.cjAddLl, .cjLog(.d), "laplace", control = .cjCtl)
      expect_equal(.lnorm$objf - .add$objf, .jac, tolerance = 1e-6, info = paste(.type, "log-density"))
    }
  })

  test_that("a nonparametric fit leaves the Jacobian of censored rows out (#2577)", {
    .d <- .cjData()
    .ctl <- npagControl(print = 0L, calcTables = FALSE)
    .lnorm <- .nlmixr(.cjLnorm, .d, "npag", control = .ctl)
    .add <- .nlmixr(.cjAdd, .cjLog(.d), "npag", control = .ctl)
    expect_equal(.lnorm$objf - .add$objf, 2 * sum(log(.d$DV[.d$CENS == 0])), tolerance = 1e-6)
  })

  test_that("an estimated boxCox() lambda is the censored likelihood's (#2577)", {
    .lloq <- 3
    .y <- rxode2::rxWithSeed(1, exp(log(5) + 0.4 * rxode2::rxnorm(n = 60)))
    .cens <- .y < .lloq
    expect_true(any(.cens))
    .d <- data.frame(
      ID = rep(1:6, each = 10),
      TIME = rep(1:10, 6),
      DV = pmax(.y, .lloq),
      EVID = 0,
      CENS = as.integer(.cens)
    )
    .mod <- function() {
      ini({
        a <- 0.5
        tf <- fix(5)
        lam <- c(-3, 0.5, 3)
      })
      model({
        f0 <- tf
        f0 ~ add(a) + boxCox(lam)
      })
    }
    .bc <- function(y, lam) (y^lam - 1) / lam
    .m2ll <- function(p) {
      .u <- .d$DV[!.cens]
      -2 *
        (sum(dnorm(.bc(.u, p[2]), .bc(5, p[2]), exp(p[1]), log = TRUE)) +
          (p[2] - 1) * sum(log(.u)) +
          sum(.cens) * pnorm(.bc(.lloq, p[2]), .bc(5, p[2]), exp(p[1]), log.p = TRUE))
    }
    .ref <- optim(c(log(0.5), 0.5), .m2ll, control = list(reltol = 1e-12))
    .f <- .nlmixr(.mod, .d, "focei", control = foceiControl(print = 0L, covMethod = "", calcTables = FALSE))
    expect_equal(.f$theta[["lam"]], .ref$par[2], tolerance = 0.02)
    expect_equal(-2 * as.numeric(logLik(.f)), .ref$value, tolerance = 1e-5)
  })

  test_that("the analytic lambda gradient matches the objective with censored rows (#2577)", {
    .mod <- function() {
      ini({
        ta <- log(10)
        s <- 0.4
        lam <- c(-2, 0.4, 2)
        eta.a ~ 0.09
      })
      model({
        f <- exp(ta + eta.a) * exp(-0.25 * time)
        f ~ add(s) + boxCox(lam)
      })
    }
    .d <- .cjData()
    .ctl <- function(fast) {
      foceiControl(
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        covMethod = "",
        print = 0L,
        calcTables = FALSE,
        fast = fast
      )
    }
    .fit <- .nlmixr(.mod, .d, "focei", control = .ctl(TRUE))
    .g <- .foceiObjGradRefit(.fit, .uiPinTheta(.fit$ui, .fit))
    expect_gt(.g$nAnalyticGradDirect, 0L)
    .ofv <- function(lam) {
      .ui <- suppressMessages(rxode2::ini(.fit$finalUi, lam = lam))
      .nlmixr(.ui, .d, "focei", control = .ctl(FALSE))$objf
    }
    .fd <- (.ofv(0.4 + 1e-4) - .ofv(0.4 - 1e-4)) / 2e-4
    expect_equal(.g$gradient[["lam"]], .fd, tolerance = 1e-3)
  })
})
