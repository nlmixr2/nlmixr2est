nmTest({
  # FOCEi's rule for a residual variance (<= 0 is 1, a tiny one the floor) in the
  # C++ helpers outside the main likelihood (#1794)

  # f = tint at TIME = 0, so a prop() error has variance (prop.sd * tint)^2 there
  # while d(f)/d(tint) = 1
  .ruleMod <- function() {
    ini({
      tint <- 0.5
      tsl <- 1
      prop.sd <- 0.1
      eta.sl ~ 0.1
    })
    model({
      cp <- tint + tsl * exp(eta.sl) * time
      cp ~ prop(prop.sd)
    })
  }
  .ruleDat <- function(cens0 = 0) {
    data.frame(
      ID = rep(1:2, each = 3),
      TIME = rep(c(0, 1, 2), 2),
      DV = c(0.7, 1.1, 1.9, 0.4, 0.8, 2.3),
      CENS = rep(c(cens0, 0, 0), 2),
      EVID = 0
    )
  }
  .ruleGrad <- function(tint, cens0 = 0, propZero = "focei", combSens = FALSE) {
    .d <- .ruleDat(cens0)
    .h <- suppressWarnings(suppressMessages(foceiLikLoad(
      .ruleMod,
      .d,
      "focei",
      scale = "natural",
      thetaSens = !combSens,
      combSens = combSens,
      propZero = propZero
    )))
    on.exit(foceiLikUnload(), add = TRUE)
    .p <- .h$initPar
    .p[match("tint", .h$thetaNames)] <- tint
    .eta <- matrix(0, 2, 1)
    .ll <- foceiLikRun(.p, .eta, type = "cond", cores = 1L)
    .g <- foceiLikCondThetaGrad_(.eta, 1L)
    list(
      ll = unname(.ll),
      grad = .g[[which(vapply(.g, is.matrix, logical(1)))[1]]],
      names = .h$thetaNames
    )
  }
  # conditional log-density and its d/d(tint, prop.sd) under the rule
  .ruleRef <- function(tint, cens0 = 0, skipZero = FALSE) {
    .d <- .ruleDat(cens0)
    .f <- tint + .d$TIME
    .v <- (0.1 * .f)^2
    .flat <- .v < .foceiRFloor
    .r <- ifelse(.v <= 0, 1, pmax(.v, .foceiRFloor))
    .e <- .d$DV - .f
    .z <- .e / sqrt(.r)
    .ll <- ifelse(
      .d$CENS == 1,
      pnorm(.z, log.p = TRUE),
      -0.5 * .z^2 - 0.5 * log(.r)
    )
    .mill <- exp(dnorm(.z, log = TRUE) - pnorm(.z, log.p = TRUE))
    .dF <- ifelse(.d$CENS == 1, -.mill / sqrt(.r), .e / .r)
    .dV <- ifelse(
      .d$CENS == 1,
      -0.5 * .mill * .z / .r,
      0.5 * (.e^2 / .r^2 - 1 / .r)
    )
    .dV[.flat] <- 0
    .gInt <- .dF + .dV * 2 * 0.01 * .f
    .gSd <- .dV * 2 * 0.1 * .f^2
    if (skipZero) {
      .gInt[.v <= 0] <- 0
    }
    list(
      ll = as.numeric(tapply(.ll, .d$ID, sum)),
      tint = as.numeric(tapply(.gInt, .d$ID, sum)),
      prop.sd = as.numeric(tapply(.gSd, .d$ID, sum))
    )
  }

  test_that("theta score follows the likelihood's variance rule (#1794)", {
    for (.cens in c(0, 1)) {
      # an ordinary, an exactly zero and a tiny variance at TIME = 0
      for (.tint in c(0.5, 0, 1e-21)) {
        .info <- paste0("tint = ", .tint, ", cens = ", .cens)
        .g <- .ruleGrad(.tint, .cens)
        .r <- .ruleRef(.tint, .cens)
        expect_equal(.g$ll, .r$ll, tolerance = 1e-6, info = .info)
        expect_equal(
          .g$grad[, match("tint", .g$names)],
          .r$tint,
          tolerance = 1e-6,
          info = .info
        )
        expect_equal(
          .g$grad[, match("prop.sd", .g$names)],
          .r$prop.sd,
          tolerance = 1e-6,
          info = .info
        )
      }
    }
  })

  test_that("the combined sensitivity build follows the same rule (#1794)", {
    .g <- .ruleGrad(0, combSens = TRUE)
    .r <- .ruleRef(0)
    expect_equal(.g$grad[, match("tint", .g$names)], .r$tint, tolerance = 1e-6)
  })

  test_that("propZero = 'legacy' skips zero variances in the score (#1794)", {
    .g <- .ruleGrad(0, propZero = "legacy")
    .r <- .ruleRef(0, skipZero = TRUE)
    expect_equal(.g$grad[, match("tint", .g$names)], .r$tint, tolerance = 1e-6)
  })

  # a prop() error with a prediction of exactly 0 at TIME = 0 (pre-dose) and one
  # whose variance is under the floor at TIME = 60
  .tabMod <- function() {
    ini({
      tk <- 0
      prop.sd <- 0.1
      eta.k ~ 0.01
    })
    model({
      k <- exp(tk + eta.k)
      cp <- 10 * exp(-k * time)
      if (time <= 0) {
        cp <- 0
      }
      cp ~ prop(prop.sd)
    })
  }
  .tabDat <- function(cens0 = 0, n = 4) {
    .t <- c(0, 0.5, 1, 2, 60)
    data.frame(
      ID = rep(seq_len(n), each = length(.t)),
      TIME = rep(.t, n),
      DV = rep(c(0.3, 6.3, 3.5, 1.4, 1e-19), n) * rep(seq(0.9, 1.1, length.out = n), each = length(.t)),
      CENS = rep(c(cens0, 0, 0, 0, 0), n),
      EVID = 0
    )
  }
  .tabFit <- function(d, mod = .tabMod, est = "focei", ...) {
    suppressWarnings(suppressMessages(nlmixr2(
      mod,
      d,
      est,
      foceiControl(print = 0, maxOuterIterations = 0, covMethod = "", calcTables = FALSE, ...)
    )))
  }
  .tab <- function(fit, cwres) {
    as.data.frame(suppressWarnings(suppressMessages(addTable(fit, table = tableControl(cwres = cwres)))))
  }

  test_that("IWRES, WRES and CWRES follow the residual-variance rule (#1794)", {
    .f <- .tabFit(.tabDat())
    .l <- .tabFit(.tabDat(), propZero = "legacy")
    for (.cwres in c(TRUE, FALSE)) {
      .t <- .tab(.f, .cwres)
      .v <- (0.1 * .t$IPRED)^2
      .r <- ifelse(.v <= 0, 1, pmax(.v, .foceiRFloor))
      expect_true(any(.v == 0) && any(.v > 0 & .v < .foceiRFloor))
      expect_equal(.t$IWRES, (.t$DV - .t$IPRED) / sqrt(.r), tolerance = 1e-6)
      .t0 <- .tab(.l, .cwres)
      .low <- .v < .foceiRFloor
      # an exact zero was always taken as 1 here; only the tiny variance differs
      expect_equal(.t0$IWRES[.v == 0], .t$IWRES[.v == 0])
      expect_true(all(abs(.t0$IWRES[.v > 0 & .low]) > 1e3 * abs(.t$IWRES[.v > 0 & .low])))
      expect_equal(.t0$IWRES[!.low], .t$IWRES[!.low])
      if (.cwres) {
        # d(f)/d(eta) is 0, or far under the floor, on those rows
        expect_equal(.t$WRES[.low], ((.t$DV - .t$PRED) / sqrt(.r))[.low], tolerance = 1e-6)
        expect_equal(.t$CWRES[.low], (.t$CRES / sqrt(.r))[.low], tolerance = 1e-6)
        expect_equal(.t0$CWRES[!.low], .t$CWRES[!.low])
      }
    }
    # the individual-only table
    .i <- suppressWarnings(suppressMessages(.calcIres(.f)))
    .v <- (0.1 * .i$IPRED)^2
    expect_true(any(.v == 0) && any(.v > 0 & .v < .foceiRFloor))
    expect_equal(.i$IWRES, (.i$DV - .i$IPRED) / sqrt(ifelse(.v <= 0, 1, pmax(.v, .foceiRFloor))), tolerance = 1e-6)
  })

  test_that("a censored row with zero variance is imputed with an SD of 1 (#1794)", {
    # a pre-dose BLQ row: the likelihood scores it as Phi((LOQ - 0) / 1)
    .d <- .tabDat(1, n = 400)
    .w <- .d$CENS == 1
    .d$DV[.w] <- 0.3
    .fit <- .tabFit(.d)
    .t <- .tab(.fit, TRUE)
    .y <- .t$DV[.t$CENS == 1]
    expect_length(.y, 400)
    expect_true(all(.y <= 0.3))
    # mean and SD of a N(0, 1) truncated above at 0.3
    .h <- dnorm(0.3) / pnorm(0.3)
    expect_equal(mean(.y), -.h, tolerance = 0.15)
    expect_equal(sd(.y), sqrt(1 - 0.3 * .h - .h^2), tolerance = 0.15)
    expect_equal(.t$IWRES[.t$CENS == 1], .y)
    # the legacy rule keeps the prediction
    .t0 <- .tab(.tabFit(.d, propZero = "legacy"), TRUE)
    expect_equal(.t0$DV[.t0$CENS == 1], rep(0, 400))
  })

  test_that("every censored likelihood takes a zero variance as 1 (#1794)", {
    # M3 pre-dose rows: norm() goes through likInner0's own variance, dnorm()
    # through the guarded rx_r_ of the generated log-density
    .dn <- eval(str2lang(sub("prop(prop.sd)", "prop(prop.sd) + dnorm()", deparse1(.tabMod, "\n"), fixed = TRUE)))
    .d <- .tabDat(1)
    .d <- .d[.d$TIME < 60, ]
    .tk <- 0.05
    .ll <- function(mod) {
      .h <- suppressWarnings(suppressMessages(foceiLikLoad(mod, .d, "focei", scale = "natural")))
      on.exit(foceiLikUnload(), add = TRUE)
      .p <- .h$initPar
      .p[match("tk", .h$thetaNames)] <- .tk
      unname(foceiLikRun(.p, matrix(0, 4, 1), type = "cond", cores = 1L))
    }
    .f <- ifelse(.d$TIME > 0, 10 * exp(-exp(.tk) * .d$TIME), 0)
    .sd <- ifelse(.f > 0, 0.1 * .f, 1)
    .ref <- ifelse(.d$CENS == 1, pnorm(.d$DV, log.p = TRUE), dnorm(.d$DV, .f, .sd, log = TRUE))
    .const <- 0.5 * log(2 * pi) * tapply(.d$CENS == 0, .d$ID, sum)
    .ref <- as.numeric(tapply(.ref, .d$ID, sum))
    expect_equal(.ll(.tabMod), .ref + as.numeric(.const), tolerance = 1e-6)
    expect_equal(.ll(.dn), .ref, tolerance = 1e-6)
  })
})
