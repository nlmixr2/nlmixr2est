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

  test_that("the theta score follows the residual-variance rule of the likelihood (#1794)", {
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

  test_that("propZero = 'legacy' leaves a zero-variance row out of the theta score (#1794)", {
    .g <- .ruleGrad(0, propZero = "legacy")
    .r <- .ruleRef(0, skipZero = TRUE)
    expect_equal(.g$grad[, match("tint", .g$names)], .r$tint, tolerance = 1e-6)
  })
})
