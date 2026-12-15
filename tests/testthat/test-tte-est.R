nmTest({
  skip_if_not(.nlmixr2estRxode2HasTte(), "rxode2 without tte() endpoints")

  # Monolix-style rows of a constant-hazard endpoint with a treatment effect
  .tteGlmData <- function() {
    withr::with_seed(1099, {
      .n <- 60L
      .trt <- rep(0:1, each = .n)
      .h <- exp(-2 + -0.4 * .trt)
      .time <- pmin(stats::rexp(length(.trt), rate = .h), 5)
      .event <- as.integer(.time < 5)
    })
    .id <- seq_along(.trt)
    .d <- rbind(
      data.frame(id = .id, time = 0, dv = 0, trt = .trt),
      data.frame(id = .id, time = .time, dv = .event, trt = .trt)
    )
    list(
      data = .d[order(.d$id, .d$time), ],
      glm = data.frame(time = .time, event = .event, trt = .trt)
    )
  }

  test_that("tte() endpoint fit matches the Poisson GLM", {
    .d <- .tteGlmData()
    .mod <- function() {
      ini({
        log_h0 <- log(0.2)
        log_hr <- -0.1
      })
      model({
        haz <- exp(log_h0 + log_hr * trt)
        ev ~ tte(haz)
      })
    }
    .fit <- suppressMessages(.nlmixr(.mod, .d$data, est = "bobyqa", bobyqaControl(print = 0)))
    .glm <- glm(event ~ trt, offset = log(time), family = poisson(), data = .d$glm)
    expect_equal(unname(.fit$theta[c("log_h0", "log_hr")]), unname(coef(.glm)), tolerance = 0.01)
    expect_equal(
      unname(.fit$parFixedDf[c("log_h0", "log_hr"), "SE"]),
      unname(summary(.glm)$coefficients[, "Std. Error"]),
      tolerance = 0.1
    )
  })

  test_that("tte() mixed-effects fits match the exact marginal likelihood", {
    skip_on_cran()
    .mod <- function() {
      ini({
        llam <- log(0.05)
        g <- 0.05
        eta.lam ~ 0.3
      })
      model({
        lam <- exp(llam + eta.lam)
        haz <- lam * exp(g * time)
        ev ~ tte(haz)
      })
    }
    .s <- withr::with_seed(11, rxode2::rxSolve(.mod(), rxode2::et(c(0, 30)) |> rxode2::et(id = 1:300)))
    .d <- as.data.frame(.s)[, c("id", "time", "sim")]
    names(.d)[3] <- "dv"
    # exact marginal maximum likelihood (Gauss-Hermite over the eta)
    .ev <- split(.d$time[.d$dv == 1], factor(.d$id[.d$dv == 1], levels = unique(.d$id)))
    .end <- tapply(.d$time, .d$id, max)
    .J <- matrix(0, 40, 40)
    for (.i in 1:39) {
      .J[.i, .i + 1] <- .J[.i + 1, .i] <- sqrt(.i)
    }
    .e <- eigen(.J, symmetric = TRUE)
    .nll <- function(p) {
      .ll <- vapply(
        seq_along(.end),
        function(i) {
          .t <- .ev[[names(.end)[i]]]
          .lam <- exp(p[1] + .e$values * exp(p[3] / 2))
          .l <- vapply(.lam, function(L) sum(log(L) + p[2] * .t) - L / p[2] * (exp(p[2] * .end[i]) - 1), numeric(1))
          max(.l) + log(sum(.e$vectors[1, ]^2 * exp(.l - max(.l))))
        },
        numeric(1)
      )
      -sum(.ll)
    }
    .o <- stats::optim(c(log(0.05), 0.05, log(0.3)), .nll, method = "BFGS")$par
    .fit <- suppressMessages(.nlmixr(.mod, .d, est = "focei", foceiControl(print = 0)))
    expect_equal(unname(.fit$theta[c("llam", "g")]), .o[1:2], tolerance = 0.02)
    expect_equal(unname(.fit$omega[1, 1]), exp(.o[3]), tolerance = 0.05)
    .fit <- suppressMessages(.nlmixr(.mod, .d, est = "saem", saemControl(print = 0)))
    expect_equal(unname(.fit$theta[c("llam", "g")]), .o[1:2], tolerance = 0.05)
    expect_equal(unname(.fit$omega[1, 1]), exp(.o[3]), tolerance = 0.1)
  })

  test_that("saem fits a repeated-event tte() frailty model (#1466)", {
    skip_on_cran()
    # every theta is mu-referenced, so no phi1 step
    .mod <- function() {
      ini({
        tlam <- log(0.3)
        eta.lam ~ 0.2
      })
      model({
        haz <- exp(tlam + eta.lam)
        ev ~ tte(haz)
      })
    }
    .s <- withr::with_seed(7, rxode2::rxSolve(.mod(), rxode2::et(c(0, 20)) |> rxode2::et(id = 1:150)))
    .d <- as.data.frame(.s)
    .d <- data.frame(ID = .d$id, TIME = .d$time, DV = .d$sim, EVID = 0)
    # exact marginal maximum likelihood (Gauss-Hermite over the eta)
    .n <- tapply(.d$DV, .d$ID, sum)
    .end <- tapply(.d$TIME, .d$ID, max)
    .J <- matrix(0, 40, 40)
    for (.i in 1:39) {
      .J[.i, .i + 1] <- .J[.i + 1, .i] <- sqrt(.i)
    }
    .e <- eigen(.J, symmetric = TRUE)
    .nll <- function(p) {
      -sum(vapply(
        seq_along(.n),
        function(i) {
          .l <- .n[i] * (p[1] + .e$values * exp(p[2] / 2)) - exp(p[1] + .e$values * exp(p[2] / 2)) * .end[i]
          max(.l) + log(sum(.e$vectors[1, ]^2 * exp(.l - max(.l))))
        },
        numeric(1)
      ))
    }
    .o <- stats::optim(c(log(0.5), log(0.1)), .nll, method = "BFGS")$par
    .fit <- .mod |> ini(tlam = log(0.5), eta.lam ~ 0.1)
    .fit <- suppressMessages(.nlmixr(.fit, .d, est = "saem", saemControl(print = 0, seed = 1)))
    expect_equal(unname(.fit$theta[["tlam"]]), .o[1], tolerance = 0.05)
    expect_equal(unname(.fit$omega[1, 1]), exp(.o[2]), tolerance = 0.25)
  })

  # hazard lam * exp(g * time): g has no eta
  .tteSlopeMod <- function() {
    ini({
      llam <- log(0.05)
      g <- 0.05
      eta.lam ~ 0.3
    })
    model({
      lam <- exp(llam + eta.lam)
      haz <- lam * exp(g * time)
      ev ~ tte(haz)
    })
  }
  # recurrent events by inverting the cumulative hazard; threefry draws
  .tteSlopeData <- function() {
    rxode2::rxWithSeed(23, {
      .rows <- lapply(1:300, function(i) {
        .lam <- exp(log(0.05) + rxode2::rxnorm(0, sqrt(0.3), n = 1))
        .g <- 0.055
        .t <- numeric(0)
        .h <- 0
        repeat {
          .h <- .h + rxode2::rxexp(1, n = 1)
          .tt <- log(1 + .h * .g / .lam) / .g
          if (.tt >= 30) {
            break
          }
          .t <- c(.t, .tt)
        }
        data.frame(id = i, time = c(0, .t, 30), dv = c(0, rep(1, length(.t)), 0))
      })
      do.call(rbind, .rows)
    })
  }
  # exact marginal maximum likelihood (Gauss-Hermite over the eta)
  .tteSlopeExact <- function(.d) {
    .ev <- split(.d$time[.d$dv == 1], factor(.d$id[.d$dv == 1], levels = unique(.d$id)))
    .end <- tapply(.d$time, .d$id, max)
    .J <- matrix(0, 40, 40)
    for (.i in 1:39) {
      .J[.i, .i + 1] <- .J[.i + 1, .i] <- sqrt(.i)
    }
    .e <- eigen(.J, symmetric = TRUE)
    .nll <- function(p) {
      -sum(vapply(
        seq_along(.end),
        function(i) {
          .t <- .ev[[names(.end)[i]]]
          .lam <- exp(p[1] + .e$values * exp(p[3] / 2))
          .l <- vapply(.lam, function(L) sum(log(L) + p[2] * .t) - L / p[2] * (exp(p[2] * .end[i]) - 1), numeric(1))
          max(.l) + log(sum(.e$vectors[1, ]^2 * exp(.l - max(.l))))
        },
        numeric(1)
      ))
    }
    stats::optim(c(log(0.05), 0.05, log(0.3)), .nll, method = "BFGS")$par
  }

  test_that("saem starts a tte() time-slope parameter without an eta at its theta", {
    skip_on_cran()
    # g was started at a draw of variance 1, the likelihood overflowed and llam
    # ran off (omega 26)
    .d <- .tteSlopeData()
    .o <- .tteSlopeExact(.d)
    .fit <- suppressMessages(.nlmixr(.tteSlopeMod, .d, est = "saem", saemControl(print = 0)))
    # the first iteration stays at the start instead of jumping to llam -6.5
    expect_lt(.fit$parHist[1, "V(eta.lam)"], 2)
    expect_equal(unname(.fit$theta[["llam"]]), .o[1], tolerance = 0.05)
    expect_equal(unname(.fit$theta[["g"]]), .o[2], tolerance = 0.05)
    expect_equal(unname(.fit$omega[1, 1]), exp(.o[3]), tolerance = 0.15)
  })

  test_that("saem nonMuThetaStart='half' refines a tte() eta-less theta inside the burn-in", {
    skip_on_cran()
    # "half" starts the refinement at niter_phi0Refine, which a general
    # likelihood caps at half the burn-in instead of half of all iterations
    .d <- .tteSlopeData()
    .o <- .tteSlopeExact(.d)
    .fit <- suppressMessages(.nlmixr(
      .tteSlopeMod,
      .d,
      est = "saem",
      saemControl(print = 0, nonMuThetaStart = "half")
    ))
    expect_equal(unname(.fit$theta[["llam"]]), .o[1], tolerance = 0.05)
    expect_equal(unname(.fit$theta[["g"]]), .o[2], tolerance = 0.05)
    expect_equal(unname(.fit$omega[1, 1]), exp(.o[3]), tolerance = 0.15)
  })

  test_that("tte() endpoint data are checked", {
    .mod <- function() {
      ini({
        lam <- 0.1
      })
      model({
        haz <- lam
        ev ~ tte(haz)
      })
    }
    .d <- data.frame(id = 1, time = c(0, 2, 5), dv = c(0, 2, 0))
    expect_error(.nlmixr(.mod, .d, est = "bobyqa"), "must be 0 or 1")
    .d <- data.frame(id = rep(1:2, each = 2), time = c(1, 5, 0, 5), dv = c(1, 0, 0, 0))
    # the fit keeps its warnings in $runInfo
    .fit <- suppressMessages(.nlmixr(.mod, .d, est = "bobyqa", bobyqaControl(print = 0)))
    expect_true(any(grepl("start of observation", .fit$runInfo, fixed = TRUE)))
    # dose rows (no EVID column) are not checked as observations
    .d <- data.frame(
      id = 1,
      time = c(0, 0, 5),
      amt = c(100, 0, 0),
      dv = c(NA, 0, 1)
    )
    expect_no_error(.preProcessTte(rxode2::rxode2(.mod), "bobyqa", .d, NULL))
    # a single endpoint checks every observation, even with an NA cmt
    .d <- data.frame(id = 1, time = c(0, 2), cmt = NA_real_, dv = c(0, 2))
    expect_error(.preProcessTte(rxode2::rxode2(.mod), "bobyqa", .d, NULL), "must be 0 or 1")
    # beside another endpoint, rows are matched by dvid when cmt is missing
    .mod2 <- function() {
      ini({
        lam <- 0.1
        add.sd <- 1
      })
      model({
        d / dt(c) <- -lam * c
        haz <- lam
        c ~ add(add.sd)
        ev ~ tte(haz)
      })
    }
    .d <- data.frame(id = 1, time = c(0, 1, 2), dvid = c(1, 2, 2), dv = c(5, 0, 2))
    expect_error(.preProcessTte(rxode2::rxode2(.mod2), "bobyqa", .d, NULL), "must be 0 or 1")
    .d$dv[3] <- 1
    expect_no_error(.preProcessTte(rxode2::rxode2(.mod2), "bobyqa", .d, NULL))
    expect_error(
      .preProcessTte(rxode2::rxode2(.mod2), "bobyqa", .d[, -3], NULL),
      "'cmt' or 'dvid'"
    )
  })

  test_that("fo cannot estimate a tte() endpoint", {
    .mod <- function() {
      ini({
        llam <- log(0.1)
        eta.lam ~ 0.1
      })
      model({
        haz <- exp(llam + eta.lam)
        ev ~ tte(haz)
      })
    }
    .d <- data.frame(id = rep(1:2, each = 2), time = c(0, 5, 0, 5), dv = c(0, 1, 0, 0))
    expect_error(suppressMessages(.nlmixr(.mod, .d, est = "fo")))
  })
})
