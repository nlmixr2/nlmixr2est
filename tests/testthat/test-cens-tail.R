nmTest({
  # one subject, constant prediction exp(t1 + eta): the EBE and objective have a
  # one-dimensional closed form
  .fit <- function(d, est = "focei", ...) {
    .m <- function() {
      ini({
        t1 <- 1
        add.sd <- 0.2
        eta1 ~ 0.1
      })
      model({
        cp <- exp(t1 + eta1)
        cp ~ add(add.sd)
      })
    }
    suppressWarnings(suppressMessages(nlmixr2(
      .m,
      d,
      est = est,
      control = foceiControl(maxOuterIterations = 0, covMethod = "", calcTables = FALSE, print = 0, sigdig = 6)
    )))
  }

  test_that("the EBE of a censored record far from its limit is the mode", {
    .f0 <- exp(1)
    for (.k in c(3, 9, 12, 20, 40)) {
      .lim <- .f0 + .k * 0.2
      .d <- data.frame(id = 1, time = 1:3, dv = c(.f0 + .1, .f0 - .05, .lim), cens = c(0, 0, -1), evid = 0)
      .nll <- function(e) {
        .f <- exp(1 + e)
        sum((.d$dv[1:2] - .f)^2 / 0.04) - 2 * pnorm((.f - .lim) / 0.2, log.p = TRUE) + e^2 / 0.1
      }
      .ref <- optimize(.nll, c(-1, 2), tol = 1e-10)$minimum
      expect_equal(.fit(.d)$eta$eta1, .ref, tolerance = 1e-4, info = paste(.k, "sd"))
    }
  })

  test_that("an M4 interval far below the prediction's LIMIT keeps its probability", {
    # log(P(lim < y < dv) / P(y > lim)) with P(y > lim) in the far upper tail
    .f0 <- exp(1)
    .d <- data.frame(
      id = 1,
      time = 1:3,
      dv = c(.f0 + .1, .f0 - .05, .f0 + 2.3),
      cens = c(0, 0, 1),
      limit = c(NA, NA, .f0 + 2),
      evid = 0
    )
    .nll <- function(e) {
      .f <- exp(1 + e)
      .l <- pnorm((.d$dv[3] - .f) / 0.2, lower.tail = FALSE, log.p = TRUE) -
        pnorm((.d$limit[3] - .f) / 0.2, lower.tail = FALSE, log.p = TRUE)
      sum((.d$dv[1:2] - .f)^2 / 0.04) - 2 * log(-expm1(.l)) + e^2 / 0.1
    }
    .ref <- optimize(.nll, c(-1, 1), tol = 1e-10)$minimum
    .f <- .fit(.d)
    expect_lt(abs(.f$eta$eta1 - .ref), 1e-5)
    # the censored row's own contribution is ~0 (not the log of the smallest
    # number); it adds only its Gaussian weight to the log|H| term
    .w <- exp(1 + .ref)^2 / 0.04
    expect_equal(
      .f$objective - .fit(.d[1:2, ])$objective,
      log((3 * .w + 10) / (2 * .w + 10)),
      tolerance = 1e-3
    )
  })

  test_that("nlm censors a transformed endpoint on the transformed scale", {
    .solve <- utils::getFromNamespace("nlmSolveSwitch", "nlmixr2est")
    .free <- utils::getFromNamespace(".nlmFreeEnv", "nlmixr2est")
    .obj <- function(m, d, th) {
      on.exit(.free())
      suppressMessages(nlmObjectiveSetup(m, d, control = nlmControl(print = 0), scale = "natural"))
      as.numeric(.solve(th))
    }
    .ln <- function() {
      ini({
        t1 <- 3.3
        lnorm.sd <- 0.25
      })
      model({
        cp <- t1
        cp ~ lnorm(lnorm.sd)
      })
    }
    .d <- data.frame(
      id = c(1, 1, 1, 2, 2),
      time = c(1, 2, 3, 1, 2),
      dv = c(3.1, 2, 2, 3.6, 5),
      cens = c(0, 1, 1, 0, -1),
      limit = c(NA, NA, 0.5, NA, NA),
      evid = 0
    )
    .z <- function(x) (log(x) - log(3.3)) / 0.25
    .ref <- -sum(dlnorm(c(3.1, 3.6), log(3.3), 0.25, log = TRUE)) -
      pnorm(.z(2), log.p = TRUE) -
      log(pnorm(.z(2)) - pnorm(.z(0.5))) +
      pnorm(.z(0.5), lower.tail = FALSE, log.p = TRUE) -
      pnorm(.z(5), lower.tail = FALSE, log.p = TRUE)
    expect_equal(.obj(.ln, .d, c(3.3, 0.25)), .ref, tolerance = 1e-8)
  })

  test_that("nlmObjectiveSetup() has the gradient of a linCmt() lag and bioavailability", {
    .solve <- utils::getFromNamespace("nlmSolveSwitch", "nlmixr2est")
    .free <- utils::getFromNamespace(".nlmFreeEnv", "nlmixr2est")
    .m <- function() {
      ini({
        tka <- 0.3
        tcl <- 1
        tv <- 3
        tlag <- -1
        tf <- 0.5
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        cp <- linCmt()
        alag(depot) <- exp(tlag)
        f(depot) <- expit(tf)
        cp ~ add(add.sd)
      })
    }
    .d <- data.frame(id = 1, time = c(0, 1, 3, 8), dv = c(NA, 6, 8, 4), amt = c(300, 0, 0, 0), evid = c(1, 0, 0, 0))
    .th <- c(0.3, 1, 3, -1, 0.5, 0.3)
    on.exit(.free())
    suppressWarnings(suppressMessages(
      nlmObjectiveSetup(.m, .d, control = nlmControl(print = 0), gradient = TRUE, scale = "natural")
    ))
    .g <- as.numeric(attr(.solve(.th), "gradient"))
    .fd <- vapply(
      4:5,
      function(i) {
        .h <- replace(numeric(6), i, 1e-4)
        (as.numeric(.solve(.th + .h)) - as.numeric(.solve(.th - .h))) / 2e-4
      },
      numeric(1)
    )
    expect_true(all(abs(.fd) > 0.1))
    expect_equal(.g[4:5], .fd, tolerance = 1e-4)
  })
})
