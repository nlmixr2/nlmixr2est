nmTest({
  .d <- data.frame(
    id = c(1, 1, 1, 2, 2),
    time = c(1, 2, 3, 1, 2),
    dv = c(3.1, 2, 2, 3.6, 5),
    cens = c(0, 1, 1, 0, -1),
    limit = c(NA, NA, 0.5, 1, NA),
    evid = 0
  )

  # an endpoint with the prediction `t1`; `err` is its error model
  .mod <- function(err, extra = NULL) {
    .ini <- as.call(c(quote(`{`), quote(t1 <- 3.3), quote(s <- 0.25), extra))
    .f <- function() {}
    body(.f) <- bquote({
      ini(.(.ini))
      model({
        cp <- t1
        cp ~ .(err)
      })
    })
    .f
  }

  .setup <- function(m, d, gradient = FALSE) {
    suppressWarnings(suppressMessages(
      nlmObjectiveSetup(m, d, control = nlmControl(print = 0), gradient = gradient, scale = "natural")
    ))
  }

  .obj <- function(m, d, th, gradient = FALSE) {
    on.exit(.nlmFreeEnv())
    .setup(m, d, gradient)
    nlmSolveSwitch(th)
  }

  # -LL of `.d` (M2, M3 and M4 rows) from the transform `h`, its derivative `dh`
  # and the standardized distribution
  .ref <- function(h, dh, sd = 0.25, p = pnorm, ld = function(z) dnorm(z, log = TRUE)) {
    .z <- function(x) (h(x) - h(3.3)) / sd
    .ll <- function(x) ld(.z(x)) - log(sd) + log(dh(x))
    -(.ll(3.1) +
      log(p(.z(2))) +
      log((p(.z(2)) - p(.z(0.5))) / (1 - p(.z(0.5)))) +
      .ll(3.6) -
      log(1 - p(.z(1))) +
      log(1 - p(.z(5))))
  }

  test_that("nlm censors a transformed endpoint on the transformed scale", {
    .bc <- function(x) (x^0.5 - 1) / 0.5
    .dbc <- function(x) x^-0.5
    .case <- list(
      list(.mod(quote(lnorm(s))), c(3.3, 0.25), .ref(log, function(x) 1 / x)),
      list(.mod(quote(add(s) + boxCox(l)), quote(l <- 0.5)), c(3.3, 0.25, 0.5), .ref(.bc, .dbc)),
      list(
        .mod(quote(add(s) + yeoJohnson(l)), quote(l <- 0.5)),
        c(3.3, 0.25, 0.5),
        .ref(function(x) .bc(x + 1), function(x) .dbc(x + 1))
      ),
      list(
        .mod(quote(logitNorm(s, 0, 10))),
        c(3.3, 0.25),
        .ref(function(x) qlogis(x / 10), function(x) 10 / (x * (10 - x)))
      ),
      list(
        .mod(quote(probitNorm(s, 0, 10))),
        c(3.3, 0.25),
        .ref(function(x) qnorm(x / 10), function(x) 0.1 / dnorm(qnorm(x / 10)))
      ),
      list(
        .mod(quote(add(s) + boxCox(l) + t(nu)), c(quote(l <- 0.5), quote(nu <- 5))),
        NULL,
        .ref(.bc, .dbc, p = function(z) pt(z, 5), ld = function(z) dt(z, 5, log = TRUE))
      )
    )
    for (.c in .case) {
      .th <- .c[[2]]
      if (is.null(.th)) {
        .th <- rxode2::assertRxUi(.c[[1]])$iniDf$est
      }
      expect_equal(as.numeric(.obj(.c[[1]], .d, .th)), .c[[3]], tolerance = 1e-6)
      expect_equal(as.numeric(.obj(.c[[1]], .d, .th, TRUE)), .c[[3]], tolerance = 1e-6)
    }
  })

  test_that("the gradient of censored rows follows an estimated lambda", {
    .m <- .mod(quote(add(s) + boxCox(l)), quote(l <- 0.5))
    .th <- c(3.3, 0.25, 0.5)
    .nll <- function(th) {
      .h <- function(x) (x^th[3] - 1) / th[3]
      .z <- function(x) (.h(x) - .h(th[1])) / th[2]
      .ll <- function(x) dnorm(.z(x), log = TRUE) - log(th[2]) + (th[3] - 1) * log(x)
      -(.ll(3.1) +
        pnorm(.z(2), log.p = TRUE) +
        log((pnorm(.z(2)) - pnorm(.z(0.5))) / pnorm(.z(0.5), lower.tail = FALSE)) +
        .ll(3.6) -
        pnorm(.z(1), lower.tail = FALSE, log.p = TRUE) +
        pnorm(.z(5), lower.tail = FALSE, log.p = TRUE))
    }
    .fd <- vapply(
      1:3,
      function(i) {
        .h <- replace(numeric(3), i, 1e-5)
        (.nll(.th + .h) - .nll(.th - .h)) / 2e-5
      },
      numeric(1)
    )
    expect_equal(as.numeric(attr(.obj(.m, .d, .th, TRUE), "gradient")), .fd, tolerance = 1e-2)
  })

  test_that("a contributor gets d(LL)/d(f) of the untransformed prediction", {
    .threads <- rxode2::getRxThreads()
    on.exit(rxode2::setRxThreads(.threads))
    rxode2::setRxThreads(1)
    .m <- .mod(quote(lnorm(s)))
    .cotan <- function(f, m = .m, th = c(f, 0.25), gradient = FALSE) {
      .Call("_nlmixr2est_registerTestContrib", PACKAGE = "nlmixr2est")
      on.exit({
        .Call("_nlmixr2est_removeTestContrib", PACKAGE = "nlmixr2est")
        .nlmFreeEnv()
      })
      .setup(m, .d, gradient)
      .Call("_nlmixr2est_registerTestContrib", PACKAGE = "nlmixr2est") # zero the sums
      nlmSolveR(th)
      .Call("_nlmixr2est_getTestContrib", PACKAGE = "nlmixr2est")[2] # the sum of d(LL)/d(f)
    }
    # the prediction is the theta, so the cotangents sum to -d(objective)/d(theta)
    .f <- function(f) as.numeric(.obj(.m, .d, c(f, 0.25)))
    expect_equal(.cotan(3.3), -(.f(3.3 + 1e-4) - .f(3.3 - 1e-4)) / 2e-4, tolerance = 1e-5)
    # log() is flat below its floor
    expect_equal(.cotan(-0.1), 0)
    # not known for an ar() endpoint
    .ar <- .mod(quote(add(s) + ar(p)), quote(p <- 0.4))
    expect_true(is.nan(.cotan(3.3, .ar, c(3.3, 0.25, 0.4), TRUE)))
  })

  test_that("a censored row with a zero variance is still scored as censored", {
    .m <- .mod(quote(prop(s)))
    .d0 <- data.frame(id = 1, time = 1:2, dv = c(2, 3), cens = c(1, 0), limit = NA, evid = 0)
    # time 1 is predicted as 0: P(0 < 2) = 1
    body(.m)[[3]][[2]][[2]] <- quote(cp <- t1 * (time > 1.5))
    on.exit(.nlmFreeEnv())
    suppressWarnings(suppressMessages(nlmObjectiveSetup(
      .m,
      .d0,
      control = nlmControl(print = 0, propZero = "legacy"),
      scale = "natural"
    )))
    expect_equal(as.numeric(nlmSolveSwitch(c(3.3, 0.25))), -dnorm(3, 3.3, 0.25 * 3.3, log = TRUE), tolerance = 1e-8)
  })

  test_that("a censored ar() row of the nlm family is scored as uncensored (#1001)", {
    .m <- .mod(quote(add(s) + ar(p)), quote(p <- 0.4))
    .d0 <- .d[, c("id", "time", "dv", "evid")]
    .d1 <- .d[, c("id", "time", "dv", "evid", "cens")]
    .th <- c(3.3, 0.25, 0.4)
    expect_equal(as.numeric(.obj(.m, .d1, .th, TRUE)), as.numeric(.obj(.m, .d0, .th, TRUE)), tolerance = 1e-10)
  })
})
