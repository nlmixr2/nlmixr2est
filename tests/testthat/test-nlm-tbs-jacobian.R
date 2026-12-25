nmTest({
  # The nlm family minimizes the density of the observed DV, so a transformed
  # error model carries the log-Jacobian of its transform (#2576)

  .tbsData <- function() {
    .d <- data.frame(ID = 1, TIME = 1:20, EVID = 0, AMT = 0)
    .d$DV <- plogis(1 - 0.05 * .d$TIME + rxode2::rxWithSeed(2, rxode2::rxnorm(n = 20, sd = 0.3)))
    .d
  }

  .tbsUi <- function(err) {
    .ini <- c(
      "a <- 0.9",
      "b <- -0.04",
      "s <- 0.3",
      if (grepl("lam", err)) "lam <- c(-3, 0.6, 3)",
      if (grepl("nu", err)) "nu <- c(2, 6, 50)"
    )
    rxode2::rxode2(eval(str2lang(sprintf(
      "function() {ini({%s}); model({f <- expit(a - b * time); f ~ %s})}",
      paste(.ini, collapse = "; "),
      err
    ))))
  }

  # The -LL and its gradient at the initial estimates, and the central
  # difference of the -LL
  .tbsEval <- function(ui, data, solveType = "grad") {
    .ctl <- nlmControl(print = 0L, solveType = solveType, gradTo = 0)
    .ret <- new.env(parent = emptyenv())
    .foceiPreProcessData(data, .ret, ui, .ctl$rxControl)
    on.exit(.nlmFreeEnv())
    .p <- setNames(ui$nlmParIni, ui$nlmParName)
    .mod <- if (solveType == "fun") ui$nlmRxModel else ui$nlmSensModel
    .x <- .nlmSetupEnv(.p, ui, .ret$dataSav, .mod, .ctl)$par.ini + 0
    .r <- .nlmixrNlmFunC(.x)
    .fd <- vapply(
      seq_along(.x),
      function(i) {
        .e <- replace(numeric(length(.x)), i, 1e-5)
        (nlmSolveR(.x + .e) - nlmSolveR(.x - .e)) / 2e-5
      },
      numeric(1)
    )
    list(value = as.numeric(.r), grad = attr(.r, "gradient"), fd = .fd)
  }

  test_that("nlm family: a transformed endpoint is scored on the DV scale (#2576)", {
    .d <- .tbsData()
    .y <- .d$DV
    .f <- plogis(0.9 + 0.04 * .d$TIME)
    .l <- 0.6
    .bc <- function(z) (z^.l - 1) / .l
    .yj <- function(z) ifelse(z >= 0, ((z + 1)^.l - 1) / .l, (1 - (1 - z)^(2 - .l)) / (2 - .l))
    .dyj <- function(z) (abs(z) + 1)^(sign(z) * (.l - 1))
    .dLogit <- 1 / (.y * (1 - .y))
    .dProbit <- 1 / dnorm(qnorm(.y))
    .dens <- list(
      "add(s)" = dnorm(.y, .f, 0.3),
      "lnorm(s)" = dlnorm(.y, log(.f), 0.3),
      "add(s) + boxCox(lam)" = dnorm(.bc(.y), .bc(.f), 0.3) * .y^(.l - 1),
      "add(s) + yeoJohnson(lam)" = dnorm(.yj(.y), .yj(.f), 0.3) * .dyj(.y),
      "logitNorm(s, 0, 1)" = dnorm(qlogis(.y), qlogis(.f), 0.3) * .dLogit,
      "logitNorm(s, 0, 1) + yeoJohnson(lam)" = dnorm(.yj(qlogis(.y)), .yj(qlogis(.f)), 0.3) *
        .dyj(qlogis(.y)) *
        .dLogit,
      "probitNorm(s, 0, 1)" = dnorm(qnorm(.y), qnorm(.f), 0.3) * .dProbit,
      "propT(s) + boxCox(lam)" = dnorm(.bc(.y), .bc(.f), abs(0.3 * .bc(.f))) * .y^(.l - 1),
      "add(s) + boxCox(lam) + dnorm()" = dnorm(.bc(.y), .bc(.f), 0.3) * .y^(.l - 1),
      "add(s) + boxCox(lam) + dt(nu)" = dt((.bc(.y) - .bc(.f)) / 0.3, 6) / 0.3 * .y^(.l - 1)
    )
    for (.err in names(.dens)) {
      # propT(): rxode2 notes the zero guard's smoothed step
      .r <- suppressWarnings(suppressMessages(.tbsEval(.tbsUi(.err), .d)))
      expect_equal(.r$value, -sum(log(.dens[[.err]])), tolerance = 1e-6, info = .err)
      # includes the lambda derivative of the Jacobian
      expect_equal(.r$grad, .r$fd, tolerance = 1e-5, info = .err)
    }
  })

  test_that("nlm family: the objective-only model carries the Jacobian too (#2576)", {
    .d <- .tbsData()
    .ui <- .tbsUi("add(s) + boxCox(lam)")
    expect_equal(
      suppressMessages(.tbsEval(.ui, .d, "fun"))$value,
      suppressMessages(.tbsEval(.ui, .d, "grad"))$value,
      tolerance = 1e-6
    )
  })

  test_that("nlm family: each endpoint gets its own transform's Jacobian (#2576)", {
    .d <- .tbsData()
    .d$DVID <- rep(c("y1", "y2"), 10)
    .ui <- rxode2::rxode2(function() {
      ini({
        a <- 0.9
        s1 <- 0.3
        s2 <- 0.4
        lam <- c(-3, 0.6, 3)
      })
      model({
        y1 <- expit(a - 0.04 * time)
        y2 <- expit(a - 0.05 * time)
        y1 ~ add(s1)
        y2 ~ add(s2) + boxCox(lam)
      })
    })
    .w <- .d$DVID == "y1"
    .bc <- function(z) (z^0.6 - 1) / 0.6
    .ll <- sum(dnorm(.d$DV, plogis(0.9 - 0.04 * .d$TIME), 0.3, log = TRUE)[.w]) +
      sum((dnorm(.bc(.d$DV), .bc(plogis(0.9 - 0.05 * .d$TIME)), 0.4, log = TRUE) - 0.4 * log(.d$DV))[!.w])
    .r <- suppressMessages(.tbsEval(.ui, .d))
    expect_equal(.r$value, -.ll, tolerance = 1e-6)
    expect_equal(.r$grad, .r$fd, tolerance = 1e-5)
  })

  test_that("nlm family: lnorm() and boxCox() fits reach the maximum likelihood (#2576)", {
    .d <- data.frame(ID = 1, TIME = 1:60, EVID = 0, AMT = 0)
    .d$DV <- 10 * exp(-0.02 * .d$TIME) * exp(rxode2::rxWithSeed(1, rxode2::rxnorm(n = 60, sd = 0.3)))
    .ln <- function() {
      ini({
        a <- log(10)
        b <- 0.02
        s <- 0.3
      })
      model({
        f <- exp(a) * exp(-b * time)
        f ~ lnorm(s)
      })
    }
    .bc <- function() {
      ini({
        a <- log(10)
        b <- 0.02
        s <- 0.3
        lambda <- c(-2, 0.2, 2)
      })
      model({
        f <- exp(a) * exp(-b * time)
        f ~ add(s) + boxCox(lambda)
      })
    }
    # the -2LL on the DV scale, without its 2*pi constant as in $objf
    .m2ll <- function(par, lambda) {
      .h <- function(z) if (abs(lambda) < 1e-8) log(z) else (z^lambda - 1) / lambda
      .err <- .h(.d$DV) - .h(exp(par[1] - par[2] * .d$TIME))
      sum(.err^2 / par[3]^2 + 2 * log(abs(par[3])) - 2 * (lambda - 1) * log(.d$DV))
    }
    .opt <- function(par, fn) {
      optim(par, fn, control = list(maxit = 20000, reltol = 1e-14, parscale = c(1, 0.01, 0.1, 0.1)[seq_along(par)]))
    }
    .lnMl <- .opt(c(log(10), 0.02, 0.3), function(p) .m2ll(p, 0))
    .bcMl <- .opt(c(log(10), 0.02, 0.3, 0.2), function(p) .m2ll(p, p[4]))
    # a gradient and an objective-only method
    for (.est in c("nlminb", "bobyqa")) {
      .f <- .nlmixr(.ln, .d, .est, control = list(print = 0))
      expect_equal(.f$objf, .lnMl$value, tolerance = 1e-3, info = .est)
      .f <- .nlmixr(.bc, .d, .est, control = list(print = 0))
      expect_equal(.f$objf, .bcMl$value, tolerance = 1e-3, info = .est)
      expect_lt(abs(.f$theta[["lambda"]] - .bcMl$par[4]), 0.05)
    }
  })
})
