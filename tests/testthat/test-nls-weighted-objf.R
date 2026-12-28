nmTest({
  # with prop() or pow() error nls minimizes weighted residuals; the reported
  # objective is that of the observed DV, so it includes the log weights (#2646)

  .d <- data.frame(ID = 1, TIME = 1:60, EVID = 0, AMT = 0)
  .d$DV <- 10 * exp(-0.02 * .d$TIME) * (1 + rxode2::rxWithSeed(1, rxode2::rxnorm(n = 60, sd = 0.2)))
  .n <- nrow(.d)

  .prop <- function() {
    ini({
      a <- log(10)
      b <- 0.02
      s <- 0.3
    })
    model({
      f <- exp(a) * exp(-b * time)
      f ~ prop(s)
    })
  }

  .pow <- function() {
    ini({
      a <- log(10)
      b <- 0.02
      s <- 0.3
      p <- fix(0.6)
    })
    model({
      f <- exp(a) * exp(-b * time)
      f ~ pow(s, p)
    })
  }

  .f <- function(theta, time = .d$TIME) exp(theta[["a"]] - theta[["b"]] * time)

  # -2LL of the observed DV with the residual SD profiled out, without its 2*pi
  # constant as in $objf; the SD is s * f^p
  .m2ll <- function(theta, p) {
    .pred <- .f(theta)
    .n * log(sum(((.d$DV - .pred) / .pred^p)^2) / .n) + .n + 2 * p * sum(log(.pred))
  }
  .fit <- function(mod, d = .d, ...) {
    .nlmixr(mod, d, "nls", control = nlsControl(print = 0, ...))
  }

  test_that("nls: the prop() and pow() objective is that of the observed DV (#2646)", {
    for (.m in list(list(.prop, 1), list(.pow, 0.6))) {
      .nlm <- .nlmixr(.m[[1]], .d, "nlm", control = nlmControl(print = 0))
      for (.c in list(c("LM", "grad"), c("LM", "fun"), c("port", "grad"), c("default", "grad"))) {
        .info <- paste(c(.m[[2]], .c), collapse = " ")
        .o <- .fit(.m[[1]], algorithm = .c[1], solveType = .c[2])
        expect_equal(.o$objf, .m2ll(.o$theta, .m[[2]]), tolerance = 1e-6, info = .info)
        expect_equal(as.numeric(logLik(.o)), -(.o$objf + .n * log(2 * pi)) / 2, tolerance = 1e-6, info = .info)
        # the maximum of the same likelihood is nlm's
        expect_gt(.o$objf, .nlm$objf - 1e-4)
        expect_lt(.o$objf - .nlm$objf, 2)
      }
    }
  })

  test_that("nls: the estimates stay the weighted least-squares ones (#2646)", {
    # the weights move with the prediction, so this is not maximum likelihood
    .wls <- optim(
      c(a = log(10), b = 0.02),
      function(p) sum((.d$DV / .f(p) - 1)^2),
      control = list(maxit = 20000, reltol = 1e-14, parscale = c(1, 0.01))
    )
    .o <- .fit(.prop)
    expect_equal(.o$theta[c("a", "b")], .wls$par, tolerance = 1e-3)
    expect_equal(.o$theta[["s"]], sqrt(.wls$value / (.n - 2)), tolerance = 1e-4)
  })

  test_that("nls: the log weights add to the log-Jacobian of a transformed DV (#2646)", {
    .bc <- function() {
      ini({
        a <- log(10)
        b <- 0.02
        s <- 0.3
        lambda <- fix(0.5)
      })
      model({
        f <- exp(a) * exp(-b * time)
        f ~ prop(s) + boxCox(lambda)
      })
    }
    .o <- .fit(.bc)
    .pred <- .f(.o$theta)
    .r <- 2 * (sqrt(.d$DV) - sqrt(.pred)) / .pred
    expect_equal(
      .o$objf,
      .n * log(sum(.r^2) / .n) + .n + 2 * sum(log(.pred)) + sum(log(.d$DV)),
      tolerance = 1e-6
    )
  })

  test_that("nls: the log weights of an ODE model follow its predictions (#2646)", {
    .ode <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        prop.sd <- 0.2
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .theo <- nlmixr2data::theo_sd
    .theo <- .theo[!(.theo$EVID == 0 & .theo$TIME == 0), ]
    .o <- .fit(.ode, .theo)
    .obs <- .theo$DV[.theo$EVID == 0]
    .rss <- sum((.obs / .o$IPRED - 1)^2)
    .m <- length(.obs)
    expect_equal(.o$objf, .m * log(.rss / .m) + .m + 2 * sum(log(.o$IPRED)), tolerance = 1e-5)
  })

  test_that("nls: an unweighted residual has no log weights (#2646)", {
    .add <- rxode2::rxode2(function() {
      ini({
        a <- log(10)
        b <- 0.02
        s <- 0.3
      })
      model({
        f <- exp(a) * exp(-b * time)
        f ~ add(s)
      })
    })
    expect_false(any(grepl("rx_logr_", suppressMessages(rxode2::rxNorm(.add$nlsRxModel$predOnly)))))
    .p <- rxode2::rxode2(.prop)
    expect_true(any(grepl("rx_logr_", suppressMessages(rxode2::rxNorm(.p$nlsRxModel$predOnly)))))
  })

  test_that("nls: a constant weight is part of the objective (#2646)", {
    .cst <- function() {
      ini({
        a <- log(10)
        b <- 0.02
        s <- 0.3
      })
      model({
        f <- exp(a) * exp(-b * time)
        w <- 2
        f ~ propF(s, w)
      })
    }
    .o <- .fit(.cst)
    # the SD is s * 2
    .rss <- sum((.d$DV - .f(.o$theta))^2)
    expect_equal(.o$theta[["s"]], sqrt(.rss / (.n - 2)) / 2, tolerance = 1e-5)
    expect_equal(.o$objf, .n * log(.rss / .n) + .n, tolerance = 1e-6)
  })

  test_that("nls: an estimated pow() exponent warns (#2646)", {
    .msg <- "least squares may not identify a pow() exponent"
    .est <- suppressMessages(rxode2::ini(rxode2::rxode2(.pow), p <- unfix(c(0, 0.6, 2))))
    expect_true(any(grepl(.msg, .fit(.est)$runInfo, fixed = TRUE)))
    expect_false(any(grepl(.msg, .fit(.pow)$runInfo, fixed = TRUE)))
  })
})
