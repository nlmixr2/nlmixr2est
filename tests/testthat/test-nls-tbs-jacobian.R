nmTest({
  # nls profiles the residual SD out of the likelihood of the observed DV, which
  # includes the log-Jacobian of the DV transform (#2576)

  .d <- data.frame(ID = 1, TIME = 1:60, EVID = 0, AMT = 0)
  .d$DV <- 10 * exp(-0.02 * .d$TIME) * exp(rxode2::rxWithSeed(1, rxode2::rxnorm(n = 60, sd = 0.3)))
  .n <- nrow(.d)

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

  # -2LL of the observed DV with the residual SD profiled out, without its 2*pi
  # constant as in $objf
  .rss <- function(par, lambda) {
    .h <- function(z) if (abs(lambda) < 1e-8) log(z) else (z^lambda - 1) / lambda
    sum((.h(.d$DV) - .h(exp(par[1] - par[2] * .d$TIME)))^2)
  }
  .m2ll <- function(par, lambda) {
    .n * log(.rss(par, lambda) / .n) + .n - 2 * (lambda - 1) * sum(log(.d$DV))
  }
  .opt <- function(par, fn) {
    optim(par, fn, control = list(maxit = 20000, reltol = 1e-14, parscale = c(1, 0.01, 0.1)[seq_along(par)]))
  }

  test_that("nls: the lnorm() objective is on the DV scale (#2576)", {
    .ml <- .opt(c(log(10), 0.02), function(p) .m2ll(p, 0))
    for (.st in c("grad", "fun")) {
      .f <- .nlmixr(.ln, .d, "nls", control = nlsControl(print = 0, solveType = .st))
      expect_equal(.f$objf, .ml$value, tolerance = 1e-4, info = .st)
      expect_equal(unname(.f$theta[c("a", "b")]), .ml$par, tolerance = 1e-3, info = .st)
    }
    # the same model as a fixed lambda; its SD is reported on the transformed scale
    .bc0 <- suppressMessages(rxode2::ini(rxode2::rxode2(.bc), lambda <- fix(0)))
    for (.alg in c("LM", "port")) {
      .f <- .nlmixr(.bc0, .d, "nls", control = nlsControl(print = 0, algorithm = .alg))
      expect_equal(.f$objf, .ml$value, tolerance = 1e-4, info = .alg)
      expect_equal(.f$theta[["s"]], sqrt(.rss(.ml$par, 0) / (.n - 2)), tolerance = 1e-3, info = .alg)
    }
  })

  test_that("nls: an estimated boxCox() lambda is the maximum-likelihood one (#2576)", {
    .ml <- .opt(c(log(10), 0.02, 0.2), function(p) .m2ll(p, p[3]))
    for (.alg in c("LM", "port")) {
      .f <- .nlmixr(.bc, .d, "nls", control = nlsControl(print = 0, algorithm = .alg))
      expect_equal(.f$objf, .ml$value, tolerance = 1e-4, info = .alg)
      expect_lt(abs(.f$theta[["lambda"]] - .ml$par[3]), 0.02)
      expect_equal(.f$theta[["s"]], sqrt(.rss(.ml$par, .ml$par[3]) / (.n - 3)), tolerance = 0.05, info = .alg)
    }
  })

  test_that("nls: the scaled residuals' Jacobian matches central differences (#2576)", {
    .ui <- rxode2::rxode2(.bc)
    .ctl <- nlsControl(print = 0L)
    .ctl$solveType <- 10L
    .ctl$scaleC <- .ui$scaleCnls
    .ret <- new.env(parent = emptyenv())
    .foceiPreProcessData(.d, .ret, .ui, .ctl$rxControl)
    on.exit(.nlmFreeEnv())
    .x <- suppressMessages(
      .nlmSetupEnv(unlist(.ui$nlsParStart), .ui, .ret$dataSav, .ui$nlsSensModel, .ctl)
    )$par.ini +
      0
    .jac <- .nlmixrNlsFunGrad(.x)
    .fd <- vapply(
      seq_along(.x),
      function(i) {
        .e <- replace(numeric(length(.x)), i, 1e-5)
        (.nlmixrNlsFunVal(.x + .e) - .nlmixrNlsFunVal(.x - .e)) / 2e-5
      },
      numeric(.n)
    )
    expect_equal(.jac, .fd, tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(nlsTbsScale(.x), exp(0.8 * mean(log(.d$DV))), tolerance = 1e-6)
  })

  test_that("nls: an untransformed endpoint is not scaled (#2576)", {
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
    expect_false(any(grepl("rx_tbsl_", suppressMessages(rxode2::rxNorm(.add$nlsSensModel$thetaGrad)))))
  })
})
