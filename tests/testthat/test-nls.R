nmTest({
  test_that("ui$nlsParNameFun numbers the THETAs as the nls model does (issue 1140)", {
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- fix(1)
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.mod)
    # the nls model estimates tka and tv as THETA[1] and THETA[2]
    expect_identical(
      vapply(.uiGetNlsTheta(.ui), deparse1, character(1)),
      c("tka <- THETA[1]", "tcl <- 1", "tv <- THETA[2]")
    )
    .f <- .ui$nlsParNameFun
    expect_identical(names(formals(.f)), c("tka", "tv"))
    # its arguments are those thetas, in that order
    expect_identical(.f(0.1, 3), c(`THETA[1]` = 0.1, `THETA[2]` = 3))
  })

  test_that("nls declares the model covariates in its params() (issue 1140)", {
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        cl.wt <- 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + cl.wt * log(WT / 70))
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .ui <- rxode2::rxode2(.mod)
    expect_identical(.ui$nlsParams, "params(THETA[1], THETA[2], THETA[3], THETA[4], DV, WT)")
    skip_on_cran()
    # the covariate reaches the solve: nls and nlm agree on the estimates
    .d <- nlmixr2data::theo_sd
    .ctl <- nlsControl(print = 0L)
    .fit <- .nlmixr(.mod, .d, est = "nls", control = .ctl)
    .nlm <- .nlmixr(.mod, .d, est = "nlm", control = nlmControl(print = 0L))
    expect_equal(unname(.fit$theta[1:4]), unname(.nlm$theta[1:4]), tolerance = 1e-3)
  })

  test_that("nls solves its first evaluation at an all-zero start", {
    one.cmt0 <- function() {
      ini({
        tka <- 0
        tcl <- 0
        tv <- 0
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    # scaleTo = 0 leaves the start unshifted, so the first parameter vector is all zeros
    .ctl <- nlsControl(print = 0L, scaleTo = 0)
    fit0 <- .nlmixr(one.cmt0, theo_sd, est = "nls", control = .ctl)
    fitE <- .nlmixr(ini(one.cmt0, tka = 1e-10, tcl = 1e-10, tv = 1e-10), theo_sd, est = "nls", control = .ctl)
    expect_equal(fit0$objf, fitE$objf)
    # both stop at the optimum (a restart with ftol = ptol = gtol = 1e-14 ends at the same point,
    # 1.4e-5 from the 1e-10 start's estimate and 2e-6 from the zero start's); the objective is flat there
    expect_equal(fit0$theta, fitE$theta, tolerance = 1e-4)
  })

  test_that("nls supports interp", {
    one.cmt <- function() {
      ini({
        tka <- fix(0.45)
        tcl <- log(c(0, 2.7, 100))
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl) + wt
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }

    f <- one.cmt()

    expect_false(grepl("linear\\(wt\\)", rxode2::rxNorm(f$nlsRxModel$predOnly)))

    one.cmt <- function() {
      ini({
        tka <- fix(0.45)
        tcl <- log(c(0, 2.7, 100))
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        linear(wt)
        ka <- exp(tka)
        cl <- exp(tcl) + wt
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }

    f <- one.cmt()

    expect_true(grepl("linear\\(wt\\)", rxode2::rxNorm(f$nlsRxModel$predOnly)))
  })

  test_that("nls all 1 issue", {
    pheno <- function() {
      ini({
        tcl <- log(1) # typical value of clearance
        tv <-  log(1)   # typical value of volume
        add.err <- 0.1    # residual variability
      })
      model({
        cl <- exp(tcl ) # individual value of clearance
        v <- exp(tv)    # individual value of volume
        ke <- cl / v            # elimination rate constant
        d/dt(A1) = - ke * A1    # model differential equation
        cp = A1 / v             # concentration in plasma
        cp ~ add(add.err)       # define error model
      })
    }

    expect_error(.nlmixr(pheno, nlmixr2data::pheno_sd, est = "nls", nlsControl(algorithm = "LM", print = 0L)), NA)
  })

  test_that("nls makes sense", {
    d <- nlmixr2data::theo_sd

    d <- d[d$AMT != 0 | d$DV != 0, ]

    one.cmt <- function() {
      ini({
        tka <- fix(0.45)
        tcl <- log(c(0, 2.7, 100))
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }

    fit1 <- .nlmixr(one.cmt, d, est = "nls", list(print = 0L))

    expect_true(inherits(fit1, "nlmixr2.nls"))

    fit1 <- .nlmixr(one.cmt, d, est = "nls", nlsControl(solveType = "fun", print = 0L))

    Treated <- Puromycin[Puromycin$state == "treated", ]
    names(Treated) <- gsub("rate", "DV", gsub("conc", "time", names(Treated)))
    Treated$ID <- 1

    f <- function() {
      ini({
        Vm <- 200
        K <- 0.1
        prop.sd <- 0.1
      })
      model({
        pred <- (Vm * time)/(K + time)
        pred ~ prop(prop.sd)
      })
    }

    fit1 <- .nlmixr(f, Treated, est = "nls", control = nlsControl(algorithm = "default", print = 0L))

    expect_true(inherits(fit1, "nlmixr2.nls"))
  })

  test_that("the nls covariance is the least-squares one, sigma^2 (J'J)^-1 (issue 1140)", {
    .treated <- Puromycin[Puromycin$state == "treated", ]
    names(.treated) <- gsub("rate", "DV", gsub("conc", "time", names(.treated)))
    .treated$ID <- 1
    .mm <- function() {
      ini({
        Vm <- 200
        K <- 0.1
        add.sd <- 10
      })
      model({
        pred <- (Vm * time) / (K + time)
        pred ~ add(add.sd)
      })
    }
    .ref <- stats::nls(DV ~ Vm * time / (K + time), data = .treated, start = list(Vm = 200, K = 0.1))
    for (.alg in c("LM", "default")) {
      .fit <- .nlmixr(.mm, .treated, est = "nls", control = nlsControl(print = 0L, algorithm = .alg))
      # vcov() of the nls (or nls.lm) fit, on the parameters it estimated,
      # sigma^2 (J'J)^-1 with sigma^2 = RSS / (n - p)
      expect_equal(unname(.fit$nls$cov.scaled), unname(stats::vcov(.fit$nls)), tolerance = 1e-8, info = .alg)
      # the standard errors of stats::nls() on the natural parameters
      expect_equal(unname(.fit$theta[c("Vm", "K")]), unname(coef(.ref)), tolerance = 1e-5, info = .alg)
      expect_equal(unname(sqrt(diag(.fit$cov))), unname(sqrt(diag(stats::vcov(.ref)))), tolerance = 1e-4, info = .alg)
      # the residual SD is sigma() of the nls fit, sqrt(RSS / (n - p))
      expect_equal(.fit$theta[["add.sd"]], stats::sigma(.ref), tolerance = 1e-5, info = .alg)
      # -2 log-likelihood at the ML residual variance RSS / n (the objective
      # leaves out n log(2 pi)), whichever algorithm
      expect_equal(
        .fit$objective + nrow(.treated) * log(2 * pi),
        -2 * as.numeric(stats::logLik(.ref)),
        tolerance = 1e-6,
        info = .alg
      )
    }
  })

  test_that("nls has no covariance without residual degrees of freedom (issue 1140)", {
    .treated <- Puromycin[Puromycin$state == "treated", ][c(1, 7), ]
    names(.treated) <- gsub("rate", "DV", gsub("conc", "time", names(.treated)))
    .treated$ID <- 1
    .mm <- function() {
      ini({
        Vm <- 200
        K <- 0.1
        add.sd <- 10
      })
      model({
        pred <- (Vm * time) / (K + time)
        pred ~ add(add.sd)
      })
    }
    # two observations, two parameters: sigma^2 = RSS / (n - p) does not exist
    for (.alg in c("LM", "port")) {
      .fit <- .nlmixr(.mm, .treated, est = "nls", control = nlsControl(print = 0L, algorithm = .alg))
      expect_identical(.fit$covMethod, "failed", info = .alg)
      expect_null(.fit$cov, info = .alg)
      # with no n - p the residual SD falls back to sqrt(RSS / n)
      expect_true(is.finite(.fit$theta[["add.sd"]]), info = .alg)
      expect_true(
        "0 residual degrees of freedom; covariance step failed" %in% .fit$runInfo,
        info = .alg
      )
      # the failed step is the only thing said about the covariance
      expect_false(any(grepl("proper form", .fit$runInfo, fixed = TRUE)), info = .alg)
    }
  })

  test_that("an nls covariance that is not usable is reported on one line", {
    .treated <- Puromycin[Puromycin$state == "treated", ]
    names(.treated) <- gsub("rate", "DV", gsub("conc", "time", names(.treated)))
    .treated$ID <- 1
    .mm <- function() {
      ini({
        Vm <- 200
        K <- 0.1
        add.sd <- 10
      })
      model({
        pred <- (Vm * time) / (K + time)
        pred ~ add(add.sd)
      })
    }
    local_mocked_bindings(.covGuard = function(x) list(ok = FALSE, cov = NULL, reason = paste("is", strrep("x", 80))))
    .fit <- .covSite(
      ".nlmFinalizeList",
      .nlmixr(.mm, .treated, est = "nls", control = nlsControl(print = 0L, algorithm = "default"))
    )
    expect_identical(.fit$covMethod, "failed")
    .w <- paste0("\"nls\" is ", strrep("x", 62), "...")
    expect_true(.w %in% .fit$runInfo)
    expect_false(any(grepl("proper form", .fit$runInfo, fixed = TRUE)))
    expect_identical(cli::ansi_nchar(.w, type = "width"), .covWarnWidth)
  })

  test_that("nls fits a delay() model with its past() pre-history", {
    # y' = -k*delay(y, 1), with the history y = a before time 0
    dde <- function() {
      ini({
        tk <- log(0.3)
        ta <- log(2)
        add.sd <- 0.05
      })
      model({
        k <- exp(tk)
        a <- exp(ta)
        y(0) <- a
        d/dt(y) <- -k * delay(y, 1)
        past(y, 1) <- a
        y ~ add(add.sd)
      })
    }
    ui <- rxode2::rxode2(dde)
    .past <- "^(past\\([^)]*\\))=.*$"
    .lines <- strsplit(rxode2::rxNorm(suppressMessages(ui$nlsRxModel)$predOnly), "\n")[[1]]
    expect_equal(sub(.past, "\\1", grep(.past, .lines, value = TRUE)), "past(y,1)")
    .sens <- suppressMessages(ui$nlsSensModel)
    .lines <- strsplit(rxode2::rxNorm(.sens$predOnly), "\n")[[1]]
    expect_equal(sub(.past, "\\1", grep(.past, .lines, value = TRUE)), "past(y,1)")
    # the history depends on ta (THETA[2]) only, so only its sensitivity has one
    .lines <- strsplit(rxode2::rxNorm(.sens$thetaGrad), "\n")[[1]]
    expect_equal(
      sub(.past, "\\1", grep(.past, .lines, value = TRUE)),
      c("past(y,1)", "past(rx__sens_y_BY_THETA_2___,1)")
    )

    .dat <- rxode2::rxWithSeed(42, {
      .s <- rxode2::rxSolve(
        rxode2::rxode2("k=0.3\na=2\ny(0)<-a\nd/dt(y)<- -k*delay(y,1)\npast(y,1)<-a\n"),
        rxode2::et(seq(0.5, 5, by = 0.5)),
        atol = 1e-9,
        rtol = 1e-9
      )
      data.frame(
        ID = rep(1:4, each = nrow(.s)),
        TIME = rep(.s$time, 4),
        DV = rep(.s$y, 4) + stats::rnorm(4 * nrow(.s), 0, 0.05)
      )
    })
    .nlm <- .nlmixr(dde, .dat, est = "nlm", control = nlmControl(print = 0L, calcTables = FALSE))
    for (.st in c("grad", "fun")) {
      .fit <- .nlmixr(dde, .dat, est = "nls", control = nlsControl(print = 0L, solveType = .st))
      # the residuals nls minimized are those of the fitted model (its table);
      # without the past() lines they were those of another history
      expect_equal(unname(.fit$nls$fvec), .fit$IRES, tolerance = 1e-4)
      # least squares and the nlm maximum likelihood share the optimum
      expect_equal(.fit$theta[c("tk", "ta")], .nlm$theta[c("tk", "ta")], tolerance = 1e-3)
    }
  })

  test_that("nls solveType='fun' fits a model that uses lag()", {
    lagMod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1.0
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        c0 <- central / v
        cp <- 0.5 * c0 + 0.5 * lag(c0)
        cp ~ add(add.sd)
      })
    }
    # the objective-only model defines the lag()-referenced c0
    .lines <- strsplit(rxode2::rxNorm(suppressMessages(rxode2::rxode2(lagMod)$nlsRxModel)$predOnly), "\n")[[1]]
    # c0 = central / v, with 1 / v either inline or as a shared sub-expression (rx_expr_N)
    .c0 <- grep("^c0=", .lines, value = TRUE)
    .fac <- sub("^c0=(.*)\\*central;$", "\\1", .c0)
    expect_true(.fac == "exp(-THETA[3])" || any(.lines == paste0(.fac, "~exp(-THETA[3]);")))

    .m <- rxode2::rxode2(
      "ka=exp(tka)\ncl=exp(tcl)\nv=exp(tv)\nd/dt(depot)=-ka*depot\nd/dt(central)=ka*depot-cl/v*central\nc0=central/v\ncp=0.5*c0+0.5*lag(c0)\n"
    )
    .ev <- rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(seq(0.5, 24, by = 1.5))
    .s <- rxode2::rxSolve(.m, .ev, params = c(tka = 0.6, tcl = 1.1, tv = 3.6), returnType = "data.frame")
    .dat <- rxode2::rxWithSeed(1234, {
      .d <- rbind(
        data.frame(ID = 1:4, TIME = 0, DV = NA, AMT = 320, EVID = 1),
        data.frame(
          ID = rep(1:4, each = nrow(.s)),
          TIME = rep(.s$time, 4),
          DV = rep(.s$cp, 4) + stats::rnorm(4 * nrow(.s), 0, 0.3),
          AMT = 0,
          EVID = 0
        )
      )
      .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    })
    .fit <- .nlmixr(lagMod, .dat, est = "nls", control = nlsControl(print = 0L, solveType = "fun"))
    # the residuals nls minimized are those of the model at its estimates
    .ref <- rxode2::rxSolve(.m, .dat, params = .fit$theta[c("tka", "tcl", "tv")], returnType = "data.frame")
    expect_equal(unname(.fit$nls$fvec), .dat$DV[.dat$EVID == 0] - .ref$cp, tolerance = 1e-5)
  })
})
