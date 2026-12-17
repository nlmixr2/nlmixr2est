nmTest({
  # Shared model with one bounded parameter (td1 in [0, 1]).
  .logitModel <- function() {
    ini({
      tka   <- 0.45
      tcl   <- 1.0
      tv    <- 3.45
      td1   <- c(0, 0.5, 1)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v  ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv  + eta.v)
      d1 <- td1
      f(depot) <- d1
      linCmt() ~ add(add.sd)
    })
  }

  # Lower-bound-only model (tlag >= 0).
  .lowerModel <- function() {
    ini({
      tka    <- log(1.57)
      tcl    <- log(0.0615)
      tv     <- log(3.5)
      tlag   <- c(0, 0.5)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v  ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka  <- exp(tka + eta.ka)
      cl  <- exp(tcl + eta.cl)
      v   <- exp(tv  + eta.v)
      lag(depot) <- tlag
      linCmt() ~ add(add.sd)
    })
  }

  saemControlFast <- saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, nu = c(2, 2, 2))

  test_that("SAEM with logit-bounded param keeps estimate within bounds (#496)", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.logitModel, theo_sd, est = "saem", control = saemControlFast)
    ))
    # td1 should be in [0, 1] and named "td1" (not "rxBoundedTr.td1")
    expect_true("td1" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    td1Val <- fit$theta["td1"]
    expect_true(td1Val >= 0 && td1Val <= 1)
    expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
  })

  test_that("SAEM with lower-bound-only param (tlag >= 0) works", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.lowerModel, theo_sd, est = "saem", control = saemControlFast)
    ))
    expect_true("tlag" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    tlagVal <- fit$theta["tlag"]
    expect_true(tlagVal >= 0)
    expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
  })

  test_that("unbounded params are not transformed (regression)", {
    .unboundedModel <- function() {
      ini({
        tka   <- 0.45
        tcl   <- 1.0
        tv    <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v  ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv  + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.unboundedModel, theo_sd, est = "saem", control = saemControlFast)
    ))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    expect_true(all(c("tka", "tcl", "tv") %in% names(fit$theta)))
    expect_equal(.testBoundedTransform(), c(pre = FALSE, post = FALSE))
  })

  test_that("fit$ui is restored to original model after SAEM", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.logitModel, theo_sd, est = "saem", control = saemControlFast)
    ))
    .iniDf <- fit$ui$iniDf
    .thetaRows <- .iniDf[is.na(.iniDf$neta1), ]
    # Original param name restored
    expect_true("td1" %in% .thetaRows$name)
    expect_false(any(grepl("^rxBoundedTr\\.", .thetaRows$name)))
    # Original bounds restored
    .td1 <- .thetaRows[.thetaRows$name == "td1", ]
    expect_equal(.td1$lower, 0)
    expect_equal(.td1$upper, 1)
    expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
  })

  test_that("control$boundedTransform = FALSE disables the transform", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(
        .logitModel,
        theo_sd,
        est = "saem",
        control = saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, nu = c(2, 2, 2), boundedTransform = FALSE)
      )
    ))
    # Without the transform, td1 should still be named td1
    # (no rewriting happened) but may go out of bounds
    expect_true("td1" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    expect_equal(.testBoundedTransform(), c(pre = FALSE, post = FALSE))
  })

  test_that("fixed params are not transformed", {
    .m <- function() {
      ini({
        tka   <- 0.45
        tcl   <- 1.0
        tv    <- 3.45
        td1   <- fix(0, 0.5, 1)
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v  ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v  <- exp(tv  + eta.v)
        d1 <- td1
        f(depot) <- d1
        linCmt() ~ add(add.sd)
      })
    }
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.m, theo_sd, est = "saem", control = saemControlFast)
    ))
    expect_true("td1" %in% names(fit$theta))
    expect_equal(setNames(fit$theta["td1"], NULL), 0.5)
    expect_equal(.testBoundedTransform(), c(pre = FALSE, post = FALSE))
  })

  foceiControlFast <- foceiControl(print = 0, maxOuterIterations = 0L, outerOpt = "newuoa")

  test_that("FOCEI with logit-bounded param keeps estimate within bounds", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.logitModel, theo_sd, est = "focei", control = foceiControlFast)
    ))
    expect_true("td1" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    td1Val <- fit$theta["td1"]
    expect_true(td1Val >= 0 && td1Val <= 1)
    expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
  })

  test_that("uobyqa/newuoa write the natural-scale bounded theta into the fit's ui (issue 1140)", {
    for (.opt in c(if (requireNamespace("minqa", quietly = TRUE)) "uobyqa", "newuoa")) {
      fit <- suppressMessages(suppressWarnings(
        nlmixr(
          .logitModel,
          theo_sd,
          est = "focei",
          control = foceiControl(print = 0, maxOuterIterations = 0L, outerOpt = .opt)
        )
      ))
      expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
      .ini <- fit$ui$iniDf
      # held at its ini() value 0.5, which is 0 on the internal logit scale
      expect_equal(.ini$est[.ini$name == "td1"], 0.5)
      expect_equal(.ini$est[.ini$name == "td1"], unname(fit$theta["td1"]))
      expect_equal(c(.ini$lower[.ini$name == "td1"], .ini$upper[.ini$name == "td1"]), c(0, 1))
    }
  })

  test_that("uobyqa/newuoa write every bounded theta back on its natural scale, by name", {
    # three bound kinds in different theta positions, none at a value whose
    # internal scale equals its natural one
    .mixedBounds <- function() {
      ini({
        tka <- 0.45
        td1 <- c(0, 0.3, 1)
        tcl <- log(c(0, 2.7, 100))
        tv <- 3.45
        tlag <- c(0, 0.5)
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        f(depot) <- td1
        alag(depot) <- tlag
        linCmt() ~ add(add.sd)
      })
    }
    .want <- c(tka = 0.45, td1 = 0.3, tcl = log(2.7), tv = 3.45, tlag = 0.5)
    for (.opt in c(if (requireNamespace("minqa", quietly = TRUE)) "uobyqa", "newuoa")) {
      fit <- suppressMessages(suppressWarnings(
        nlmixr(
          .mixedBounds,
          theo_sd,
          est = "focei",
          control = foceiControl(print = 0, maxOuterIterations = 0L, outerOpt = .opt, covMethod = "")
        )
      ))
      .ini <- fit$ui$iniDf
      .got <- setNames(.ini$est[match(names(.want), .ini$name)], names(.want))
      expect_equal(.got, .want, tolerance = 1e-8, label = .opt)
      expect_equal(fit$theta[names(.want)], .want, tolerance = 1e-8, label = .opt)
    }
  })

  test_that("FOCEI with boundedTransform = FALSE disables the transform", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(
        .logitModel,
        theo_sd,
        est = "focei",
        control = foceiControl(print = 0, maxOuterIterations = 0L, outerOpt = "newuoa", boundedTransform = FALSE)
      )
    ))
    expect_true("td1" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    expect_equal(.testBoundedTransform(), c(pre = FALSE, post = FALSE))
  })

  test_that("SAEM bounded-param covariance is renamed and Jacobian-corrected (#cov)", {
    # Upper-bounded structural theta without an eta (a mu-referenced one is held
    # in the M-step, #1797): tcl <- log(c(0, 2.7, 100)) -> upper_exp
    .boundedModel <- function() {
      ini({ tka <- 0.45; tcl <- log(c(0, 2.7, 100)); tv <- 3.45
        eta.ka ~ 0.6; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl)
        v <- exp(tv + eta.v); linCmt() ~ add(add.sd) })
    }
    .ctl <- function(bt) saemControl(print = 0, nBurn = 200, nEm = 100, seed = 42, boundedTransform = bt)
    .testSeed(42)
    fitF <- suppressMessages(suppressWarnings(
      nlmixr(.boundedModel, theo_sd, est = "saem", control = .ctl(FALSE))
    ))
    .testSeed(42)
    fitT <- suppressMessages(suppressWarnings(
      nlmixr(.boundedModel, theo_sd, est = "saem", control = .ctl(TRUE))
    ))
    # names: the internal rxBoundedTr.* name must not leak into $cov
    expect_false(any(grepl("^rxBoundedTr\\.", rownames(fitT$cov))))
    expect_true("tcl" %in% rownames(fitT$cov))
    # the reported SE must be self-consistent with the (renamed) covariance
    expect_equal(unname(fitT$parFixedDf["tcl", "SE"]), sqrt(diag(fitT$cov))[["tcl"]], tolerance = 1e-6)
    # Jacobian-corrected: the natural-scale SE agrees with the untransformed fit
    # (would be off by ~1/|d(hi-exp(x))/dx| ~ 3.5x without the Jacobian)
    expect_equal(unname(fitT$parFixedDf["tcl", "SE"]), unname(fitF$parFixedDf["tcl", "SE"]), tolerance = 0.2)
    expect_equal(.testBoundedTransform(), c(pre = TRUE, post = TRUE))
  })

  test_that("boundedTransform arg wired into all 8 control functions", {
    expect_true(saemControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(foceiControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(n1qn1Control(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(uobyqaControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(newuoaControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(nlmControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(nlsControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(optimControl(boundedTransform = FALSE)$boundedTransform == FALSE)
    expect_true(saemControl()$boundedTransform)
    expect_true(foceiControl()$boundedTransform)
    expect_true(n1qn1Control()$boundedTransform)
  })

  # Model where tka is bounded AND mu-referenced via exp(tka + eta.ka).
  # The bounded transform rewrites the internal parameter, but the final
  # fit should retain the original interface without emitting a spurious
  # "performance degraded" warning when encoded mu-referencing is preserved.
  .muRefBoundedModel <- function() {
    ini({
      tka    <- c(-5, 0.45, 5)
      tcl    <- 1.0
      tv     <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v  ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v  <- exp(tv  + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  test_that("bounded mu-ref rewrite preserves runInfo and public theta names", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr(.muRefBoundedModel, theo_sd, est = "saem", control = saemControlFast)
    ))
    expect_true("tka" %in% names(fit$theta))
    expect_false(any(grepl("^rxBoundedTr\\.", names(fit$theta))))
    expect_false(any(grepl("performance degraded", fit$runInfo, fixed = TRUE)))
  })

  test_that("bounded mu-ref state does not leak into later expit models", {
    suppressMessages(suppressWarnings(
      nlmixr(.muRefBoundedModel, theo_sd, est = "saem", control = saemControlFast)
    ))

    .plainExpitModel <- function() {
      ini({
        E0 <- 0.5
        Em <- 0.5
        E50 <- 2
        g <- fix(2)
      })
      model({
        v <- E0 + Em * time^g / (E50^g + time^g) + wt
        p <- expit(v)
        ll(bin) ~ DV * v - log(1 + exp(v))
      })
    }

    expect_error(suppressMessages(.plainExpitModel()), NA)
    expect_s3_class(suppressMessages(.plainExpitModel()), "rxUi")
    expect_false(nlmixr2global$transformMu)
  })

  test_that("iov + bounded transformation doesn't break", {
    theo_iov <- nlmixr2data::theo_md
    theo_iov$occ <- 1
    theo_iov$occ[theo_iov$TIME >= 144] <- 2

    one.cmt.iov <- function() {
      ini({
        tka <- 0.45 # Log Ka
        tcl <- log(c(0, 2.7, 100)) # Log Cl
        tv <- 3.45; label("log V")
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        iov.cl ~ 0.1 | occ
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + iov.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }

    expect_error(.nlmixr(one.cmt.iov, theo_iov, est = "saem", control = saemControlFast), NA)
  })

  test_that("bounded + iov + mu2", {
    # mu2-referencing
    theo_iov <- nlmixr2data::theo_md
    theo_iov$occ <- 1
    theo_iov$occ[theo_iov$TIME >= 144] <- 2

    # This becomes non mu-refereneced
    one.cmt.iov.mu2 <- function() {
      ini({
        tka <- log(1.57); label("Ka")
        tcl <- log(c(0, 2.7, 100)) ; label("Cl")
        tv <- log(31.5); label("V")
        covwt <- 0.01
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        iov.cl ~ 0.1 | occ
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + log(WT/70)*covwt + iov.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }

    fit <- nlmixr(one.cmt.iov.mu2, theo_iov, est = "saem", control = saemControlFast)
    expect_true(inherits(fit, "nlmixr2FitCore"))
    expect_false(any(grepl("performance degraded", fit$runInfo, fixed = TRUE)))
    expect_false(any(grepl("rx.iov.cl.2", fit$runInfo, fixed = TRUE)))

    one.cmt.iov.mu2 <- function() {
      ini({
        tka <- log(c(0.01, 1.57, 4)); label("Ka")
        tcl <- log(2.7) ; label("Cl")
        tv <- log(31.5); label("V")
        covwt <- 0.01
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        iov.cl ~ 0.1 | occ
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + log(WT/70)*covwt + iov.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }

    fit <- nlmixr(one.cmt.iov.mu2, theo_iov, est = "saem", control = saemControlFast)
    expect_true(inherits(fit, "nlmixr2FitCore"))
    expect_false(any(grepl("performance degraded", fit$runInfo, fixed = TRUE)))
    expect_false(any(grepl("rx.iov.cl.2", fit$runInfo, fixed = TRUE)))
  })
})
