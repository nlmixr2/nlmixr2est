nmTest({
  # foceiControl(etaPolish=): the analytic gradient is exact only at the eta mode, but the
  # inner optimizer stops at its own tolerance.  "none" leaves the etas there; "newton1"
  # takes one exact-Hessian Newton step; "newton" iterates to round-off, so the objective
  # and the gradient are taken at the same eta.
  .ebePolishModel <- function() {
    ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; wtcl <- 0.4
      eta.cl ~ 0.08; eta.v ~ 0.02; add.sd <- 0.7; prop.sd <- 0.08 })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl; v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v; cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .ebePolishFit <- function(est, mode, tight = FALSE, ...) {
    ctl <- list(
      print = 0L,
      calcTables = FALSE,
      covMethod = "",
      fast = TRUE,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11),
      ...
    )
    if (!is.null(mode)) {
      ctl$etaPolish <- mode
    }
    if (tight) {
      ctl <- c(
        ctl,
        list(innerOpt = "trust", trustPolish = TRUE, trustFterm = 1e-15, trustMterm = 1e-15, maxInnerIterations = 2000L)
      )
    }
    suppressMessages(suppressWarnings(nlmixr2(.ebePolishModel, nlmixr2data::theo_sd, est, do.call(foceiControl, ctl))))
  }
  # gradient of the reported objective by Richardson extrapolation of central differences
  .ebePolishFd <- function(fit, nm) {
    th <- fit$theta
    cd <- function(n, h) {
      hh <- h * max(abs(th[[n]]), 1)
      up <- dn <- th[n]
      up[] <- th[[n]] + hh
      dn[] <- th[[n]] - hh
      (nlmixr2ObjGrad(fit, theta = up)$objective - nlmixr2ObjGrad(fit, theta = dn)$objective) / (2 * hh)
    }
    vapply(nm, function(n) (4 * cd(n, 5e-4) - cd(n, 1e-3)) / 3, numeric(1))
  }
  .ebePolishNm <- c("tcl", "tv", "add.sd")

  test_that("etaPolish control: default, validation, option", {
    withr::with_options(list(nlmixr2est.etaPolish = NULL), {
      for (.f in c("foceiControl", "agqControl", "laplaceControl")) {
        expect_identical(do.call(.f, list())$etaPolish, "newton")
      }
    })
    expect_identical(foceiControl(etaPolish = "newton1")$etaPolish, "newton1")
    expect_identical(agqControl(etaPolish = "newton")$etaPolish, "newton")
    expect_identical(laplaceControl(etaPolish = "newton1")$etaPolish, "newton1")
    withr::with_options(
      list(nlmixr2est.etaPolishCurvature = NULL),
      expect_true(foceiControl()$etaPolishCurvature)
    )
    expect_false(agqControl(etaPolishCurvature = FALSE)$etaPolishCurvature)
    expect_error(foceiControl(etaPolishCurvature = NA))
    expect_error(foceiControl(etaPolish = "chord"))
    withr::with_options(list(nlmixr2est.etaPolish = "newton1"), expect_identical(foceiControl()$etaPolish, "newton1"))
    # an explicit value survives the deparse even when the option default differs
    for (.m in c("none", "newton")) {
      .other <- if (.m == "none") "newton" else "none"
      withr::with_options(list(nlmixr2est.etaPolish = .other), {
        for (.f in c("foceiControl", "agqControl", "laplaceControl")) {
          .ctl <- do.call(.f, list(etaPolish = .m))
          expect_identical(eval(rxUiDeparse(.ctl, "ctl")[[3]])$etaPolish, .m)
        }
      })
    }
  })

  # AGQ (the FOCEI inner mode) and forward ll() (flaplace, the Laplace mode) polish too
  for (.est in c("agq", "flaplace")) {
    test_that(paste("etaPolish", .est, ": newton1 and newton polish the eta mode"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      ref <- nlmixr2ObjGrad(.ebePolishFit(.est, "newton", TRUE))
      non <- .ebePolishFit(.est, "none")
      nw1 <- .ebePolishFit(.est, "newton1")
      nw <- .ebePolishFit(.est, "newton")
      for (f in list(non, nw1, nw)) {
        expect_gt(f$env$nAnalyticGradDirect, 0L)
      }
      expect_true(is.integer(nw1$env$nEtaPolishRevert))
      dObj <- function(f) abs(nlmixr2ObjGrad(f)$objective - ref$objective)
      dGr <- function(f) {
        g <- nlmixr2ObjGrad(f)$gradient
        max(abs(g - ref$gradient) / pmax(abs(ref$gradient), 1))
      }
      # measured (objective / gradient vs tight inner): none agq 3e-5 / 2e-4, flaplace
      # 7e-8 / 3e-7; newton1 <= 4e-9 / 1e-8; newton <= 7e-12 / 3e-11
      expect_gt(dObj(non), 1e-8)
      expect_lt(dObj(nw1), 1e-7)
      expect_lt(dGr(nw1), 1e-6)
      expect_lt(dObj(nw), 1e-9)
      expect_lt(dGr(nw), 1e-8)
    })
  }

  .cases <- list(list(est = "focei", args = list()), list(est = "foce", args = list(foce = "nonmem")))
  for (.case in .cases) {
    test_that(paste("etaPolish", .case$est, ": default is newton; newton1 and newton polish the eta mode"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      withr::local_options(nlmixr2est.etaPolish = "none")
      fit <- function(mode, tight = FALSE) do.call(.ebePolishFit, c(list(.case$est, mode, tight), .case$args))
      def <- withr::with_options(list(nlmixr2est.etaPolish = NULL), nlmixr2ObjGrad(fit(NULL)))
      non <- nlmixr2ObjGrad(fit("none"))
      ref <- nlmixr2ObjGrad(fit("newton", TRUE)) # tight inner: the exact mode
      nw <- nlmixr2ObjGrad(fit("newton"))
      # "newton" is the default, bit for bit
      expect_identical(nw$objective, def$objective)
      expect_identical(nw$gradient, def$gradient)
      nw1 <- nlmixr2ObjGrad(fit("newton1"))
      dObj <- function(r) abs(r$objective - ref$objective)
      dGr <- function(r) max(abs(r$gradient - ref$gradient) / pmax(abs(ref$gradient), 1))
      # measured on theo (relative objective / gradient, default vs tight inner): none
      # 2e-7 / 2e-6 (FOCE 9e-7 / 1e-4), newton1 2e-11 / 5e-11 (3 etas: 4e-9 / 5e-9), newton
      # 4e-14 / 2e-13
      expect_gt(dObj(non), 1e-7)
      expect_lt(dObj(nw), 1e-8)
      expect_lt(dGr(nw), 1e-8)
      expect_lt(dObj(nw1), 1e-5)
      expect_lt(dGr(nw1), 1e-5)
      expect_lt(dObj(nw1), dObj(non))
      expect_lt(dGr(nw1), dGr(non))
    })
  }

  # FOCE+ refines its own inner mode and is not polished: the gradient must not take a
  # Newton step the objective never evaluated
  test_that("etaPolish leaves FOCE+ unchanged", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    non <- nlmixr2ObjGrad(.ebePolishFit("foce", "none", foce = "foce+"))
    for (.m in c("newton1", "newton")) {
      pol <- nlmixr2ObjGrad(.ebePolishFit("foce", .m, foce = "foce+"))
      expect_identical(pol$objective, non$objective)
      expect_identical(pol$gradient, non$gradient)
    }
  })

  test_that("etaPolish: the analytic gradient is the derivative of the reported objective", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    nm <- c("tcl", "add.sd")
    err <- function(mode) {
      f <- .ebePolishFit("focei", mode)
      g <- nlmixr2ObjGrad(f)$gradient[nm]
      fd <- .ebePolishFd(f, nm)
      max(abs(g - fd)) / max(abs(fd))
    }
    # the plain objective at an unpolished mode: its first-order error is not what the gradient differentiates
    eNone <- withr::with_options(list(nlmixr2est.objLagrangian = FALSE), err("none"))
    # the Lagrangian objective (the default here) is the objective the gradient is the derivative of
    eLag <- err("none")
    eOne <- err("newton1")
    eNew <- err("newton")
    # measured: none 4e-4, Lagrangian 7e-7, newton1 1e-9, newton 1e-9 (the finite difference's own noise)
    expect_gt(eNone, 1e-5)
    expect_lt(eLag, 1e-5)
    expect_lt(eOne, 1e-6)
    expect_lt(eNew, 1e-6)
  })
  # After the first evaluation the inner's end game is exact Newton from the warm start
  # (n1qn1 only where that Newton does not converge): same mode, so the final objective of a
  # short fit equals a tight inner's at the same estimates.
  for (.case in .cases) {
    test_that(paste("etaPolish newton:", .case$est, "warm exact Newton ends at the inner mode"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      dat <- nlmixr2data::theo_sd
      ctl <- list(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        maxOuterIterations = 3L,
        etaPolish = "newton",
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11)
      )
      ctl0 <- do.call(foceiControl, c(ctl, .case$args))
      f0 <- suppressMessages(suppressWarnings(nlmixr2(.ebePolishModel, dat, .case$est, ctl0)))
      # subjects whose n1qn1 the warm Newton replaced
      expect_gt(f0$env$nNewtonWarm[2], 0)
      expect_equal(length(f0$env$nNewtonWarm), 3L)
      tight <- list(
        maxOuterIterations = 0L,
        innerOpt = "trust",
        trustPolish = TRUE,
        trustFterm = 1e-15,
        trustMterm = 1e-15,
        maxInnerIterations = 2000L
      )
      ctl1 <- do.call(foceiControl, c(ctl[names(ctl) != "maxOuterIterations"], tight, .case$args))
      f1 <- suppressMessages(suppressWarnings(nlmixr2(f0, dat, .case$est, ctl1)))
      expect_equal(f1$theta, f0$theta)
      expect_lt(abs(f0$objective - f1$objective), 1e-7)
    })
  }

  # The curvature carry only steers the trust search; AGQ evaluates its nodes once, at the
  # polished eta.  Neither exists with etaPolish = "none".
  test_that("etaPolish: the inner search carries the polish curvature; AGQ nodes once", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    one <- function(est, ctl, mode, curv, ...) {
      c0 <- ctl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        sigdig = 4,
        maxOuterIterations = 3L,
        maxInnerIterations = 300L,
        etaPolish = mode,
        etaPolishCurvature = curv,
        ...
      )
      f <- suppressMessages(suppressWarnings(nlmixr2(.ebePolishModel, nlmixr2data::theo_sd, est, c0)))
      list(f = f, cv = f$env$nEtaPolishCurv, dn = f$env$nAgqNodesDeferred)
    }
    cases <- list(focei = list("focei", foceiControl), agq = list("agq", agqControl, nAGQ = 3))
    for (nm in names(cases)) {
      cs <- cases[[nm]]
      for (mode in c("newton1", "newton")) {
        a <- do.call(one, c(cs[1:2], list(mode = mode, curv = TRUE), cs[-(1:2)]))
        b <- do.call(one, c(cs[1:2], list(mode = mode, curv = FALSE), cs[-(1:2)]))
        lab <- paste(nm, mode)
        # (D set, model Hessians corrected): on, and only with the option
        # ("newton" replaces the search by exact Newton from the warm start: no model Hessian to correct)
        if (mode == "newton1") {
          # D is formed at the objective evaluations; only a finite-difference gradient leg applies
          # it (the analytic gradient and the objective never do: no dependence on the history)
          expect_gt(a$cv[1], 0, label = lab)
        }
        expect_equal(b$cv, c(0, 0), label = lab)
        # the model Hessian steers the search, not where it stops: the same fit to the inner tolerance
        expect_equal(a$f$objf, b$f$objf, tolerance = 1e-6, label = lab)
        # AGQ: innerOpt1's objective at the search's eta skips the nodes (the polish evaluates them)
        if (nm == "agq") {
          expect_gt(a$dn, 0, label = lab)
        } else {
          expect_equal(a$dn, 0, label = lab)
        }
      }
    }
    # etaPolish = "none": no polish, no carry, no deferral (the old inner)
    n <- one("agq", agqControl, "none", TRUE, nAGQ = 3)
    expect_null(n$cv)
    expect_null(n$dn)
  })

  # The polish, the carry and the deferred nodes do not depend on the thread count
  test_that("etaPolish newton: 1 and 4 threads give identical fits", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    fit <- function(est, ctl, cores, ...) {
      c0 <- ctl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        maxOuterIterations = 3L,
        etaPolish = "newton",
        rxControl = rxode2::rxControl(cores = cores),
        ...
      )
      suppressMessages(suppressWarnings(nlmixr2(.ebePolishModel, nlmixr2data::theo_sd, est, c0)))
    }
    for (cs in list(list("focei", foceiControl), list("agq", agqControl, nAGQ = 3))) {
      a <- do.call(fit, c(cs[1:2], list(cores = 1L), cs[-(1:2)]))
      b <- do.call(fit, c(cs[1:2], list(cores = 4L), cs[-(1:2)]))
      expect_identical(a$objf, b$objf, label = cs[[1]])
      expect_identical(a$theta, b$theta, label = cs[[1]])
      expect_identical(a$parHistData, b$parHistData, label = cs[[1]])
    }
  })
})
