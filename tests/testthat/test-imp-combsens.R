# Where imp/impmap's theta-sensitivity columns live (#958, #1704).
#
# est="imp"/"impmap" update their non-mu structural + residual-error thetas by
# a Newton step whose score/Hessian needs d(f)/d(theta) and d(V)/d(theta) at
# every E-step sample.  impmapControl(combSens=TRUE) carries those columns on
# the inner model, and impEStep (src/imp.cpp) harvests them from each sample's
# inner solve.  combSens=FALSE solves a separate model without the eta
# sensitivities, once per sample, for both the weight and the harvest.  The
# default (NULL) picks FALSE for untransformed Gaussian endpoints.
#
# These tests assert the MECHANISM is used (the harvest counter moves), not
# just that results look plausible -- a wrong wiring could still converge to
# something.
nmTest({
  .harvestN <- function() .odeSwapInfo()$impThetaSensHarvestN

  # tv is a non-mu STRUCTURAL theta (an ODE-state sensitivity, not just an
  # algebraic one); add.sd is a non-mu SIGMA theta.  Both get d(f)/d(theta) /
  # d(V)/d(theta) columns, exercising the full harvested M-step gradient.
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }

  # The same model as ODEs: with combSens=FALSE only a non-linCmt() model
  # harvests from the E-step's theta-sensitivity solve (#1941).
  .modOde <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.ka ~ 0.6; eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("combSens=NULL picks the separate model only for untransformed Gaussian endpoints", {
    expect_null(impmapControl()$combSens)
    .ui <- rxode2::rxode2(.mod)
    .idx <- as.integer(.impmapEstTheta(.ui)$all - 1L)
    .auto <- function(ui) .impmapResolveCombSens(NULL, ui, .idx, .impmapThetaSensDensityOk(ui))
    expect_false(.auto(.ui))
    expect_true(.impmapResolveCombSens(TRUE, .ui, .idx, TRUE))
    expect_false(.impmapResolveCombSens(TRUE, .ui, integer(0), TRUE))
    # a log-density (dnorm()), transformed (lnorm()) or ar() endpoint keeps the
    # fused build: the separate model does not score the inner model's density
    .dn <- rxode2::rxode2(.mod) |> rxode2::model(linCmt() ~ add(add.sd) + dnorm())
    expect_true(.auto(.dn))
    .ln <- rxode2::rxode2(.mod) |> rxode2::model(linCmt() ~ lnorm(add.sd))
    expect_true(.auto(.ln))
    .ar <- rxode2::rxode2(function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
        phi <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        cp <- linCmt()
        cp ~ add(add.sd) + ar(phi)
      })
    })
    expect_false(.impmapThetaSensDensityOk(.ar))
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .f <- suppressWarnings(
      nlmixr2(
        .modOde,
        nlmixr2data::theo_sd,
        "imp",
        impControl(print = 0L, nIter = 5L, isample = 50L, calcTables = FALSE)
      )
    )
    expect_false(.f$control$combSens)
    # the E-step harvested from its own theta-sensitivity solves (#1704)
    expect_true(.harvestN() > .n0)
    # ... through the separate theta-sensitivity peer, not the fused build
    # (the fit's own captured layout; the global registry is re-registered after)
    expect_true("thetaSens" %in% .f$env$odeSwapInfo$models$name)
    # the user's NULL is kept, so the control re-resolves on another model
    expect_true(is.na(.f$control$combSensUser))
    expect_false(grepl("combSens", paste(deparse(rxUiDeparse(.f$control, "ctl")), collapse = "")))
  })

  test_that("ar(), delay() and interaction=FALSE keep the weights off the separate model", {
    # model() line(s) of .modOde's endpoint and center replaced
    .with <- function(center, end, extra = "") {
      rxode2::rxode2(eval(parse(text = paste0(
        "function() {
          ini({
            tka <- 0.45; tcl <- 1; tv <- 3.45; trho <- 0.2
            eta.cl ~ 0.1; eta.v ~ 0.05
            add.sd <- 0.7
          })
          model({
            ka <- exp(tka)
            cl <- exp(tcl + eta.cl)
            v <- exp(tv + eta.v)
            rho <- expit(trho)
            d / dt(depot) <- -ka * depot
            d / dt(center) <- ka * depot - cl / v * ", center, "\n", extra, "
            cp <- center / v
            cp ~ ", end, "
          })
        }"
      ))))
    }
    .plain <- .with("center", "add(add.sd)")
    expect_true(.impmapThetaSensDensityOk(.plain))
    # a modeled correlation is not an `ar` row of $iniDf
    .ar <- .with("center", "add(add.sd) + ar(rho)")
    expect_false("ar" %in% .ar$iniDf$err)
    expect_false(.impmapThetaSensDensityOk(.ar))
    .past <- .with("delay(center, 1.5)", "add(add.sd)", "past(center, 1.5) <- 20 * exp(eta.v)")
    expect_false(.impmapThetaSensDensityOk(.past))

    .fit <- function(ui, ...) {
      rxode2::rxSetSeed(42)
      suppressWarnings(suppressMessages(nlmixr2(
        ui,
        nlmixr2data::theo_sd,
        "imp",
        impControl(print = 0L, nIter = 3L, isample = 100L, covMethod = "", calcTables = FALSE, ...)
      )))
    }
    .auto <- .fit(.ar)
    expect_true(.auto$control$combSens)
    expect_equal(.auto$objf, .fit(.ar, combSens = TRUE)$objf)
    # asked for, the separate model gives the M-step columns but not the weights
    expect_false(.fit(.ar, combSens = FALSE)$control$impThetaSensDensity)
    expect_true(.fit(.plain)$control$impThetaSensDensity)
    expect_false(.fit(.plain, interaction = FALSE)$control$impThetaSensDensity)
  })

  test_that("an ITS control keeps the user's combSens=NULL through re-validation", {
    .ctl <- itsControl()
    .ctl$combSens <- FALSE
    .ctl$combSensUser <- NA
    .its <- getValidNlmixrCtl.its(list(.ctl))
    expect_true(is.na(.its$combSensUser))
    .imp <- suppressMessages(.itsControlRestoreSampling(.ctl, "impmap"))
    expect_true(is.na(.imp$combSensUser))
  })

  test_that("imp harvests theta-sensitivities from the E-step's own inner solve", {
    .d <- nlmixr2data::theo_sd
    .ff <- suppressWarnings(nlmixr2(.mod, .d, "focei", foceiControl(print = 0L, covMethod = "")))
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .fh <- suppressWarnings(
      nlmixr2(.mod, .d, "imp", impControl(print = 0L, nIter = 30L, isample = 300L, combSens = TRUE))
    )
    expect_true(inherits(.fh, "nlmixr2FitCore"))
    # the mechanism actually ran (not just "results look fine")
    expect_true(.harvestN() > .n0)
    # combSens builds ONE fused model -- no separate thetaSens peer registered
    .info <- .odeSwapInfo()
    expect_false("thetaSens" %in% .info$models$name)
    # the structural theta (tv) and sigma theta (add.sd) went through the
    # harvested M-step gradient and converged near FOCEI
    expect_equal(unname(fixef(.fh)["tv"]), unname(fixef(.ff)["tv"]), tolerance = 0.03)
    expect_equal(unname(fixef(.fh)["add.sd"]), unname(fixef(.ff)["add.sd"]), tolerance = 0.05)

    # sir=TRUE disables harvesting (impOuter's harvestSens gate is off under
    # any sir=TRUE), so the M-step falls back to the un-fused solve-based read
    # against the SAME fused inner model.  The two paths read the same
    # per-sample f/V/d(f)/d(theta)/d(V)/d(theta) off the same ODE system, just
    # at different points in the loop, so they should land in the same
    # neighborhood (not bit-identical: an EM run this long accumulates its own
    # floating-point path noise regardless of harvesting, plus sir=TRUE's own
    # RNG draws are not exactly the same sequence).
    .n1 <- .harvestN()
    rxode2::rxSetSeed(42)
    .fs <- suppressWarnings(
      nlmixr2(
        .mod,
        .d,
        "imp",
        impControl(
          print = 0L,
          nIter = 30L,
          isample = 300L,
          sir = TRUE,
          sirSample = 300L,
          combSens = TRUE
        )
      )
    )
    expect_true(inherits(.fs, "nlmixr2FitCore"))
    # the fallback path harvested nothing new
    expect_equal(.harvestN(), .n1)
    expect_equal(unname(fixef(.fh)), unname(fixef(.fs)), tolerance = 0.02)
  })

  test_that("impmap (MAP search) harvests theta-sensitivities the same way", {
    .d <- nlmixr2data::theo_sd
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .fh <- suppressWarnings(
      nlmixr2(.mod, .d, "impmap", impmapControl(print = 0L, nIter = 10L, isample = 50L, combSens = TRUE))
    )
    expect_true(inherits(.fh, "nlmixr2FitCore"))
    expect_true(.harvestN() > .n0)
  })

  test_that("combSens=FALSE harvests from the theta-sensitivity model's own solve", {
    .d <- nlmixr2data::theo_sd
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .f <- suppressWarnings(
      nlmixr2(.modOde, .d, "imp", impControl(print = 0L, nIter = 5L, isample = 50L, combSens = FALSE))
    )
    expect_true(inherits(.f, "nlmixr2FitCore"))
    # no fused build: the E-step harvests from its own solve of the separate
    # thetaSens model, which needs that model loaded (#1704)
    expect_true(.harvestN() > .n0)
  })

  test_that("combSens=FALSE on linCmt() re-solves in the M-step instead of harvesting", {
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .f <- suppressWarnings(
      nlmixr2(.mod, nlmixr2data::theo_sd, "imp", impControl(print = 0L, nIter = 5L, isample = 50L, combSens = FALSE))
    )
    expect_true(inherits(.f, "nlmixr2FitCore"))
    expect_false(.f$control$combSens)
    # the parallel E-step harvest is not thread-count reproducible here (#1941)
    expect_equal(.harvestN(), .n0)
  })

  test_that("no non-mu thetas: combSens has nothing to fuse, harvest counter unmoved", {
    # every theta here is mu-referenced (or fixed), so impmap has nothing to
    # differentiate -- combSens should resolve to off (nothing to fuse) even
    # though it defaults on, and the harvest counter must not move.
    mmu <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- fix(3.45)
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- fix(0.7)
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .d <- nlmixr2data::theo_sd
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .f <- suppressWarnings(
      nlmixr2(mmu, .d, "imp", impControl(print = 0L, nIter = 5L, isample = 50L))
    )
    expect_true(inherits(.f, "nlmixr2FitCore"))
    expect_equal(.harvestN(), .n0)
  })

  test_that("mixture (Nmix>1): harvested and solve-based M-steps agree on the expanded pseudo-subject mapping", {
    # impEStep/impOuter index a mixture's expanded pseudo-subjects as
    # id = i + j*nsub (j = 0-based component).  outSens is sized/filled by
    # that SAME id, so a wrong offset here would misalign a component's
    # samples against another component's zk weights -- this model has THREE
    # non-mu thetas that are not eta-linked (tka, p1, add.sd all lack a `+eta`
    # term), so d(f)/d(theta) actually differs across the two mixture
    # components' branches, not just a shared constant.
    .mkg <- function(cl0, ids) {
      ka <- 1.5
      v <- 8
      do.call(
        rbind,
        lapply(ids, function(id) {
          cli <- cl0 * exp(stats::rnorm(1, 0, 0.2))
          tt <- c(0.5, 2, 6, 12)
          cp <- (100 * ka / (v * (ka - cli / v))) * (exp(-cli / v * tt) - exp(-ka * tt))
          cp <- pmax(cp, 1e-3) * exp(stats::rnorm(length(tt), 0, 0.1))
          rbind(
            data.frame(id = id, time = 0, dv = NA_real_, amt = 100, evid = 1, cmt = "depot"),
            data.frame(id = id, time = tt, dv = cp, amt = 0, evid = 0, cmt = "cen")
          )
        })
      )
    }
    .testSeed(11)
    rxode2::rxSetSeed(11)
    .d <- rbind(.mkg(3.0, 1:6), .mkg(9.0, 7:12))
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    mmix <- function() {
      ini({
        tka <- log(1.5); tcl1 <- log(2.5); tcl2 <- log(8); tv <- log(8)
        p1 <- 0.5
        eta.cl ~ 0.2
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(cen) <- ka * depot - cl / v * cen
        cp <- cen / v
        cp ~ add(add.sd)
      })
    }
    .n0 <- .harvestN()
    rxode2::rxSetSeed(42)
    .fh <- suppressWarnings(
      nlmixr2(mmix, .d, "impmap", impmapControl(print = 0L, nIter = 8L, isample = 40L, combSens = TRUE))
    )
    expect_true(inherits(.fh, "nlmixr2FitCore"))
    expect_true(all(is.finite(fixef(.fh))))
    expect_true(.harvestN() > .n0)

    # A separate theta model must not leave its event callbacks on the inner solves.
    rxode2::rxSetSeed(42)
    .fs <- suppressWarnings(
      nlmixr2(mmix, .d, "impmap", impmapControl(print = 0L, nIter = 8L, isample = 40L, combSens = FALSE))
    )
    expect_true(inherits(.fs, "nlmixr2FitCore"))
    expect_true(is.finite(as.numeric(.fs$objf)))
    # A misaligned i+j*nsub mapping would scramble which component's samples
    # feed which component's Newton step -- the two components' clearances
    # (tcl1 low, tcl2 high) would no longer track between the harvested and
    # solve-based runs even though both start from the same seed/data.  Not
    # bit-identical (the two builds' ODE integrator paths differ slightly);
    # a loose tolerance is enough to catch a scrambled mapping, which would
    # miss by an order of magnitude or swap the two components.
    expect_equal(
      unname(fixef(.fh)[c("tcl1", "tcl2", "p1")]),
      unname(fixef(.fs)[c("tcl1", "tcl2", "p1")]),
      tolerance = 0.15
    )
  })

  test_that("odeSwapSolveInd restores rx->ndiff per peer (linCmtB Jacobian-cache fix)", {
    # Regression test for the bug combSens=TRUE originally uncovered on this
    # exact model shape: linCmt(), ONE non-mu structural theta (tka has no
    # eta), the OTHER two structural parameters (tv, ka's amplitude) pure
    # constants.  linCmtB()'s cached Jacobian (J/Jg) is keyed off rx->ndiff, a
    # single field on the shared rx_solve struct that used to be set ONCE
    # (whichever model first called rxSolve_()) and never restored when
    # odeSwap swapped to a DIFFERENT registered peer -- so impmap's inner
    # Hessian (impGetHessian -> calcEtaHessian) could read a stale,
    # iteration-old d(pred)/d(eta) left by a sibling peer with a different (or
    # absent) sensitivity need.  The practical symptom: impmap's proposal
    # covariance came out far too wide (a near-singular Hessian), which
    # LOOKED like an unusually healthy Pareto k-hat (over-coverage hides tail
    # problems) while actually wasting samples and masking a real tail issue.
    #
    # combSens=TRUE and combSens=FALSE are asserted to agree here -- before
    # the fix they did not (one read k-hat ~ -1.5, healthy; the other ~ 3,
    # unreliable, for the SAME subject).
    .pk <- function() {
      ini({tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.1; add.sd <- 0.7})
      model({ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
             linCmt() ~ add(add.sd)})
    }
    .d <- nlmixr2data::theo_sd
    run1 <- function(combSens) {
      rxode2::rxSetSeed(1)
      f <- suppressWarnings(nlmixr2(
        .pk,
        .d,
        "impmap",
        impmapControl(
          print = 0L,
          nIter = 12L,
          isample = 300L,
          covMethod = "",
          auto = FALSE,
          gammaRule = "floor",
          combSens = combSens
        )
      ))
      k <- f$env$impPsisK
      list(objf = as.numeric(f$objf), maxK = max(k, na.rm = TRUE), nAbove = sum(k > 0.7, na.rm = TRUE))
    }
    rF <- run1(FALSE)
    rT <- run1(TRUE)
    expect_equal(rF$objf, rT$objf, tolerance = 1e-4)
    expect_equal(rF$maxK, rT$maxK, tolerance = 1e-3)
    expect_equal(rF$nAbove, rT$nAbove)
    # the registry actually recorded a real (nonzero) ndiff for the inner
    # slot, AND a DIFFERENT (zero) one for the pred peer -- proof the fix has
    # something to restore between, not a vacuously-passing comparison on a
    # model where every registered slot needed the same ndiff anyway.  pred
    # is the doFD fallback slot (fInd->doFD, likInner0) -- a subject that
    # falls back to it mid-fit is exactly the scenario that used to leave
    # rx->ndiff on the wrong peer's value for whichever slot solved next.
    .info <- .odeSwapInfo()
    .inner <- .info$models[.info$models$name %in% "inner", ]
    .pred <- .info$models[.info$models$name %in% "pred", ]
    expect_true(nrow(.inner) == 1L && isTRUE(.inner$ndiffSet) && .inner$ndiff > 0L)
    expect_true(nrow(.pred) == 1L && isTRUE(.pred$ndiffSet))
    expect_false(isTRUE(.pred$ndiff == .inner$ndiff))
  })

  test_that("separate theta solves use their dosing sensitivities and restore the inner callbacks", {
    model <- function() {
      ini({ lf <- 0; eta.cl ~ fix(.1); error <- fix(.2) })
      model({
        kel <- .2 * exp(eta.cl)
        d/dt(depot) <- -depot
        f(depot) <- exp(lf)
        d/dt(central) <- depot - kel * central
        cp <- central / 10
        cp ~ add(error)
      })
    }
    data <- data.frame(
      ID = rep(1:3, each = 4),
      TIME = rep(c(0, 1, 2, 4), 3),
      EVID = rep(c(1, 0, 0, 0), 3),
      AMT = rep(c(100, 0, 0, 0), 3),
      DV = c(NA, 5, 6, 5, NA, 6, 7, 6, NA, 4, 5, 4)
    )
    fit <- function(combSens) {
      rxode2::rxSetSeed(42)
      suppressWarnings(suppressMessages(nlmixr2(
        model,
        data,
        "impmap",
        impmapControl(
          print = 0L,
          nIter = 2L,
          isample = 50L,
          sigdig = 6,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10),
          covMethod = "",
          auto = FALSE,
          gammaRule = "floor",
          combSens = combSens
        )
      )))
    }
    fused <- fit(TRUE)
    separate <- fit(FALSE)
    expect_true(is.finite(as.numeric(separate$objf)))
    expect_equal(unname(fixef(separate)), unname(fixef(fused)), tolerance = 1e-4)
    expect_equal(as.numeric(separate$objf), as.numeric(fused$objf), tolerance = 1e-4)
  })

  test_that("combSens=FALSE scores dnorm()/t() endpoints by their log-density (#1713)", {
    skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
    .dnorm <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd) + dnorm()
      })
    }
    .t <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd) + dt(15)
      })
    }
    .fit <- function(model, combSens) {
      rxode2::rxSetSeed(42)
      suppressWarnings(suppressMessages(nlmixr2(
        model,
        nlmixr2data::theo_sd,
        "imp",
        impControl(print = 0L, nIter = 5L, isample = 100L, covMethod = "", combSens = combSens)
      )))
    }
    for (.m in list(.dnorm, .t)) {
      .sep <- .fit(.m, FALSE)
      .fus <- .fit(.m, TRUE)
      # the non-mu thetas moved off their initial values, as the fused build moves them
      expect_false(isTRUE(all.equal(unname(fixef(.sep)["tv"]), 3.45)))
      expect_false(isTRUE(all.equal(unname(fixef(.sep)["add.sd"]), 0.7)))
      expect_equal(unname(fixef(.sep)), unname(fixef(.fus)), tolerance = 1e-4)
    }
  })
})
