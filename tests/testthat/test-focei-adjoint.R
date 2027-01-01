nmTest({
  # foceiControl(adjointGrad = TRUE): the FOCEI / FOCE gradient from rxode2's discrete adjoint (the exact
  # reversal of liblsoda's recorded steps).  ka has no random effect, so tka is swept by the backward
  # quadrature; the other thetas are mu-referenced and follow from the adjoint vector alone.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }

  .adjMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }
  .d <- nlmixr2data::theo_sd
  .ctl <- function(adj, iter = 0L, interaction = TRUE, cores = 1L, method = "liblsoda", ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      interaction = interaction,
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = method, atol = 1e-10, rtol = 1e-10, cores = cores),
      ...
    )
  }
  .fit <- function(...) suppressMessages(suppressWarnings(nlmixr2(.adjMod, .d, "focei", .ctl(...))))
  # the messages of a fit
  .fitMsg <- function(mod, ctl, dat = .d) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }

  test_that("adjointGrad implies fast = TRUE, etaPolish = \"none\" and the nlminb optimizer; it is off by default", {
    skip_on_cran()
    .c <- foceiControl(adjointGrad = TRUE)
    expect_true(.c$adjointGrad)
    expect_true(.c$fast)
    expect_equal(.c$etaPolish, "none")
    expect_equal(.c$outerOptTxt, "nlminb")
    expect_false(foceiControl()$adjointGrad)
    expect_equal(foceiControl()$etaPolish, "newton")
  })

  test_that("the adjoint gradient is the forward gradient, FOCEI and FOCE", {
    .skipAdj()
    for (.int in c(TRUE, FALSE)) {
      .g0 <- .foceiGradDirect(.fit(FALSE, interaction = .int, etaPolish = "none"))
      .g1 <- .foceiGradDirect(.fit(TRUE, interaction = .int))
      expect_false(is.null(.g1))
      expect_equal(.g1, .g0, tolerance = 1e-6)
    }
  })

  test_that("the gradient is the same on 1 and 4 threads", {
    .skipAdj()
    expect_identical(.foceiGradDirect(.fit(TRUE, cores = 1L)), .foceiGradDirect(.fit(TRUE, cores = 4L)))
  })

  test_that("a fit takes the adjoint route and integrates n_x (q + 1) states", {
    .skipAdj()
    # unpruned: dropZeroSens (which follows fast) drops the structurally zero rows of the augmented model
    .f1 <- .fit(TRUE, iter = 3L, dropZeroSens = FALSE)
    .f0 <- .fit(FALSE, iter = 3L, dropZeroSens = FALSE)
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f0$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-5)
    # n_x = 2 states, q = 2 random effects: the first-order system (x, dx/deta)
    .am1 <- rxUiGet.foceiOuter(list(.f1$ui))
    .am0 <- rxUiGet.foceiOuter(list(.f0$ui))
    expect_false(is.null(.am1$adj))
    expect_length(rxode2::rxModelVars(.am1$augMod)$state, 2L * (2L + 1L))
    expect_gt(length(rxode2::rxModelVars(.am0$augMod)$state), 2L * (2L + 1L))
  })

  test_that("a fit the route does not cover says why once and runs on the forward analytic gradient", {
    .skipAdj()
    # an eta in a lag with steady-state doses is not covered (decided from the model text and the data)
    .dss <- .d
    # (a classic EVID 101 ignores SS and RATE)
    .dss$EVID <- ifelse(.dss$EVID != 0, 1L, 0L)
    .dss$SS <- ifelse(.dss$EVID != 0, 1L, 0L)
    .dss$II <- ifelse(.dss$EVID != 0, 24, 0)
    .dss$RATE <- ifelse(.dss$EVID != 0, 50, 0)
    .lag <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        tlag <- log(0.2)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.lag ~ 0.05
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        alag(depot) <- exp(tlag + eta.lag)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # a steady-state INFUSION, declined with or without rxode2's etaDoseSs
    .inf <- .dss
    .r <- .fitMsg(.lag, .ctl(TRUE, iter = 2L), .inf)
    expect_equal(sum(grepl("adjointGrad: .* not covered; fitting as with adjointGrad = FALSE", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nAnalyticGradDirect, 0L)
    # without its RATE: a steady-state bolus, which rxode2's etaDoseSs covers
    .dss$RATE <- 0
    if (isTRUE(.foceiAdjointDoseCaps()[["etaDoseSs"]])) {
      .g0 <- .foceiGradDirect(.fitMsg(.lag, .ctl(FALSE, etaPolish = "none"), .dss)$fit)
      .r <- .fitMsg(.lag, .ctl(TRUE), .dss)
      expect_gt(.r$fit$env$nAdjSeeded, 0L)
      expect_equal(.foceiGradDirect(.r$fit), .g0, tolerance = 1e-6)
    }
    # another solver, an explicit etaPolish (decided from the control)
    .r <- .fitMsg(.adjMod, .ctl(TRUE, iter = 2L, etaPolish = "newton"))
    expect_equal(sum(grepl("adjointGrad: etaPolish is not covered", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    .r <- .fitMsg(.adjMod, .ctl(TRUE, iter = 2L, method = "dop853"))
    expect_equal(sum(grepl("adjointGrad: the 'dop853' solver is not covered", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("an rxode2 without the discrete adjoint: said once, forward gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    local_mocked_bindings(.foceiAdjointRxOk = function() FALSE)
    .r <- .fitMsg(.adjMod, .ctl(TRUE, iter = 2L))
    expect_equal(sum(grepl("adjointGrad: the installed rxode2 does not provide the discrete adjoint", .r$msg)), 1L)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nAnalyticGradDirect, 0L)
  })

  test_that("subjects rxode2 refuses at run time are finite-differenced, the others keep the adjoint gradient", {
    .skipAdj()
    # NLMIXR2EST_OUTER_FAIL_ID marks subjects (0-based ids) as failed in the outer solve: the engine's refusal
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    .f1 <- .fit(TRUE, iter = 3L)
    .g1 <- .foceiGradDirect(.f1)
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2,5")
    .gr <- .foceiGradDirect(.f1)
    Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
    # the two flagged subjects come from per-subject finite differences: close, not at the solver tolerance
    expect_lt(max(abs(.gr - .g1)) / max(abs(.g1)), 1e-2)
    expect_gt(max(abs(.gr - .g1)), 0)
    # a fit: no rerun, said once, the adjoint route serves the other subjects and the same optimum is reached
    .r0 <- .fitMsg(.adjMod, .ctl(TRUE, iter = 200L))
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "2,5")
    .r <- .fitMsg(.adjMod, .ctl(TRUE, iter = 200L))
    Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
    expect_equal(sum(grepl("2 subject\\(s\\) refused by rxode2's adjoint solve at run time", .r$msg)), 1L)
    expect_false(any(grepl("the fit starts again", .r$msg)))
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nOuterFdInd, 0L)
    expect_equal(.r$fit$objf, .r0$fit$objf, tolerance = 1e-4)
    # most subjects refused: not the route for this model, the fit goes forward
    Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "0,1,2,3,4,5")
    .rm <- .fitMsg(.adjMod, .ctl(TRUE, iter = 3L))
    Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
    expect_equal(
      sum(grepl("adjointGrad: rxode2 declined 6 subject\\(s\\) at run time.*the fit starts again", .rm$msg)),
      1L
    )
    expect_equal(.rm$fit$env$nAdjSeeded, 0L)
  })

  test_that("a subject rxode2 refuses at run time and cannot be served per subject: the fit reruns on the forward gradient, said once", {
    .skipAdj()
    # the C++ gradient stops with this error when rxode2 declines a subject of the adjoint solve
    .real <- .foceiFitInternal
    .n <- 0L
    local_mocked_bindings(.foceiFitInternal = function(...) {
      .n <<- .n + 1L
      if (.n == 1L) {
        return(try(
          stop("adjointGrad: rxode2 declined 2 subject(s) at run time (site #33)", call. = FALSE),
          silent = TRUE
        ))
      }
      .real(...)
    })
    .r <- .fitMsg(.adjMod, .ctl(TRUE, iter = 2L))
    expect_equal(
      sum(grepl(
        "adjointGrad: rxode2 declined 2 subject\\(s\\) at run time.*fitting as with adjointGrad = FALSE",
        .r$msg
      )),
      1L
    )
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
    expect_gt(.r$fit$env$nAnalyticGradDirect, 0L)
  })

  test_that("the model digest follows adjointGrad and the data facts (the cached model differs)", {
    skip_on_cran()
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .mk <- function(...) {
      .u <- rxode2::rxUiDecompress(rxode2::assertRxUi(.m))
      .u$control <- foceiControl(print = 0L, ...)
      .u
    }
    .dig <- function(u) rxUiGet.foceiModelDigest(list(u))
    expect_false(identical(.dig(.mk()), .dig(.mk(adjointGrad = TRUE))))
    expect_identical(.dig(.mk()), .dig(.mk(adjointGrad = FALSE)))
    .u1 <- .mk(adjointGrad = TRUE)
    rxode2::rxAssignControlValue(.u1, "adjointDataFacts", list(ss = TRUE))
    .u2 <- .mk(adjointGrad = TRUE)
    rxode2::rxAssignControlValue(.u2, "adjointDataFacts", list(ss = FALSE))
    expect_false(identical(.dig(.u1), .dig(.u2)))
    # what the adjoint gets right at doses decides the text declines: a changed capability is another model
    .on <- withr::with_options(list(nlmixr2est.adjointDoseCaps = c(lagSs = TRUE)), .dig(.u1))
    .off <- withr::with_options(list(nlmixr2est.adjointDoseCaps = c(lagSs = FALSE)), .dig(.u1))
    expect_false(identical(.on, .off))
  })

  test_that("a declined fit is the fit of the same call without adjointGrad: fast, etaPolish and the outer optimizer are given back", {
    .skipAdj()
    .c <- function(adj, withFast) {
      .a <- list(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        adjointGrad = adj,
        sigdig = 3,
        maxOuterIterations = 30L,
        rxControl = rxode2::rxControl(method = "dop853", atol = 1e-8, rtol = 1e-8)
      )
      if (withFast) {
        .a$fast <- TRUE
      }
      do.call(foceiControl, .a)
    }
    for (.fast in c(TRUE, FALSE)) {
      # (without `fast` the flag defaults it: a decline gives it back too)
      .c1 <- .c(TRUE, .fast)
      expect_identical(.c1$etaPolish, "none")
      expect_identical(.c1$outerOptTxt, "nlminb")
      expect_true(.c1$fast)
      .r0 <- .fitMsg(.adjMod, .c(FALSE, .fast))
      .r1 <- .fitMsg(.adjMod, .c(TRUE, .fast))
      expect_equal(sum(grepl("adjointGrad: the 'dop853' solver is not covered", .r1$msg)), 1L)
      # (the plain fit of a call without `fast` has no adjoint counters at all)
      expect_true(is.null(.r1$fit$env$nAdjSeeded) || .r1$fit$env$nAdjSeeded == 0L)
      # the same fit as the call without the flag: objective, estimates, evaluation counts
      expect_identical(.r1$fit$objf, .r0$fit$objf)
      expect_identical(.r1$fit$theta, .r0$fit$theta)
      expect_identical(.r1$fit$env$nAnalyticGrad, .r0$fit$env$nAnalyticGrad)
      expect_identical(.r1$fit$env$nAnalyticGradDirect, .r0$fit$env$nAnalyticGradDirect)
      expect_identical(.r1$fit$control$fast, .r0$fit$control$fast)
      expect_identical(.r1$fit$control$etaPolish, .r0$fit$control$etaPolish)
      expect_identical(.r1$fit$control$outerOptTxt, .r0$fit$control$outerOptTxt)
    }
  })

  test_that("the tangents of a state whose x(0) is an expression are set again at a steady-state dose", {
    .skipAdj()
    # a conserved total: the steady state depends on where its search starts
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        tr <- log(3)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(r) <- -0.2 * center / v * r + 0.3 * rc
        d/dt(rc) <- 0.2 * center / v * r - 0.3 * rc
        r(0) <- exp(tr)
        cp <- center / v + rc
        cp ~ add(add.sd)
      })
    }
    .dat <- do.call(
      rbind,
      lapply(1:2, function(.i) {
        rbind(
          data.frame(ID = .i, TIME = c(0, 24), AMT = c(200, 320), EVID = 1, SS = c(0, 1), II = c(0, 12), DV = 0),
          data.frame(
            ID = .i,
            TIME = c(1, 3, 8, 23, 25, 27, 32, 35),
            AMT = 0,
            EVID = 0,
            SS = 0,
            II = 0,
            DV = c(5, 6, 4, 1.5, 9, 10, 6, 5) * (1 + 0.1 * .i)
          )
        )
      })
    )
    .dat <- .dat[order(.dat$ID, .dat$TIME, -.dat$EVID), ]
    .grad <- function(adj, reset) {
      .ctlSs <- .ctl(adj, etaPolish = "none")
      .ctlSs$rxControl <- rxode2::rxControl(
        atol = 1e-12,
        rtol = 1e-12,
        ssAtol = 1e-12,
        ssRtol = 1e-12,
        ssReset = reset
      )
      .foceiGradDirect(suppressMessages(suppressWarnings(nlmixr2(.mod, .dat, "focei", .ctlSs))))
    }
    # with a reset before the steady state only rxode2's adjoint of that steady state is needed
    skip_if_not(
      isTRUE(all.equal(.grad(TRUE, TRUE), .grad(FALSE, TRUE), tolerance = 1e-6)),
      "this rxode2 has no adjoint of a steady state that depends on its start (nlmixr2/rxode2#2969)"
    )
    expect_equal(.grad(TRUE, FALSE), .grad(FALSE, FALSE), tolerance = 1e-6)
  })
})
