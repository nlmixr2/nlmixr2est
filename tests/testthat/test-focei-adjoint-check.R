nmTest({
  # rxode2's check of the liblsodaadj reversal (steps past the stability limit of their formula on a mode the error control
  # ignores): a subject that needs it is verified, or, when it fails, solved again at a tighter tolerance (same solver), and
  # only a subject that still fails takes the per-subject finite difference.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
  }
  # a stiff effect compartment (ke0 = 2000) and two doses 12 h apart: the restart after the second dose is where the fast
  # mode is unresolved
  .stiff <- function() {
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
      ke0 <- 2000
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      d/dt(ce) <- ke0 * (center / v - ce)
      ce ~ add(add.sd) + prop(prop.sd)
    })
  }
  .nsub <- 8L
  .ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
  # the first dose of the even subjects is at 0.2: the states are at rest (exactly 0) before it, so liblsoda's steps grow far
  # past the stability limit of the formula and these subjects need the check, whatever the solver does at a restart
  .t0 <- function(i) if (i %% 2 == 0) 0.2 else 0
  .dv <- function(i) 4 * exp(-0.1 * .ts) * (1 + 0.05 * i)
  .d <- do.call(
    rbind,
    lapply(seq_len(.nsub), function(i) {
      rbind(
        data.frame(ID = i, TIME = .t0(i) + c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = 0),
        data.frame(ID = i, TIME = .ts, AMT = 0, EVID = 0L, CMT = "depot", DV = .dv(i))
      )
    })
  )
  .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  .ctl <- function(adj, iter = 0L, tol = 1e-5, cores = 1L, inner = 300L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 3,
      maxOuterIterations = iter,
      maxInnerIterations = inner,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = tol, rtol = tol, cores = cores),
      ...
    )
  }
  .fitMsg <- function(ctl, mod = .stiff, data = .d) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, data, "focei", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  .chkMsg <- function(r) r$msg[grepl("reversal check ran on", r$msg)]
  .setForce <- function(x) {
    if (is.null(x)) Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE") else Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = x)
  }

  # rxode2#2918: a dose restarts liblsoda with functional iteration, as ODEPACK.  Without it Adams steps after a stiff
  # stretch ran far past their stability limit and the reversal of such a subject was inaccurate.  Told by behaviour: a
  # fast absorption with a second dose was then solved with dop853s instead of its own reversed steps.
  .skipRestart <- function() {
    .txt <- "d/dt(depot) = -exp(lka)*depot\nd/dt(central) = exp(lka)*depot - exp(lcl - lv)*central"
    .m <- rxode2::rxode2(rxode2::.rxAdjointExpand(.txt, c("lka", "lcl", "lv"))$text)
    .ev <- rxode2::et(rxode2::et(amt = 320, cmt = "depot", ii = 6, addl = 1), c(0.5, 1, 2, 4, 6, 8, 12, 24))
    .fallback <- FALSE
    withCallingHandlers(
      rxode2::rxSolve(
        .m,
        .ev,
        params = c(lka = log(2000), lcl = log(3), lv = log(30)),
        method = "liblsodaadj",
        atol = 1e-8,
        rtol = 1e-8,
        cores = 1L
      ),
      warning = function(w) {
        if (grepl("dop853s", conditionMessage(w))) {
          .fallback <<- TRUE
          invokeRestart("muffleWarning")
        }
      }
    )
    skip_if(.fallback, "this rxode2 keeps liblsoda's stiff corrector at a dose restart (needs nlmixr2/rxode2#2918)")
  }

  test_that("subjects that need the check are verified or re-solved tighter: the gradient is the forward gradient", {
    .skipAdj()
    .r <- .fitMsg(.ctl(TRUE, iter = 3L))
    .n <- .r$fit$env$nAdjCheck
    expect_gt(.n[["need"]], 0L)
    expect_equal(.n[["failed"]], 0L)
    expect_equal(.n[["verified"]] + .n[["retight"]], .n[["need"]])
    expect_equal(.r$fit$env$nOuterFdInd, 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_equal(length(.chkMsg(.r)), 1L)
    # the gradient equals the forward one (the same solver) to the solver tolerance
    .g1 <- .foceiGradDirect(.r$fit)
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(.stiff, .d, "focei", .ctl(FALSE, iter = 3L, etaPolish = "none"))))
    .g0 <- .foceiGradDirect(.f0)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-3)
  })

  # the gradient at a fixed point (no inner step, no iteration) with the solver tolerance tol
  .at <- function(adj, tol, ui, eta, data = .d) {
    .f <- .fitMsg(.ctl(adj, tol = tol, inner = 0L, etaMat = eta, etaPolish = "none"), mod = ui, data = data)$fit
    list(fit = .f, g = .foceiGradDirect(.f))
  }
  # the adjoint gradient at tol against the forward one at 1e-11, with no subject left to the finite difference (which
  # would match the forward gradient anyway)
  .expectForward <- function(tol, ui, eta, data = .d) {
    .ref <- .at(FALSE, 1e-11, ui, eta, data)
    .a <- .at(TRUE, tol, ui, eta, data)
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    expect_equal(.a$fit$env$nAdjCheck[["failed"]], 0L)
    expect_equal(.a$fit$env$nOuterFdInd, 0L)
    expect_lt(max(abs(.a$g - .ref$g)) / max(abs(.ref$g)), 5e-4)
  }

  test_that("with a stiff mode at rtol 6e-6 the gradient is the forward one, no subject differenced", {
    .skipAdj()
    .skipRestart()
    .f <- .fitMsg(.ctl(TRUE, iter = 3L))$fit
    .expectForward(6e-6, .uiPinTheta(.f$ui, .f), as.matrix(.f$etaMat))
  })

  test_that("a stiff mode after a second dose: the gradient at rtol 1e-5 is the forward one at 1e-11", {
    .skipAdj()
    .skipRestart()
    # two points (theta, omega, eta) where the adjoint gradient was 4e-2 (ke0 = 2000) and 5.5e-3 (ke0 = 200) off
    # without the restart of rxode2#2918; every first dose at 0
    .d0 <- .d
    .d0$TIME[.d0$EVID == 1L] <- rep(c(0, 12), .nsub)
    .pts <- list(
      list(
        mod = .stiff,
        th = c(
          1.5781744605282473,
          1.6688463680683387,
          4.0706183826068738,
          1.3176931892086898,
          0.11219122253514939
        ),
        om = c(1.4999924659420012, 0.10360289902307467),
        eta = c(
          1.2234211890641047,
          1.1980133272343758,
          1.1726962490679989,
          1.1518141279241696,
          1.1293098708948426,
          1.1090884562935164,
          1.0883498769737985,
          1.0696120791029879,
          0.25239136682167235,
          0.23733493593177987,
          0.2228874208668517,
          0.20680574548251821,
          0.19219866443098807,
          0.17702306424180284,
          0.16275012319937932,
          0.14801649538802444
        )
      ),
      list(
        mod = rxode2::model(.stiff, ke0 <- 200),
        th = c(
          1.5857178197961352,
          1.6635827490844588,
          4.0755652232631281,
          1.3191696975064071,
          0.11208073076259401
        ),
        om = c(1.4999924659420012, 0.10373561843802911),
        eta = c(
          1.2283441847269538,
          1.2033631205341897,
          1.1795335083928549,
          1.1567532283474586,
          1.1349314733722875,
          1.1139899089901331,
          1.0938565618053935,
          1.07446793457875,
          0.24894252264661615,
          0.2336445254738489,
          0.21840926052656567,
          0.2032768638206475,
          0.18828385705088982,
          0.17346449881925113,
          0.15884417073729187,
          0.14443999732387314
        )
      )
    )
    for (.p in .pts) {
      .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.p$mod))
      .ini <- .ui$iniDf
      .ini$est[match(c("tka", "tcl", "tv", "add.sd", "prop.sd", "eta.cl", "eta.v"), .ini$name)] <- c(.p$th, .p$om)
      rxode2::ini(.ui) <- .ini
      .eta <- matrix(.p$eta, .nsub, 2L, dimnames = list(NULL, c("eta.cl", "eta.v")))
      .expectForward(1e-5, .ui, .eta, .d0)
    }
  })

  test_that("the objective at fixed etas is the same solve with the adjoint on and off", {
    .skipAdj()
    skip_if(
      all(is.na(.odeSwapInfo()$models$peerNState)),
      "this rxode2 takes no peer state names"
    )
    # the objective comes from the inner model, 7 states in both modes (the outer model has 7 states with the adjoint,
    # 20 forward); without the objective Lagrangian (its multiplier comes from each route's own second-order terms) the
    # numbers are identical, not just close
    withr::local_options(nlmixr2est.objLagrangian = FALSE)
    .f <- .fitMsg(.ctl(TRUE, iter = 3L))$fit
    .ui <- .uiPinTheta(.f$ui, .f)
    for (.tol in c(1e-5, 6e-6)) {
      .rc <- rxode2::rxControl(method = "liblsoda", atol = .tol, rtol = .tol, cores = 1L)
      .o <- function(adj) .foceiObjGradRefit(.f, .ui, update = list(adjointGrad = adj, rxControl = .rc))
      .o1 <- .o(TRUE)
      .o0 <- .o(FALSE)
      # a refit that fails returns NULL in both modes
      expect_true(is.finite(.o1$objective))
      expect_true(is.finite(.o0$objective))
      expect_identical(.o1$objective, .o0$objective)
      expect_identical(.o1$etaObf$OBJI, .o0$etaObf$OBJI)
    }
  })

  test_that("at fixed EBEs (no inner step) the adjoint gradient is the forward gradient (#2093)", {
    .skipAdj()
    # where the 3-iteration adjoint fit above stopped on f7ebcdf14: there its post-fit
    # gradient (.foceiGradDirect, maxInnerIterations = 0) was off by 14%
    .ui <- rxode2::ini(
      .stiff,
      tka = 1.57819649415411156,
      tcl = 1.66883923527148248,
      tv = 4.07065063951773354,
      add.sd = 1.31769129598532486,
      prop.sd = 0.11219100839840629,
      eta.cl ~ 1.49999246594200164,
      eta.v ~ 0.10360107149348849
    )
    .eta <- cbind(
      eta.cl = c(
        1.2231010623863956,
        1.1980183001107862,
        1.1727079645924949,
        1.1518219047173941,
        1.1296037457314001,
        1.1090958172905740,
        1.0889811091358057,
        1.0696160283948792
      ),
      eta.v = c(
        0.25253386206764067,
        0.23731335909923260,
        0.22286272196548151,
        0.20678241791159740,
        0.19202139734138440,
        0.17699955102233600,
        0.16239076864319235,
        0.14799452522280501
      )
    )
    # the data the point was recorded on (every first dose at 0): with the later first dose of the other tests the
    # faulty f7ebcdf14 passes this comparison (gap 1e-5), on these data it fails it (0.14).  Whether a subject needs
    # the reversal check on these data depends on how liblsoda restarts at a dose, so that is not asked here
    .d0 <- .d
    .d0$TIME[.d0$EVID == 1L] <- rep(c(0, 12), .nsub)
    # At tight tolerances the two gradients must agree (no term is missing).  The fault f7ebcdf14 had at this point
    # (gap 0.14) shows at rtol 1e-5 only, not at 7e-6 or tighter, so the point is compared there too; there the gap
    # is the two solvers' errors, which with the ETAs held reach the mu-referenced scores undamped (no H^-1):
    # 2.7e-3 on the upstream runners
    .g <- function(adj, tol = 1e-9) {
      .f <- .fitMsg(.ctl(adj, etaMat = .eta, inner = 0L, tol = tol), mod = .ui, data = .d0)$fit
      list(fit = .f, g = .foceiGradDirect(.f))
    }
    .a <- .g(TRUE)
    .f <- .g(FALSE)
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    # no subject fell back to the finite difference, which would match the forward gradient anyway
    expect_equal(.a$fit$env$nAdjCheck[["failed"]], 0L)
    expect_equal(.a$fit$env$nOuterFdInd, 0L)
    # the post-fit re-entry is the counted adjoint evaluation, not a forward fallback
    expect_equal(unname(.a$g), as.numeric(.a$fit$env$.gradDirectFirst), tolerance = 1e-8)
    expect_lt(max(abs(.a$g - .f$g)) / max(abs(.f$g)), 1e-5)
    .f5 <- .g(FALSE, 1e-5)$g
    expect_lt(max(abs(.g(TRUE, 1e-5)$g - .f5)) / max(abs(.f5)), 1e-2)
  })

  test_that("a subject forced to fail the check is solved again at a tighter tolerance, one that never verifies takes the finite difference", {
    .skipAdj()
    on.exit(.setForce(NULL), add = TRUE)
    # id 1 fails its first attempt, id 3 every attempt, id 4 needs the check and is verified at once
    .setForce("1:1,3:99,4:0")
    .r <- .fitMsg(.ctl(TRUE, iter = 2L))
    .n <- .r$fit$env$nAdjCheck
    expect_gt(.n[["retight"]], 0L)
    expect_gt(.n[["failed"]], 0L)
    expect_gt(.r$fit$env$nOuterFdInd, 0L)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    expect_false(any(grepl("the fit starts again", .r$msg)))
    expect_equal(length(.chkMsg(.r)), 1L)
    # without the forced subjects failing the counts are the plain ones
    .setForce("4:0")
    .r2 <- .fitMsg(.ctl(TRUE, iter = 2L))
    expect_equal(.r2$fit$env$nAdjCheck[["failed"]], 0L)
    expect_equal(.r2$fit$env$nOuterFdInd, 0L)
  })

  test_that("a subject that needed a tighter tolerance starts there at the next gradient (#1830)", {
    .skipAdj()
    skip_if_not_installed("nlmixr2data")
    on.exit(.setForce(NULL), add = TRUE)
    .theoMod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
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
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .th <- nlmixr2data::theo_sd
    .fit <- function() {
      suppressMessages(suppressWarnings(nlmixr2(.theoMod, .th, "focei", .ctl(TRUE, iter = 3L, tol = 1e-8))))
    }
    # id 1 verifies two rungs down: it climbs the ladder once, then every later gradient starts on that rung
    .setForce("1:2")
    .f <- .fit()
    .n <- .f$env$nAdjCheck
    expect_gt(.f$env$nAdjSeeded, 1L)
    expect_equal(.n[["retight"]], 1L)
    expect_equal(.n[["failed"]], 0L)
    expect_equal(.n[["sticky"]], .n[["need"]] - 1L)
    expect_equal(.n[["verified"]], .n[["need"]] - 1L)
    expect_equal(.f$env$nOuterFdInd, 0L)
    # a rung that never verified is not kept: the next gradient tries the fit's tolerance again
    .setForce("1:99")
    .f2 <- .fit()
    .n2 <- .f2$env$nAdjCheck
    expect_equal(.n2[["retight"]], 0L)
    expect_equal(.n2[["failed"]], .n2[["need"]])
    expect_equal(.n2[["sticky"]], 0L)
  })

  test_that("over a quarter of the subject solves at a tighter tolerance is said once (#1830)", {
    .skipAdj()
    skip_if_not_installed("nlmixr2data")
    on.exit(.setForce(NULL), add = TRUE)
    .theoMod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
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
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .th <- nlmixr2data::theo_sd
    # the fit collects its warnings into $runInfo
    .fitWarn <- function() {
      .f <- suppressMessages(suppressWarnings(nlmixr2(.theoMod, .th, "focei", .ctl(TRUE, iter = 3L, tol = 1e-8))))
      list(fit = .f, warn = grep("needed a tighter tolerance", .f$runInfo, value = TRUE, fixed = TRUE))
    }
    # one subject of twelve: no warning
    .setForce("1:1")
    .a <- .fitWarn()
    .n <- .a$fit$env$nAdjCheck
    expect_equal(.n[["resolves"]], 1L)
    expect_equal(.n[["solves"]], 12L * .n[["need"]])
    expect_length(.a$warn, 0L)
    # four of twelve: said once, with the share
    .setForce("0:1,1:1,2:1,3:1")
    .b <- .fitWarn()
    .n <- .b$fit$env$nAdjCheck
    .pct <- round(100 * (.n[["sticky"]] + .n[["resolves"]]) / (.n[["solves"]] + .n[["resolves"]]))
    expect_gt(.pct, 25)
    expect_equal(.b$warn, sprintf("adjointGrad: %d%% of subject solves needed a tighter tolerance", .pct))
  })

  test_that("without the check information (options(nlmixr2est.adjointCheck = FALSE)) such subjects are declined as before", {
    .skipAdj()
    withr::local_options(nlmixr2est.adjointCheck = FALSE)
    .r <- .fitMsg(.ctl(TRUE, iter = 2L))
    expect_equal(.r$fit$env$nAdjCheck[["need"]], 0L)
    expect_equal(length(.chkMsg(.r)), 0L)
    expect_true(
      .r$fit$env$nAdjSeeded == 0L || .r$fit$env$nOuterFdInd > 0L
    )
  })

  test_that("a model with no such subject is unchanged: no check, identical gradient on 1 and 4 threads", {
    .skipAdj()
    skip_if_not_installed("nlmixr2data")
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
    .th <- nlmixr2data::theo_sd
    .f <- function(cores, chk) {
      withr::local_options(nlmixr2est.adjointCheck = chk)
      suppressMessages(suppressWarnings(nlmixr2(
        .adjMod,
        .th,
        "focei",
        .ctl(TRUE, iter = 3L, tol = 1e-8, cores = cores)
      )))
    }
    .a <- .f(1L, TRUE)
    .b <- .f(1L, FALSE)
    .c4 <- .f(4L, TRUE)
    expect_equal(.a$env$nAdjCheck[["need"]], 0L)
    expect_identical(.foceiGradDirect(.a), .foceiGradDirect(.b))
    expect_identical(.foceiGradDirect(.a), .foceiGradDirect(.c4))
  })

  test_that("more than a quarter of the subjects refused: the fit starts again once, silently, whatever nlmixr2.retryFocei says", {
    .skipAdj()
    on.exit(Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID"), add = TRUE)
    for (.retry in c(TRUE, FALSE)) {
      withr::local_options(nlmixr2.retryFocei = .retry)
      Sys.setenv(NLMIXR2EST_OUTER_FAIL_ID = "0,1,2")
      .err <- utils::capture.output(.r <- .fitMsg(.ctl(TRUE, iter = 2L)), type = "message")
      Sys.unsetenv("NLMIXR2EST_OUTER_FAIL_ID")
      expect_false(any(grepl("Error in", .err, fixed = TRUE)), info = .retry)
      expect_equal(sum(grepl("the fit starts again", .r$msg)), 1L, info = .retry)
      expect_equal(.r$fit$env$nAdjSeeded, 0L, info = .retry)
    }
  })
})
