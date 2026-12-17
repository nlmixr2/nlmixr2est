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
  .d <- do.call(
    rbind,
    lapply(seq_len(.nsub), function(i) {
      rbind(
        data.frame(ID = i, TIME = c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = 0),
        data.frame(ID = i, TIME = .ts, AMT = 0, EVID = 0L, CMT = "depot", DV = 4 * exp(-0.1 * .ts) * (1 + 0.05 * i))
      )
    })
  )
  .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  .ctl <- function(adj, iter = 0L, tol = 1e-5, cores = 1L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      outerOpt = "nlminb",
      sigdig = 3,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = tol, rtol = tol, cores = cores),
      ...
    )
  }
  .fitMsg <- function(ctl, mod = .stiff) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, .d, "focei", ctl)),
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
    .fitWarn <- function() {
      .w <- character(0)
      .f <- withCallingHandlers(
        suppressMessages(nlmixr2(.theoMod, .th, "focei", .ctl(TRUE, iter = 3L, tol = 1e-8))),
        warning = function(w) {
          .w <<- c(.w, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      list(fit = .f, warn = .w[grepl("needed a tighter tolerance", .w)])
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
    expect_true(any(grepl("needed a tighter tolerance", .b$fit$runInfo, fixed = TRUE)))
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
