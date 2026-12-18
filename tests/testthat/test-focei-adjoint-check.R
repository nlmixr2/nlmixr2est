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
    .g <- function(adj) {
      .f <- .fitMsg(.ctl(adj, etaMat = .eta, inner = 0L), mod = .ui)$fit
      list(fit = .f, g = .foceiGradDirect(.f))
    }
    .a <- .g(TRUE)
    .f <- .g(FALSE)
    expect_gt(.a$fit$env$nAdjCheck[["need"]], 0L)
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    # no subject fell back to the finite difference, which would match the forward gradient anyway
    expect_equal(.a$fit$env$nAdjCheck[["failed"]], 0L)
    expect_equal(.a$fit$env$nOuterFdInd, 0L)
    # the post-fit re-entry is the counted adjoint evaluation, not a forward fallback
    expect_equal(unname(.a$g), as.numeric(.a$fit$env$.gradDirectFirst), tolerance = 1e-8)
    # the adjoint differs from the forward gradient by its solver error (7e-4 at rtol 1e-5)
    expect_lt(max(abs(.a$g - .f$g)) / max(abs(.f$g)), 2e-3)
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
