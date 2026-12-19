# A posthoc (maxOuterIterations = 0) fast fit evaluates the analytic gradient once before
# the final objective.  That diagnostic pass must not spend a subject's one eta nudge
# cascade: warfarin q = 3, subject 27 (no absorption-phase data, two eta.ka basins) needs
# it to leave the spurious basin its first trust solve stops in.  Before the fix the fast
# and adjoint posthoc objectives were 2.1 above fast = FALSE.
nmTest({
  test_that("posthoc fast fit keeps the eta nudge (objective as fast = FALSE)", {
    skip_if_not_installed("nlmixr2data")
    .m <- function() {
      ini({
        tka <- 0.4; tcl <- -2.0; tv <- 2.0; tq <- -1.5; tvp <- 2.5; wtcl <- 0.75; wtv <- 1
        wtq <- 0.75; wtvp <- 1; eta.ka ~ 0.3; eta.cl ~ 0.1; eta.v ~ 0.05; add.sd <- 0.3; prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v) * (WT / 70)^wtv; q <- exp(tq) * (WT / 70)^wtq
        vp <- exp(tvp) * (WT / 70)^wtvp
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp" & d$id == 27, c("id", "time", "amt", "dv", "evid", "wt")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .m,
        d,
        "focei",
        # dop853: the basins (and whether the first trust solve stops in the spurious one)
        # do not hinge on liblsoda's default-tolerance step / method-switch path
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(method = "dop853"),
          ...
        )
      )))
    }
    # the plain objective carries the mode's first-order error; the Lagrangian objective
    # (the default for fast = TRUE with etaPolish = "none") does not, so compare the plain one
    withr::local_options(nlmixr2est.objLagrangian = FALSE)
    .plain <- .fit()
    .fast <- .fit(fast = TRUE, etaPolish = "none") # the polish moves fast etas to the mode
    # the diagnostic analytic gradient pass (the one that spent the nudge) actually ran
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    # the first trust solve stopped in the spurious basin, so the nudge cascade had to run
    expect_gt(.plain$env$nTrustInner[["nudge"]], 0)
    expect_gt(.fast$env$nTrustInner[["nudge"]], 0)
    # the global mode (slow absorption); the spurious one is eta.ka ~ -0.8, -2LL ~ 51.59
    expect_lt(.plain$etaObf$eta.ka, -2)
    expect_lt(.fast$etaObf$eta.ka, -2)
    expect_equal(.fast$objf, .plain$objf, tolerance = 1e-6)
    expect_equal(.fast$etaObf$eta.ka, .plain$etaObf$eta.ka, tolerance = 1e-6)
  })

  test_that("posthoc fast fit with 2 threads keeps the eta reset statistics", {
    skip_if_not_installed("nlmixr2data")
    # a parallel inner pass rebuilds eta1SD from its etas; the diagnostic gradient pass
    # left it behind, so the final pass's eta reset check differed from fast = FALSE
    .m <- function() {
      ini({
        tka <- 0.4; tcl <- -2.0; tv <- 2.0; tq <- -1.5; tvp <- 2.5
        eta.ka ~ 0.3; eta.cl ~ 0.1; eta.v ~ 0.05; add.sd <- 0.3; prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^0.75
        v <- exp(tv + eta.v) * (WT / 70); q <- exp(tq) * (WT / 70)^0.75
        vp <- exp(tvp) * (WT / 70)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    d <- nlmixr2data::warfarin
    d <- d[d$dvid == "cp", c("id", "time", "amt", "dv", "evid", "wt")]
    names(d) <- c("ID", "TIME", "AMT", "DV", "EVID", "WT")
    .etaMat <- matrix(0.6 * sin(seq_len(3 * 32)), 32, 3)
    .threads <- rxode2::getRxThreads()
    rxode2::setRxThreads(2L)
    on.exit(rxode2::setRxThreads(.threads), add = TRUE)
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .m,
        d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L,
          etaMat = .etaMat,
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, atolSens = 1e-12, rtolSens = 1e-12),
          ...
        )
      )))
    }
    # the plain objective carries the mode's first-order error; the Lagrangian objective
    # (the default for fast = TRUE with etaPolish = "none") does not, so compare the plain one
    withr::local_options(nlmixr2est.objLagrangian = FALSE)
    .plain <- .fit()
    # the solver tolerance is tight (1e-12): at the default tolerance the plain fit stops about 1.8 away in eta
    # from the converged mode (objective differs by 1e-3, relative) and a fit that integrates other states
    # (a pruned layout) takes other solver steps; with 1e-12 both routes reach the same mode to 1e-9
    # sensPrune = FALSE keeps the state layout of the plain fit
    .fast <- .fit(fast = TRUE, etaPolish = "none", sensPrune = FALSE) # the polish moves fast etas to the mode
    expect_gt(.fast$env$nAnalyticGradDirect, 0)
    expect_equal(.fast$objf, .plain$objf, tolerance = 1e-8)
    expect_equal(
      as.matrix(.fast$etaObf[, c("eta.ka", "eta.cl", "eta.v")]),
      as.matrix(.plain$etaObf[, c("eta.ka", "eta.cl", "eta.v")]),
      tolerance = 1e-8
    )
  })
})
