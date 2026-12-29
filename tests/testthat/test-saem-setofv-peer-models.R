nmTest({
  skip_if_not_installed("nlmixr2data")
  # setOfv() on a general-likelihood saem fit re-solves through saem_do_pred(),
  # which registers the fit's pooled phi1 peer models without loading them: a
  # peer rxode2 had unloaded since the fit left dangling function pointers and
  # the session crashed (segfault in saem_do_pred) in some runs.
  test_that("setOfv() quadrature after a general-likelihood saem fit does not crash", {
    mLl <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        lsd <- fixed(log(0.7))
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl/v * center
        cp <- center/v
        sd <- exp(lsd)
        ll(err) ~ -lsd - 0.5 * log(2 * pi) - 0.5 * ((DV - cp)/sd)^2
      })
    }
    for (.i in 1:3) {
      .ctl <- saemControl(nBurn = 5, nEm = 5, print = 0, calcTables = FALSE, phi1Hessian = TRUE, seed = 42)
      .fit <- suppressMessages(nlmixr(mLl, nlmixr2data::theo_sd, "saem", .ctl))
      # the fit's peers are no longer loaded when a later call re-solves
      .cfg <- attr(.fit$saem, "saem.cfg")$opt
      # the crash needs innerHess2 to size the pool and saemPhi1Pred as its peer
      expect_false(is.null(.cfg$saemPhi1Hess2))
      expect_false(is.null(.cfg$saemPhi1Pred))
      # reference objective before the explicit unload below
      .ref <- suppressMessages(setOfv(.fit, "gauss3_1.6"))$objf
      for (.p in list(.cfg$saemPhi1Hess2, .cfg$saemPhi1Pred)) {
        rxode2::rxUnload(.p)
        expect_false(rxode2::rxIsLoaded(.p))
      }
      .o <- suppressMessages(setOfv(.fit, "gauss3_1.6"))
      # a stale peer entry point can give a finite but wrong objective
      expect_equal(.o$objf, .ref, tolerance = 1e-8, label = paste("round", .i))
    }
  })
})
