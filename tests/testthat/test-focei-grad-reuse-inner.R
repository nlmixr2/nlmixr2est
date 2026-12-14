nmTest({
  test_that("FOCE and Laplace gradients reuse the objective's inner solve", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The gradient after the objective at the same point reuses the converged inner
    # problem; after the objective at another point it solves the inner problem anew.
    # Both must give the same gradient (to the inner tolerance, here 1e-3 relative), as for FOCEi.
    probe <- new.env()
    hook <- function(par, fn, gr, ...) {
      fn(par)
      probe$reuse <- gr(par)
      fn(par + 0.01)
      probe$fresh <- gr(par)
      list(par = par, value = fn(par), convergence = 0L, message = "probe", x = par, iterations = 0L)
    }
    m <- function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v; cp ~ add(add.sd)
      })
    }
    for (est in c("foce", "laplace")) {
      ctl <- switch(
        est,
        foce = foceiControl(
          interaction = FALSE,
          fast = TRUE,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          sigdig = 8,
          maxInnerIterations = 1000L,
          outerOpt = hook
        ),
        laplace = laplaceControl(
          fast = TRUE,
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          sigdig = 8,
          maxInnerIterations = 1000L,
          outerOpt = hook
        )
      )
      fit <- suppressMessages(suppressWarnings(nlmixr2(m, nlmixr2data::theo_sd, est, ctl)))
      # Equal gradients alone cannot show the reuse happened: count it.
      expect_gte(fit$env$nAnalyticGradDirect, 2L, label = paste(est, "analytic gradients"))
      expect_gte(fit$env$nGradReuseInner, 1L, label = paste(est, "reused inner solves"))
      expect_true(all(is.finite(probe$reuse)))
      expect_equal(probe$reuse, probe$fresh, tolerance = 1e-3, label = paste(est, "reuse"), expected.label = "fresh")
    }
  })
})
