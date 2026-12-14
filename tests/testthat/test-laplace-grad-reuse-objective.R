nmTest({
  # An ll() endpoint reports interaction = 0 in the analytic-gradient setup (like FOCE), so
  # its gradient used to re-run the whole inner problem at a theta the objective had just
  # been evaluated at.  It now reuses that evaluation, as the FOCEi gradient does, but only
  # at the very theta it was taken at.
  .pois <- function() {
    ini({
      tint <- 1.2
      tslp <- 0.5
      eta.int ~ 0.4
      eta.slp ~ 0.2
    })
    model({
      lam <- exp(tint + eta.int + (tslp + eta.slp) * x)
      ll(cp) ~ DV * log(lam) - lam - lgamma(DV + 1)
    })
  }
  .dat <- function() {
    rxode2::rxWithSeed(42, {
      do.call(
        rbind,
        lapply(seq_len(25), function(i) {
          x <- rxode2::rxnorm(n = 6)
          e1 <- rxode2::rxnorm(0, sqrt(0.4))
          e2 <- rxode2::rxnorm(0, sqrt(0.2))
          lam <- exp(1.2 + e1 + (0.5 + e2) * x)
          dv <- vapply(lam, function(l) as.numeric(rxode2::rxpois(l)), numeric(1))
          data.frame(ID = i, TIME = seq_len(6), DV = dv, x = x, EVID = 0)
        })
      )
    })
  }

  test_that("laplace ll() gradient reuses the objective at the same theta, and only there", {
    skip_on_cran()
    out <- new.env()
    # objective at A, gradient at A, objective at B, gradient at A, objective at A, gradient at A
    probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      f0 <- fn(par)
      out$g0 <- gr(par)
      fn(par + 0.02)
      out$gB <- gr(par)
      fn(par)
      out$gC <- gr(par)
      list(par = par, x = par, value = f0, objective = f0, convergence = 0L, message = "probe", iterations = 1L)
    }
    f <- suppressMessages(suppressWarnings(nlmixr2(
      .pois,
      .dat(),
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        fast = TRUE,
        calcTables = FALSE,
        outerOpt = -1L,
        outerOptFun = probe,
        outerOptTxt = "probe"
      )
    )))
    expect_equal(f$env$nAnalyticGrad, 3L)
    expect_equal(f$env$nAnalyticGradDirect, 3L)
    # gradients 1 and 3 follow an evaluation at their own theta; 2 follows one elsewhere
    expect_equal(f$env$nGradObjReused, 2L)
    # the evaluation at B does not leak into the gradient at A
    expect_equal(out$gB, out$g0, tolerance = 1e-6)
    expect_equal(out$gC, out$g0, tolerance = 1e-6)
  })

  test_that("a laplace ll() fit takes every gradient from the objective's own evaluation", {
    skip_on_cran()
    f <- suppressMessages(suppressWarnings(nlmixr2(
      .pois,
      .dat(),
      "laplace",
      laplaceControl(print = 0L, covMethod = "", fast = TRUE, calcTables = FALSE)
    )))
    expect_gt(f$env$nAnalyticGradDirect, 0L)
    expect_equal(f$env$nGradObjReused, f$env$nAnalyticGrad)
  })
})
