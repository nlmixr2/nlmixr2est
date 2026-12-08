nmTest({
  test_that("FOCE nonmem with etaPolish = 'none' stops the eta Newton at the noise floor", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # The proportional error makes R depend on f0, so the Newton runs on every gradient.
    m <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
        prop.sd <- 0.2
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    ctl <- function(maxOuter) {
      foceiControl(
        fast = TRUE,
        etaPolish = "none",
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        maxOuterIterations = maxOuter
      )
    }
    fit <- suppressMessages(suppressWarnings(nlmixr2(m, d, "foce", ctl(5L))))
    nStall <- unname(fit$env$nNewtonStall)
    nBack <- unname(fit$env$nNewtonFail[["backtrack"]])
    expect_gt(nStall, 0L)
    # A stall reached by exhausting the halvings costs 8 backtracks; the noise-floor stop
    # costs none (without it this fit stalls 3 times over 71 backtracks).
    expect_lt(nBack, 8L * nStall)
    expect_equal(unname(fit$env$nFDGradFast), 0L)
    # the etas it stops at still give the gradient of the objective
    g <- .foceiGradDirect(fit)
    base <- fixef(fit)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(fit$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(ui2, d, "foce", ctl(0L))))$objf
    }
    h <- 1e-3 # 1e-4 differences the objective's own noise at sigdig 3
    fd <- vapply(
      names(base),
      function(nm) (ofvAt(nm, base[nm] + h) - ofvAt(nm, base[nm] - h)) / (2 * h),
      numeric(1)
    )
    expect_equal(unname(g[names(base)]), unname(fd), tolerance = 0.02)
  })
})
