nmTest({
  test_that("a subject past the standardized-eta bound starts from the extrapolated mode", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.1
        eta.cl ~ 0.02
        eta.v ~ 0.005
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # inner solves of n objectives, each after a gradient and a small step in theta
    solves <- function(n) {
      hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        for (i in seq_len(n)) {
          p <- par * (1 + 0.002 * i)
          fn(p)
          gr(p)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      ctl <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = TRUE,
        outerOpt = hook
      )
      f <- suppressWarnings(suppressMessages(nlmixr2(mod, nlmixr2data::theo_sd, "focei", control = ctl)))
      f$env$nInnerSolves[["inner"]]
    }
    perObjective <- (solves(9L) - solves(1L)) / (8 * 12)
    expect_lte(perObjective, 3.2)
  })
})
