nmTest({
  # The carried polish curvature must not make the objective depend on the order of evaluations
  test_that("the objective at a theta is the same after any evaluation history (etaPolish carry)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    model <- function() {
      ini({ tka <- .45; tcl <- 1; tv <- 3.45; add.sd <- .7; eta.ka ~ .6; eta.cl ~ .3; eta.v ~ .1 })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    for (fast in c(TRUE, FALSE)) {
      res <- NULL
      optimizer <- function(par, fn, gr, ...) {
        B <- par + c(.05, -.03, .04, .02, 0, 0, 0)[seq_along(par)]
        C <- par - c(.04, -.05, .02, 0, 0, 0, 0)[seq_along(par)]
        a1 <- fn(par)
        gr(par)
        fn(B)
        gr(B)
        a2 <- fn(par)
        fn(C)
        a3 <- fn(par)
        res <<- c(a1, a2, a3)
        list(x = par, convergence = 0L, message = "history")
      }
      fit <- suppressWarnings(suppressMessages(nlmixr2(
        model, nlmixr2data::theo_sd, "focei",
        foceiControl(
          fast = fast, outerOpt = optimizer, innerOpt = "trust", etaPolish = "newton1",
          mceta = 0, maxOuterIterations = 10, maxInnerIterations = 100,
          print = 0, covMethod = "", calcTables = FALSE
        )
      )))
      expect_length(res, 3)
      expect_identical(res[2], res[1])
      expect_identical(res[3], res[1])
    }
  })
})
