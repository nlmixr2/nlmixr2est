# A fit with fast = TRUE registers the gradient's augmented model for the pooled
# solve.  The covariance builds its own model, whose columns are elsewhere: solved
# as the registered one, the residual variance was read from another column.

nmTest({
  .caMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.cl ~ 0.1
      eta.v ~ 0.1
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

  .caAddProp <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.5
      prop.sd <- 0.1
      eta.cl ~ 0.1
      eta.v ~ 0.1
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

  test_that("the analytic covariance of a fast = TRUE fit is that of fast = FALSE", {
    for (.mod in list(.caMod, .caAddProp)) {
      .fit <- function(fast, covMethod) {
        suppressWarnings(suppressMessages(nlmixr2(
          .mod,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(print = 0, calcTables = FALSE, covMethod = covMethod, fast = fast)
        )))
      }
      .fast <- .fit(TRUE, "analytic")
      expect_identical(.fast$covMethod, "analytic (full)")
      .slow <- .fit(FALSE, "analytic")
      expect_equal(sqrt(diag(.fast$cov)), sqrt(diag(.slow$cov)), tolerance = 0.02)
      .r <- .fit(TRUE, "r")
      .th <- rownames(.r$cov)
      expect_equal(sqrt(diag(.fast$cov))[.th], sqrt(diag(.r$cov)), tolerance = 0.05)
    }
  })
})
