# The post-fit tables solve each subject in a pool with the table model
# (ind_solve() with another model than the installed one); the steady-state
# solver must integrate that model, not the installed one: dop853's stage
# buffers are sized to the table model, and a wider installed model wrote past
# them ("free(): invalid next size", a crash in dop853Next).
nmTest({
  test_that("default FOCEi fit with tables on steady-state data (dop853, liblsoda)", {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101L] <- 1L
    .d$SS <- ifelse(.d$EVID == 1L, 1L, 0L)
    .d$II <- ifelse(.d$EVID == 1L, 24, 0)
    .ode <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45
        eta.cl ~ 0.1; eta.v ~ 0.05
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    for (.m in c("dop853", "liblsoda")) {
      .f <- suppressWarnings(suppressMessages(
        nlmixr2(
          .ode,
          .d,
          "focei",
          foceiControl(print = 0L, covMethod = "", maxOuterIterations = 3L, rxControl = rxControl(method = .m))
        )
      ))
      expect_true(is.finite(.f$objf), info = .m)
      expect_equal(nrow(as.data.frame(.f)), 132L, info = .m)
    }
  })
})
