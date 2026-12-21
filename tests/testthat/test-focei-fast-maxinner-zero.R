# maxInnerIterations = 0 evaluates the objective at the etas given.  The fast route's
# analytic gradient stores an objective-Lagrangian multiplier; its u'score term is first
# order in the distance from the mode, so at fixed (non-mode) etas it moved the fast
# objective far from the fast = FALSE value (a subject 44.70 against 219.45).
nmTest({
  test_that("fast = TRUE and fast = FALSE agree at maxInnerIterations = 0", {
    .m <- function() {
      ini({
        tcl <- 0.5; tv <- 2; tka <- 0.1; add.sd <- 0.2
        eta.cl ~ 0.1
        eta.v ~ 0.1
      })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v
        cp ~ add(add.sd)
      })
    }
    .t <- c(1, 2.5, 4, 7, 9, 14, 20)
    .d <- rxode2::rxWithSeed(
      11,
      do.call(
        rbind,
        lapply(1:4, function(i) {
          .y <- 100 / exp(2 + 0.3 * rxode2::rxnorm(1)) * exp(-0.1 * .t) + rxode2::rxnorm(length(.t), sd = 0.5)
          rbind(
            data.frame(ID = i, TIME = 0, EVID = 1, AMT = 100, CMT = "depot", DV = NA_real_),
            data.frame(ID = i, TIME = .t, EVID = 0, AMT = 0, CMT = "central", DV = .y)
          )
        })
      )
    )
    withr::local_options(nlmixr2est.objLagrangian = NULL)
    .fit <- function(fast) {
      suppressMessages(suppressWarnings(nlmixr2(
        .m,
        .d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = fast,
          etaPolish = "none",
          adjointGrad = FALSE,
          maxOuterIterations = 0L,
          maxInnerIterations = 0L,
          rxControl = rxode2::rxControl(method = "dop853", atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
    }
    .f0 <- .fit(FALSE)
    .f1 <- .fit(TRUE)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-6)
    expect_gt(.f1$env$nAnalyticGradDirect, 0)
    expect_true(all(unlist(.f0$eta[, -1]) == 0))
    expect_true(all(unlist(.f1$eta[, -1]) == 0))
  })
})
