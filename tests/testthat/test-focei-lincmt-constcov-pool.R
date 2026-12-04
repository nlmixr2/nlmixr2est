nmTest({
  # A covariate that is constant within every subject on a linCmt() parameter
  # that also carries an eta (WT on CL) needs no sensitivity carry.  The carry
  # columns were built anyway; they made the inner model larger than the outer
  # one, the pooled outer solve was denied and the whole fit used a finite
  # difference gradient.
  test_that("linCmt() with a subject-constant covariate on an eta parameter keeps the analytic gradient", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder())
    .lin <- function() {
      ini({
        tka <- 0.45
        tcl <- 1.0
        tv <- 3.45
        wcov <- 0.5
        eta.ka ~ 0.2
        eta.cl ~ 0.15
        eta.v ~ 0.08
        add.sd <- 0.7
        prop.sd <- 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^wcov
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    d <- as.data.frame(nlmixr2data::theo_sd)
    ctl <- foceiControl(
      fast = TRUE,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 3L,
      rxControl = rxode2::rxControl(cores = 1L)
    )
    f <- suppressWarnings(suppressMessages(nlmixr2(.lin, d, "focei", ctl)))
    expect_gt(f$env$nAnalyticGradDirect, 0L)
    expect_equal(f$env$nFDGradFast, 0L)
  })
})
