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

  # The dropped carry stays exact when another slot varies within a subject:
  # ka reads a time-varying WT, cl a subject-constant CWT.  Ground truth is the
  # same model written as ODEs.
  test_that("a dropped constant-covariate carry matches the ODE twin with a time-varying ka", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder())
    d <- nlmixr2data::theo_sd
    d$CWT <- d$WT
    d$WT <- d$WT * exp(0.01 * d$TIME)
    .ode <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        wka <- 0.3
        wcl <- 0.75
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka) * (WT / 70)^wka
        cl <- exp(tcl + eta.cl) * (CWT / 70)^wcl
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .lin <- suppressMessages(rxode2::model(.ode, -d / dt(depot), -d / dt(center), cp <- linCmt()))
    .ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        sigdig = 4,
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        fast = TRUE,
        ...
      )
    }
    fl <- suppressMessages(suppressWarnings(nlmixr2(.lin, d, "focei", .ctl())))
    fo <- suppressMessages(suppressWarnings(nlmixr2(
      .ode,
      d,
      "focei",
      .ctl(rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10))
    )))
    expect_equal(fl$env$nFDGradFast, 0L)
    expect_equal(fl$objf, fo$objf, tolerance = 1e-6)
    gl <- .foceiGradDirect(fl)
    go <- .foceiGradDirect(fo)
    expect_false(is.null(gl))
    nm <- intersect(names(gl), names(go))
    expect_gt(length(nm), length(fixef(fl)))
    expect_equal(unname(gl[nm]), unname(go[nm]), tolerance = 1e-6)
  })
})
