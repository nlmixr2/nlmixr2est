# The analytic covariance solves its augmented model through rxSolve(), which
# installs that model's event-sensitivity shape.  When the analytic R is declined
# the finite-difference steps that follow must run under the shape the fit had,
# not the augmented model's wider one (heap overrun, "free(): invalid next size").
# The saved shape buffer (.foceiEsShapeSave()) holds live function pointers that move
# when a model DLL is re-loaded, so its bytes cannot be compared.  The shape that matters
# is the installed dims (active, nState, nParam, nParam2, nParam3, useCalcJac).
.esDims <- function() {
  get(".rxGetEventSensDims", envir = asNamespace("rxode2"))()
}

nmTest({
  test_that("a declined analytic covariance leaves the event-sensitivity shape as it found it", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.05
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .save <- .esDims
    .calc <- .foceiCalcRanalytic
    .sel <- .covSelectFocei
    .seen <- new.env()
    local_mocked_bindings(
      foceiRAllFR_ = function(...) NULL,
      .foceiCalcRanalytic = function(e) {
        .seen$before <- .save()
        .calc(e)
      },
      .covSelectFocei = function(...) {
        .seen$after <- .save()
        .sel(...)
      }
    )
    suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(covMethod = "analytic", print = 0L, maxOuterIterations = 0L, calcTables = FALSE),
      table = tableControl(cwres = FALSE, npde = FALSE)
    )))
    expect_false(is.null(.seen$before))
    expect_false(is.null(.seen$after))
    expect_identical(.seen$after, .seen$before)
  })

  # The rxSolve route of an augmented solve (pool declined) must leave the shape it found.
  test_that("the rxSolve route of foceiCovAnalytic() leaves the event-sensitivity shape as it found it", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tf <- 0
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.f ~ 0.05
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      "focei",
      foceiControl(covMethod = "r,s", print = 0L, fast = TRUE, maxOuterIterations = 0L, calcTables = FALSE),
      table = tableControl(cwres = FALSE, npde = FALSE)
    )))
    # start from the fit's own (active) shape, as the fit-wide load leaves it
    expect_true(rxode2::rxEventSensLoadModel(.fit$foceiModel$inner))
    expect_equal(.esDims()[["active"]], 1L)
    .before <- .esDims()
    .n <- 0L
    .rxs <- .foceiAnalyticRxSolve
    local_mocked_bindings(
      # decline the pool so the augmented model goes through rxSolve()
      vaeOuterSolve_ = function(...) NULL,
      .foceiAnalyticRxSolve = function(...) {
        .n <<- .n + 1L
        .rxs(...)
      }
    )
    suppressMessages(suppressWarnings(foceiCovAnalytic(.fit)))
    expect_gt(.n, 0L)
    expect_identical(.esDims(), .before)
  })
})
