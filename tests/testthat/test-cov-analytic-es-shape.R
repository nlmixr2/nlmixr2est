# The analytic covariance solves its augmented model through rxSolve(), which
# installs that model's event-sensitivity shape.  When the analytic R is declined
# the finite-difference steps that follow must run under the shape the fit had,
# not the augmented model's wider one (heap overrun, "free(): invalid next size").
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
    .save <- rxode2:::.rxEventSensShapeSave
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
    # compare the dims and the function pointers; bytes 37 to 40 are struct padding
    .keep <- c(1:36, 41:length(.seen$before))
    expect_identical(.seen$after[.keep], .seen$before[.keep])
  })

  # The standalone foceiCovAnalytic() (and every other solve of an augmented model that goes
  # through rxSolve) must leave the shape it found, too.
  test_that("a standalone foceiCovAnalytic() leaves the event-sensitivity shape as it found it", {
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
    # a solve of the fit's own model installs its event-sensitivity shape
    .p <- c(.fit$fixef, setNames(rep(0, nrow(.fit$omega)), rownames(.fit$omega)))
    suppressWarnings(rxode2::rxSolve(.fit$ui, .p, nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ],
                                     omega = NULL, sigma = NULL, returnType = "data.frame"))
    .before <- rxode2:::.rxEventSensShapeSave()
    suppressMessages(suppressWarnings(foceiCovAnalytic(.fit)))
    .after <- rxode2:::.rxEventSensShapeSave()
    .keep <- c(1:36, 41:length(.before))
    expect_identical(.after[.keep], .before[.keep])
  })
})
