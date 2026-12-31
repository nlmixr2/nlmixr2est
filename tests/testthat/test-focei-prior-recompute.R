nmTest({
  test_that("a fit evaluated again keeps the invWishart() scale of ini()", {
    skip_on_cran()
    mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        prior(eta.cl) ~ invWishart(4)
        eta.v ~ 0.1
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
    .fit <- function(est, covMethod) {
      suppressMessages(suppressWarnings(
        nlmixr2(mod, nlmixr2data::theo_sd, est, foceiControl(print = 0L, covMethod = covMethod))
      ))
    }
    .se <- function(f) sqrt(diag(f$cov))
    ref <- .fit("focei", "r")

    # computed after the fit
    later <- .fit("focei", "")
    suppressMessages(suppressWarnings(setCov(later, "r (full)")))
    expect_equal(.se(later), .se(ref), tolerance = 0.02)

    # the post-fit recompute of a mu-referenced fit
    mu <- .fit("ifocei", "r")
    expect_equal(.se(mu), .se(ref), tolerance = 0.05)

    # an objective added later has the prior of ini() too; with an additive error
    # FOCE is the FOCEi objective the fit reports
    obj <- ref$objective
    suppressMessages(suppressWarnings(setOfv(ref, "FOCE")))
    expect_equal(ref$objDf["FOCE", "OBJF"], obj, tolerance = 1e-5)
    expect_equal(
      .nlmixr2PriorUi(ref$ui, .nlmixr2IniWritten(ref))$iniDf$est[which(ref$ui$iniDf$name == "eta.cl")],
      0.3
    )
  })
  test_that("a re-run of a fit cannot leave out which fit it re-runs", {
    # without the fit the final omega is silently the invWishart() scale
    expect_error(.nlmixr2PriorGateBypass(NULL), "fit")
  })
})

nmTest({
  .priorModel <- function(om, prior = "prior(eta.cl) ~ invWishart(4)") {
    eval(parse(
      text = sprintf(
        "function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.cl ~ %s
        %s
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }",
        om,
        prior
      )
    ))
  }
  .ctl <- foceiControl(print = 0L, maxOuterIterations = 0L, covMethod = "")
  .run <- function(om) {
    suppressWarnings(suppressMessages(nlmixr2(.priorModel(om), nlmixr2data::theo_sd, "focei", .ctl)))
  }

  test_that("an output pass outside a fit does not read an earlier fit's omega", {
    .out <- function() {
      suppressWarnings(suppressMessages(nlmixr2CreateOutputFromUi(
        .priorModel(0.1),
        data = nlmixr2data::theo_sd,
        control = .ctl,
        est = "focei"
      )))$objf
    }
    .run(0.1)
    .same <- .out()
    .run(0.3)
    expect_equal(.out(), .same, tolerance = 1e-8)
  })

  test_that("a fitComplete listener during nlmixr2ObjGrad() does not fit with the other fit's prior", {
    skip_if_not(.nlmixr2EventBus())
    .alone <- .run(0.1)$objf
    a <- .run(0.3)
    .seen <- new.env()
    .seen$objf <- numeric()
    .busy <- FALSE
    rxode2::rxEventListen("nlmixr2estPriorTest", function(event, ...) {
      if (.busy) {
        return(invisible())
      }
      .busy <<- TRUE
      on.exit(.busy <<- FALSE)
      .seen$objf <- c(.seen$objf, .run(0.1)$objf)
    })
    on.exit(rxode2::rxEventUnlisten("nlmixr2estPriorTest"))
    suppressWarnings(suppressMessages(nlmixr2ObjGrad(a)))
    # the re-run inside is silent; a fit a listener does run has its own prior
    expect_equal(setdiff(round(.seen$objf, 6), round(.alone, 6)), numeric())
  })

  test_that("the objective of an imp fit keeps its priorMethod", {
    .imp <- function(mod) {
      suppressWarnings(suppressMessages(nlmixr2(
        mod,
        nlmixr2data::theo_sd,
        "imp",
        impControl(print = 0L, covMethod = "", nIter = 10L, priorMethod = "none", calcTables = FALSE)
      )))
    }
    expect_equal(.imp(.priorModel(0.3))$objf, .imp(.priorModel(0.3, ""))$objf, tolerance = 1e-4)
  })
})
