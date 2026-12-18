# Forward analytic gradient for FOCE-AGQ (agqControl(interaction = FALSE), #2092): with an R
# that moves with neither the prediction nor eta, FOCE's frozen R is every node's R and the
# objective is FOCEI-AGQ's, so the FOCEI-AGQ kernel is its gradient.

nmTest({
  .foceAgqMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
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
  .ctl <- function(...) {
    agqControl(maxOuterIterations = 0L, maxInnerIterations = 500L, covMethod = "", calcTables = FALSE, print = 0L, ...)
  }

  test_that("additive FOCE-AGQ: forward analytic gradient equals FOCEI-AGQ's and central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .fF <- suppressMessages(nlmixr2(
      .foceAgqMod,
      .d,
      "agq",
      .ctl(nAGQ = 3L, fast = TRUE, interaction = FALSE, sigdig = 7)
    ))
    .fI <- suppressMessages(nlmixr2(.foceAgqMod, .d, "agq", .ctl(nAGQ = 3L, fast = TRUE, sigdig = 7)))
    expect_equal(.fF$objf, .fI$objf, tolerance = 1e-8)
    # and without the analytic route (no FOCEI eta polish on either side)
    .f0F <- suppressMessages(nlmixr2(.foceAgqMod, .d, "agq", .ctl(nAGQ = 3L, interaction = FALSE, sigdig = 7)))
    .f0I <- suppressMessages(nlmixr2(.foceAgqMod, .d, "agq", .ctl(nAGQ = 3L, sigdig = 7)))
    expect_equal(.f0F$objf, .f0I$objf, tolerance = 1e-8)
    .gF <- .foceiGradDirect(.fF)
    expect_false(is.null(.gF))
    expect_gt(attr(nlmixr2ObjGrad(.fF), "nAnalyticGradDirect"), 0)
    expect_equal(unname(.gF), unname(.foceiGradDirect(.fI)), tolerance = 1e-6)
    .base <- fixef(.fF)
    .ofvAt <- function(nm, val) {
      .ui <- do.call(rxode2::ini, c(list(.fF$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(
        nlmixr2(.ui, .d, "agq", .ctl(nAGQ = 3L, interaction = FALSE, sigdig = 7))
      ))$objf
    }
    ## cached reference -- see helper-gradref.R
    .fd <- .gradRef("agq-foce-nAGQ3", function() {
      vapply(
        names(.base),
        function(nm) {
          h <- 3e-3 * max(abs(.base[[nm]]), 1)
          (.ofvAt(nm, .base[nm] + h) - .ofvAt(nm, .base[nm] - h)) / (2 * h)
        },
        numeric(1)
      )
    })
    expect_equal(unname(.gF[names(.base)]), unname(.fd), tolerance = 0.02)
  })

  test_that("FOCE-AGQ whose R reads the prediction or eta keeps finite differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .d <- nlmixr2data::theo_sd
    .prop <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd)
      })
    }
    .fP <- suppressMessages(nlmixr2(.prop, .d, "agq", .ctl(nAGQ = 2L, fast = TRUE, interaction = FALSE)))
    expect_null(.foceiGradDirect(.fP))
    # an additive sd with an eta: R moves with eta
    .etaSd <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        lsd <- log(0.7)
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.sd ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        sdv <- exp(lsd + eta.sd)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(sdv)
      })
    }
    .fE <- suppressMessages(nlmixr2(.etaSd, .d, "agq", .ctl(nAGQ = 2L, fast = TRUE, interaction = FALSE)))
    expect_null(.foceiGradDirect(.fE))
    # refused at set-up, before the in-inner eta polish could move the FOCE-AGQ modes
    expect_false(.foceAgqRConstant(rxode2::rxode2(.etaSd)))
    expect_false(.foceAgqRConstant(rxode2::rxode2(.prop)))
    expect_true(.foceAgqRConstant(rxode2::rxode2(.foceAgqMod)))
    # the error theta reassigned in model(): predDf still names no variable
    .reassigned <- function() {
      ini({
        tcl <- 1
        eta.cl ~ 0.1
        add.sd <- 0.7
        eta.sd ~ 0.1
      })
      model({
        cl <- exp(tcl + eta.cl)
        add.sd <- add.sd * exp(eta.sd)
        cp <- cl * t
        cp ~ add(add.sd)
      })
    }
    expect_false(.foceAgqRConstant(rxode2::rxode2(.reassigned)))
    .suppressed <- .reassigned
    body(.suppressed)[[3]][[2]][[3]] <- quote(add.sd ~ add.sd * exp(eta.sd))
    expect_false(.foceAgqRConstant(rxode2::rxode2(.suppressed)))
  })

  test_that("a fast FOCE-AGQ fit runs on the analytic gradient", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .f <- suppressMessages(nlmixr2(
      .foceAgqMod,
      nlmixr2data::theo_sd,
      "agq",
      agqControl(nAGQ = 2L, fast = TRUE, interaction = FALSE, print = 0L, covMethod = "", calcTables = FALSE)
    ))
    expect_true(is.finite(.f$objf))
    expect_gt(.f$env$nAnalyticGradDirect, 0)
    expect_false(any(grepl("analytic outer gradient declined", .f$runInfo)))
  })
})
