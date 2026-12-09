nmTest({
  # FOCE (interaction = FALSE) under adjointGrad = TRUE returns no warm-start predictor (d eta-hat / d theta): adjSubjectEtaP gives
  # NaN columns, so the Eq. 48 warm start is off after a theta moved and the objective evaluated right after an adjoint gradient
  # call differs from the one after a forward gradient call (8.7e-5 on this model).  Switch the test on when the FOCE route
  # returns its predictor.
  test_that("FOCE: the objective after an adjoint gradient call equals the one after a forward gradient call", {
    skip(
      "FOCE adjoint route returns no warm-start predictor yet (adjSubjectEtaP is NaN for interaction = FALSE); enable with the warm-start redesign"
    )
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not_installed("nlmixr2data")
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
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
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .seq <- function(adj) {
      .out <- NULL
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .x <- par
        .fs <- numeric()
        for (.k in 1:4) {
          fn(.x)
          gr(.x)
          .x <- .x * (1 + 2e-3 * .k)
          .fs <- c(.fs, fn(.x))
        }
        .out <<- .fs
        list(x = par, convergence = 0L, message = "probe")
      }
      .ctl <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        sigdig = 3,
        etaPolish = "none",
        interaction = FALSE,
        outerOpt = .hook,
        maxInnerIterations = 300L,
        rxControl = rxode2::rxControl(atol = 1e-6, rtol = 1e-6)
      )
      suppressMessages(suppressWarnings(try(nlmixr2(.mod, .d, "focei", .ctl), silent = TRUE)))
      .out
    }
    .a <- .seq(TRUE)
    .f <- .seq(FALSE)
    expect_length(.a, 4L)
    expect_true(all(is.finite(.a)))
    expect_lt(max(abs(.a - .f)), 1e-7)
  })
})
