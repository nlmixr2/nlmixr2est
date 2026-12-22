nmTest({
  test_that("the outer Hessian reuses the EBEs of the objective evaluated at the same theta", {
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .run <- function() {
      .out <- NULL
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        if (is.null(.out)) {
          fn(par)
          gr(par)
          .a <- control$hessian(par) # right after the objective at par: its EBEs are reused
          .b <- control$hessian(par) # again, nothing evaluated in between
          fn(par * 1.01) # the last objective is now elsewhere
          .c <- control$hessian(par) # the objective is evaluated again at par
          .out <<- list(a = .a, b = .b, c = .c)
        }
        list(x = par, convergence = 0L, message = "probe")
      }
      withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
        suppressMessages(suppressWarnings(nlmixr2(
          one,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            print = 0L,
            calcTables = FALSE,
            covMethod = "",
            sigdig = 6L,
            fast = TRUE,
            outerOpt = .probe,
            rxControl = rxode2::rxControl(method = "liblsoda")
          )
        )))
      })
      .out
    }
    .d <- .run()
    expect_true(is.matrix(.d$a) && all(is.finite(.d$a)))
    expect_identical(.d$a, .d$b)
    expect_equal(.d$c, .d$a, tolerance = 1e-6)
  })
})

nmTest({
  test_that("the eta Hessian kept from the inner solve gives the objective of a fresh evaluation at the same etas", {
    one <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, calcTables = FALSE, covMethod = "", maxOuterIterations = 0L, ...)
      )))
    }
    # at the mode the inner solve's own H and factor are reused; with no inner iterations they are computed anew
    .solved <- .fit()
    .fresh <- .fit(maxInnerIterations = 0L, etaMat = as.matrix(.solved$eta[, c("eta.ka", "eta.cl")]))
    expect_equal(.fresh$objective, .solved$objective, tolerance = 1e-10)
  })
})
