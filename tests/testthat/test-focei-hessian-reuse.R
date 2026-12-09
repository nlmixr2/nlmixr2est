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
    .run <- function(block) {
    .out <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.out)) {
        fn(par)
        gr(par)
        .a <- control$hessian(par)        # right after the objective at par: its EBEs are reused
        .b <- control$hessian(par)        # again, nothing evaluated in between
        fn(par * 1.01)                    # the last objective is now elsewhere
        .c <- control$hessian(par)        # the objective is evaluated again at par
        .out <<- list(a = .a, b = .b, c = .c)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), {
      suppressMessages(suppressWarnings(nlmixr2(
        one,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(print = 0L, calcTables = FALSE, covMethod = "", sigdig = 6L, fast = TRUE, outerOpt = .probe,
                     rxControl = rxode2::rxControl(method = "liblsoda", lsodaSensBlock = block))
      )))
    })
    .out
    }
    .d <- .run(FALSE)
    expect_true(is.matrix(.d$a) && all(is.finite(.d$a)))
    expect_identical(.d$a, .d$b)
    expect_equal(.d$c, .d$a, tolerance = 1e-6)
    # the user's rxControl(lsodaSensBlock = TRUE) reaches the sweep's forward solve: the same Hessian within the solver tolerance
    .b <- .run(TRUE)
    expect_equal(.b$a, .d$a, tolerance = 1e-4)
  })
})
