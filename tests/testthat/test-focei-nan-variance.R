nmTest({
  # A NaN residual variance at one observation (here sqrt of a negative record covariate in the error model) must not be read
  # as a floored variance with zero derivatives: the analytic outer gradient declines the subject, so it is the (finite
  # difference) gradient of the objective as computed and not a finite number from a variance that was replaced.
  test_that("a NaN variance at one observation declines the analytic gradient instead of flooring it", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        sdr <- add.sd * (0.5 + sqrt(VX))
        cp ~ add(sdr)
      })
    }
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
    .d$VX <- 1
    .d$VX[which(.d$ID == 3 & .d$EVID == 0)[5]] <- -1
    .grad <- function(fast) {
      .st <- new.env()
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        .st$f <- fn(par)
        gr(par)
        .st$g <- as.numeric(gr(par))
        list(x = par, convergence = 0L, message = "probe")
      }
      .ctl <- foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = fast,
        sigdig = 8,
        etaPolish = "none",
        outerOpt = .hook,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
      )
      .f <- suppressMessages(suppressWarnings(nlmixr2(.mod, .d, "focei", .ctl)))
      list(g = .st$g, obj = .st$f, env = .f$env)
    }
    .a <- .grad(TRUE)
    .f <- .grad(FALSE)
    expect_equal(.a$obj, .f$obj, tolerance = 1e-8)
    expect_true(all(is.finite(.a$g)))
    # the subject did not get a floored variance's number: the evaluation declined, the subject was substituted by the
    # finite difference, or the objective penalized it (badSolveObjfAdj: constant there, so a zero gradient is exact)
    expect_true(.a$env$nAnalyticGradDirect == 0L || .a$env$nOuterFdInd > 0L || .a$env$nPenalSubjGrad > 0L)
    # and the gradient is the one of the objective (not a 1e21 from a replaced variance)
    expect_lt(max(abs(.a$g - .f$g)) / max(abs(.f$g)), 1e-2)
  })
})
