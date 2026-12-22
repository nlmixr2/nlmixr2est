# The outer Hessian's third derivatives are differences along each eta.  The second derivatives jump
# where an observation meets the stop of an infusion whose duration has an eta, so a step across the
# stop must not enter the difference.
test_that("an observation within a difference step of an estimated infusion stop keeps the outer Hessian", {
  skip_on_cran()
  model <- function() {
    ini({ tcl <- log(2); tv <- log(10); tdur <- log(2); add.sd <- 0.5
          eta.cl ~ 0.1; eta.dur ~ 0.1 })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      dur(central) <- exp(tdur + eta.dur)
      cp <- central / v
      cp ~ add(add.sd)
    })
  }
  # eta = 0 is kept, so the infusion stops at 2; `near` is the observation next to the stop
  hessians <- function(near) {
    data <- data.frame(
      ID = 1L,
      TIME = c(0, 1, near, 3, 6, 10),
      DV = c(NA, 4.2, 8.9, 6.1, 4.1, 1.2),
      AMT = c(100, 0, 0, 0, 0, 0),
      RATE = c(-2, 0, 0, 0, 0, 0),
      EVID = c(1L, 0L, 0L, 0L, 0L, 0L)
    )
    out <- NULL
    probe <- function(par, fn, gr, lower, upper, control) {
      fn(par)
      out <<- lapply(c(1e-3, 1e-5), function(h) control$hessian(par, relStep = h))
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::with_options(
      list(nlmixr2est.outerHessianSweep = FALSE),
      .nlmixr(
        model,
        data,
        "focei",
        control = foceiControl(
          fast = TRUE,
          outerOpt = probe,
          print = 0,
          covMethod = "",
          calcTables = FALSE,
          etaMat = matrix(0, 1, 2),
          maxInnerIterations = 0L,
          etaPolish = "none",
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
        )
      )
    )
    out
  }
  # the step 1e-3 moves the stop by 2e-3, the step 1e-5 does not reach the observation
  for (near in c(1.9995, 2.0005, 1.9985, 2.0015, 1.9)) {
    h <- hessians(near)
    expect_equal(h[[1]], h[[2]], tolerance = 1e-4, info = paste("observation at", near))
  }
})
