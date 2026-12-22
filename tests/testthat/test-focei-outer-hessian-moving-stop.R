# The outer Hessian's third derivatives are differences along each eta.  The second derivatives jump
# where an observation meets the stop of an infusion whose duration has an eta, so a step across the
# stop must not enter the difference.
movingStopModel <- function() {
  ini({
    tcl <- log(2)
    tv <- log(10)
    tdur <- log(2)
    add.sd <- 0.5
    eta.cl ~ 0.1
    eta.dur ~ 0.1
  })
  model({
    cl <- exp(tcl + eta.cl)
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    dur(central) <- exp(tdur + eta.dur)
    cp <- central / v
    cp ~ add(add.sd)
  })
}

# The outer Hessians at two steps with eta = 0 kept, so every infusion stops 2 h after its start;
# `near` is the observation next to the stop.
movingStopHessians <- function(near, doses = 0, steps = c(1e-3, 1e-5)) {
  nd <- length(doses)
  data <- data.frame(
    ID = 1L,
    TIME = c(doses, 1, near, 3, 6, 10),
    DV = c(rep(NA, nd), 4.2, 8.9, 6.1, 4.1, 1.2),
    AMT = c(rep(100 / nd, nd), rep(0, 5)),
    RATE = c(rep(-2, nd), rep(0, 5)),
    EVID = c(rep(1L, nd), rep(0L, 5))
  )
  out <- NULL
  probe <- function(par, fn, gr, lower, upper, control) {
    fn(par)
    out <<- lapply(steps, function(h) tryCatch(control$hessian(par, relStep = h), error = conditionMessage))
    list(x = par, convergence = 0L, message = "probe")
  }
  withr::with_options(
    list(nlmixr2est.outerHessianSweep = FALSE),
    .nlmixr(
      movingStopModel,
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

test_that("an observation within a difference step of an estimated infusion stop keeps the outer Hessian", {
  skip_on_cran()
  # the step 1e-3 moves the stop by 2e-3, the step 1e-5 by 2e-5
  for (near in c(1.9995, 2.0005, 1.9985, 2.0015, 1.9)) {
    h <- movingStopHessians(near)
    expect_equal(h[[1]], h[[2]], tolerance = 1e-4, info = paste("observation at", near))
  }
})

test_that("every element takes the same side when the observation is almost at the stop", {
  skip_on_cran()
  # the Hessian is continuous up to the stop on the observation's own side
  for (sgn in c(-1, 1)) {
    at <- movingStopHessians(2 + sgn * 1e-7, steps = 1e-3)[[1]]
    by <- movingStopHessians(2 + sgn * 1e-4, steps = 1e-5)[[1]]
    expect_equal(at, by, tolerance = 1e-3, info = paste("side", sgn))
  }
})

test_that("an observation between two moving stops takes a smaller step or says why not", {
  skip_on_cran()
  h <- movingStopHessians(2.0003, doses = c(0, 6e-4))
  expect_equal(h[[1]], h[[2]], tolerance = 1e-4)
  h <- movingStopHessians(2.000001, doses = c(0, 2e-6), steps = 1e-3)
  expect_match(h[[1]], "between two event times")
})
