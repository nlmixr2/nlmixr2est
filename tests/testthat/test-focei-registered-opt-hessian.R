test_that("a registered optimizer with hessian = TRUE gets the same outer Hessian grid as outerOpt = <function>", {
  skip_on_cran()
  model <- function() {
    ini({
      level <- 0.2
      error <- fix(0.5)
      etaLevel ~ 0.2
    })
    model({
      prediction <- exp(level + etaLevel)
      prediction ~ add(error)
    })
  }
  data <- data.frame(
    ID = c(1, 1, 2, 2),
    TIME = c(1, 2, 1, 2),
    DV = c(1.5, 1.7, 0.8, 1),
    AMT = 0,
    EVID = 0
  )
  seen <- list()
  optimizer <- function(label) {
    function(par, fn, gr, lower, upper, control, ...) {
      fn(par)
      seen[[label]] <<- tryCatch(
        control$hessian(par),
        error = function(e) conditionMessage(e)
      )
      list(x = par, convergence = 0L, message = "Hessian probe")
    }
  }
  fit <- function(outerOpt) {
    .nlmixr(
      model,
      data,
      "focei",
      control = foceiControl(
        fast = TRUE,
        outerOpt = outerOpt,
        innerOpt = "n1qn1",
        epsilon = 1e-10,
        maxInnerIterations = 1000L,
        print = 0,
        covMethod = "",
        calcTables = FALSE
      )
    )
  }
  fit(optimizer("custom"))
  name <- "hessProbeRegistered"
  foceiOuterOptRegister(
    name,
    optimizer("registered"),
    gradient = TRUE,
    hessian = TRUE
  )
  withr::defer(rm(list = name, envir = .foceiOuterOptRegistry()))
  fit(name)
  expect_true(is.matrix(seen$custom))
  expect_equal(seen$registered, seen$custom, tolerance = 1e-8)
  expect_true(.foceiOuterOptUserHessian(name))
  expect_false(.foceiOuterOptUserHessian("nlminb"))
  expect_false(.foceiOuterOptUserHessian("custom"))
  expect_false(.foceiOuterOptUserHessian(NULL))
  foceiOuterOptRegister("hessProbeNoHess", optimizer("nohess"), gradient = TRUE)
  withr::defer(rm(list = "hessProbeNoHess", envir = .foceiOuterOptRegistry()))
  expect_false(.foceiOuterOptUserHessian("hessProbeNoHess"))
  fit("hessProbeNoHess")
  expect_true(is.character(seen$nohess))
  expect_match(seen$nohess, "hessian = TRUE", fixed = TRUE)
})

test_that("foceiOuterOptRegister() refuses hessian = TRUE for a derivative-free optimizer", {
  expect_error(
    foceiOuterOptRegister(
      "hessNoGrad",
      function(par, fn, gr, ...) NULL,
      gradient = FALSE,
      hessian = TRUE
    ),
    "needs 'gradient = TRUE'"
  )
  expect_false("hessNoGrad" %in% .foceiOuterOptNames())
})

test_that("the registration hint is only added where registering with hessian = TRUE helps", {
  refused <- function(theta, relStep = 1e-3) stop("analytical outer Hessian unavailable (status -4): no grid")
  point <- function(theta, relStep = 1e-3) stop("analytical outer Hessian unavailable (status -2): bad point")
  register <- function(name, gradient) {
    foceiOuterOptRegister(name, function(par, fn, gr, ...) NULL, gradient = gradient)
    withr::defer(rm(list = name, envir = .foceiOuterOptRegistry()), testthat::teardown_env())
  }
  register("hintGrad", TRUE)
  register("hintFree", FALSE)
  msg <- function(name, f) tryCatch(.foceiOuterHessianFun(name, f)(1), error = conditionMessage)
  expect_match(msg("hintGrad", refused), "hessian = TRUE", fixed = TRUE)
  expect_false(grepl("hessian = TRUE", msg("hintFree", refused), fixed = TRUE))
  expect_false(grepl("hessian = TRUE", msg("hintGrad", point), fixed = TRUE))
})

test_that("adjointGrad with an optimizer registered with hessian = TRUE runs forward and serves control$hessian", {
  skip_on_cran()
  skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
  model <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.4
      eta.cl ~ 0.07
      eta.v ~ 0.02
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  seen <- NULL
  name <- "hessAdjointProbe"
  foceiOuterOptRegister(
    name,
    function(par, fn, gr, lower, upper, control, ...) {
      fn(par)
      seen <<- tryCatch(control$hessian(par), error = conditionMessage)
      list(x = par, convergence = 0L, message = "Hessian probe")
    },
    gradient = TRUE,
    hessian = TRUE
  )
  withr::defer(rm(list = name, envir = .foceiOuterOptRegistry()))
  .nlmixr(
    model,
    nlmixr2data::theo_sd,
    "focei",
    control = foceiControl(
      fast = TRUE,
      adjointGrad = TRUE,
      outerOpt = name,
      print = 0,
      covMethod = "",
      calcTables = FALSE
    )
  )
  expect_true(is.matrix(seen), info = paste(as.character(seen), collapse = " "))
})
