test_that("a registered gradient optimizer gets the same outer Hessian grid as outerOpt = <function>", {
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
  data <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), DV = c(1.5, 1.7, 0.8, 1), AMT = 0, EVID = 0)
  seen <- list()
  optimizer <- function(label) {
    function(par, fn, gr, lower, upper, control, ...) {
      fn(par)
      seen[[label]] <<- tryCatch(control$hessian(par), error = function(e) conditionMessage(e))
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
  foceiOuterOptRegister(name, optimizer("registered"), gradient = TRUE)
  withr::defer(rm(list = name, envir = nlmixr2est:::.foceiOuterOptRegistry()))
  fit(name)
  expect_true(is.matrix(seen$custom))
  expect_equal(seen$registered, seen$custom, tolerance = 1e-8)
  expect_true(nlmixr2est:::.foceiOuterOptUserGradient(name))
  expect_false(nlmixr2est:::.foceiOuterOptUserGradient("nlminb"))
  expect_false(nlmixr2est:::.foceiOuterOptUserGradient("custom"))
  expect_false(nlmixr2est:::.foceiOuterOptUserGradient(NULL))
  foceiOuterOptRegister("hessProbeNoGrad", optimizer("none"), gradient = FALSE)
  withr::defer(rm(list = "hessProbeNoGrad", envir = nlmixr2est:::.foceiOuterOptRegistry()))
  expect_false(nlmixr2est:::.foceiOuterOptUserGradient("hessProbeNoGrad"))
})
