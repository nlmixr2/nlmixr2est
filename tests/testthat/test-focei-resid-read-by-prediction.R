# A residual-error parameter that the prediction, f(), alag(), an ODE or an initial value also reads moves the
# predictions: the analytic gradient and covariance have to give it the derivative of a structural parameter
# (nlmixr2/nlmixr2est#2699).
nmTest({
  .data <- do.call(
    rbind,
    lapply(1:4, function(i) {
      t <- c(0.5, 1, 2, 4, 8, 12)
      cp <- 100 / 30 * exp(-exp(1 + c(-0.3, 0.1, 0.2, -0.1)[i]) / 30 * t)
      rbind(
        data.frame(ID = i, TIME = 0, DV = 0, AMT = 100, EVID = 1),
        data.frame(ID = i, TIME = t, DV = cp + c(1, 0.2, 1, 0.1, 0.9, 0.7), AMT = 0, EVID = 0)
      )
    })
  )
  .model <- function(sd) {
    # without the source reference, which still reads .(sd)
    utils::removeSource(eval(bquote(function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        add.sd <- .(sd)
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        f(central) <- exp(-0.05 * add.sd)
        cp <- central / v + 0.2 * add.sd
        cp ~ add(add.sd)
      })
    })))
  }
  .fit <- function(sd, ..., ui = .model(sd), outer = 0L) {
    suppressMessages(suppressWarnings(nlmixr2(
      ui,
      .data,
      "focei",
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        maxOuterIterations = outer,
        rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11),
        ...
      )
    )))
  }

  test_that("the analytic gradient of a residual parameter that the prediction reads equals differences", {
    skip_on_cran()
    h <- 1e-4
    fd <- (.fit(0.7 + h, fast = FALSE, covMethod = "")$objective -
      .fit(0.7 - h, fast = FALSE, covMethod = "")$objective) /
      (2 * h)
    for (adj in c(FALSE, TRUE)) {
      g <- nlmixr2ObjGrad(.fit(0.7, fast = TRUE, covMethod = "", adjointGrad = adj))$gradient
      expect_equal(g[["add.sd"]], fd, tolerance = 1e-3, info = paste("adjointGrad", adj))
    }
  })

  test_that("and so do its analytic standard errors", {
    skip_on_cran()
    # at the optimum, where the information is positive definite
    opt <- .fit(0.7, fast = FALSE, covMethod = "", outer = 500L)$finalUi
    an <- .fit(0.7, fast = TRUE, covMethod = "analytic", ui = opt)
    num <- .fit(0.7, fast = FALSE, covMethod = "r", hessEps = 1e-4, ui = opt)
    expect_equal(an$covMethod, "analytic (full)")
    n <- intersect(rownames(an$cov), rownames(num$cov))
    expect_true("add.sd" %in% n)
    expect_equal(sqrt(diag(an$cov))[n], sqrt(diag(num$cov))[n], tolerance = 1e-2)
  })

  test_that("a residual parameter only a reporting line reads stays a residual one", {
    skip_on_cran()
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3.4
        eta.cl ~ 0.09
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(central) <- -cl / v * central
        cp <- central / v
        ratio <- cp / add.sd
        cp ~ add(add.sd)
      })
    }
    expect_identical(.foceiResidReadThetas(rxode2::rxode2(one)), integer(0))
    expect_identical(.foceiResidReadThetas(rxode2::rxode2(.model(0.7))), 3L)
  })
})
