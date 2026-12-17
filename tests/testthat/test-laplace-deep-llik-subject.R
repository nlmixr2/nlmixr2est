nmTest({
  # A subject whose log-likelihood at the initial estimates is below about -745 (here an
  # endpoint without an eta that the model cannot follow) took the bad-solve penalty:
  # the Laplace sum was formed as log(exp(llik)), and exp() underflows to 0.  With every
  # subject like this the fit stopped with "ODE solve failed"; with a subject that has no
  # such records the others got the penalty without a message.
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tb <- 0.5
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      add2.sd <- 0.5
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      b <- exp(tb)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ag <- depot * b / 10
      cp ~ add(add.sd)
      ag ~ add(add2.sd) | agt
    })
  }
  .data <- function() {
    d <- nlmixr2data::theo_sd
    names(d) <- tolower(names(d))
    d$dvid <- "cp"
    o <- d[d$evid == 0 & d$time > 0, ]
    o$dvid <- "agt"
    o$dv <- 5 + rxode2::rxWithSeed(2, rxode2::rxnorm(n = nrow(o)))
    d <- rbind(d, o)
    d <- d[d$id %in% 1:3, ]
    d[order(d$id, d$time, -d$evid), ]
  }
  .fit <- function(d, est = "laplace", fast = FALSE) {
    .ctl <- if (est == "laplace") {
      laplaceControl(fast = fast, print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
    } else if (est == "agq") {
      agqControl(nAGQ = 3, print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
    } else {
      foceiControl(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
    }
    suppressWarnings(suppressMessages(nlmixr2(.mod, d, est, .ctl)))$objf
  }

  test_that("a subject with a very negative llik keeps its value; the objective is the sum", {
    skip_on_cran()
    d <- .data()
    sep <- vapply(1:3, function(i) .fit(d[d$id == i, ]), numeric(1))
    # each subject's llik is below -745, where exp() underflows to 0
    expect_true(all(is.finite(sep)) && all(sep > 2 * 745))
    expect_equal(.fit(d), sum(sep), tolerance = 1e-6)
    expect_equal(.fit(d, fast = TRUE), sum(sep), tolerance = 1e-6)
    # the Laplace and FOCEI objectives differ by the inner Hessian only
    expect_equal(.fit(d, "focei"), sum(sep), tolerance = 1e-3)
  })

  test_that("AGQ: the quadrature nodes of a very negative llik subject sum on the log scale", {
    skip_on_cran()
    d <- .data()
    sep <- vapply(1:3, function(i) .fit(d[d$id == i, ], "agq"), numeric(1))
    expect_true(all(is.finite(sep)) && all(sep > 2 * 745))
    expect_equal(.fit(d, "agq"), sum(sep), tolerance = 1e-6)
  })

  test_that("one subject without records of the second endpoint", {
    skip_on_cran()
    d <- .data()
    d <- d[!(d$id == 3 & d$dvid == "agt"), ]
    sep <- vapply(1:3, function(i) .fit(d[d$id == i, ]), numeric(1))
    expect_equal(.fit(d), sum(sep), tolerance = 1e-6)
  })
})
