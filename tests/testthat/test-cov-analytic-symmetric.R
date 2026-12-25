nmTest({
  # the analytic covariance, conditional-Hessian and AGQ Hessian models read each unordered
  # second-order pair once, so their sensitivity model asks rxode2 for the symmetric layout
  .mod <- function(dose = "") {
    force(dose)
    eval(parse(
      text = sprintf(
        "function() {
        ini({
          tka <- 0.4
          tcl <- 1
          tv <- 3.4
          add.sd <- 0.3
          eta.ka ~ 0.3
          eta.cl ~ 0.2
          eta.v ~ 0.1
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          %s
          cp <- center / v
          cp ~ add(add.sd)
        })
      }",
        dose
      )
    ))
  }
  .data <- function(rate = 0) {
    .testSeed(42)
    .tt <- c(0.5, 1, 2, 4, 8, 12)
    do.call(
      rbind,
      lapply(1:10, function(i) {
        rbind(
          data.frame(
            ID = i,
            TIME = 0,
            AMT = 100,
            RATE = rate,
            EVID = 1L,
            CMT = if (rate == 0) "depot" else "center",
            DV = NA_real_
          ),
          data.frame(
            ID = i,
            TIME = .tt,
            AMT = 0,
            RATE = 0,
            EVID = 0L,
            CMT = "center",
            DV = 3 * exp(-0.2 * .tt) + rnorm(length(.tt), 0, 0.3)
          )
        )
      })
    )
  }
  .covFit <- function(m, d) {
    rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
    .ctl <- foceiControl(print = 0L, calcTables = FALSE, covMethod = "analytic", maxOuterIterations = 0L)
    .nlmixr(m, d, "focei", .ctl)
  }
  .states <- function() {
    vapply(
      ls(.foceiAnalyticAugCache, all.names = TRUE),
      function(k) {
        .am <- get(k, envir = .foceiAnalyticAugCache)
        if (is.list(.am) && !is.null(.am$augMod)) length(rxode2::rxState(.am$augMod)) else NA_integer_
      },
      integer(1)
    )
  }
  .full <- function(s, ..., prune = isTRUE(s$..nmSensPrune), symmetric = FALSE) {
    rxode2::.rxSens(s, ..., prune = prune)
  }

  .symOk <- "symmetric" %in% names(formals(rxode2::.rxSens))
  # the full ordered grid of a dosed or mtime() model
  .ordered <- function() FALSE

  test_that("the analytic covariance matches the full ordered grid with fewer states", {
    skip_on_cran()
    skip_if_not(.symOk, "rxode2 without .rxSens(symmetric =)")
    .d <- .data()
    .sym <- .covFit(.mod(), .d)
    .nSym <- max(.states(), na.rm = TRUE)
    testthat::local_mocked_bindings(.nmRxSens = .full, .package = "nlmixr2est")
    .ful <- .covFit(.mod(), .d)
    .nFul <- max(.states(), na.rm = TRUE)
    expect_equal(.sym$cov, .ful$cov, tolerance = 1e-8)
    expect_lt(.nSym, .nFul)
  })

  test_that("an rxode2 without the symmetric guard keeps the small grids of an undosed model", {
    skip_on_cran()
    skip_if_not(.symOk, "rxode2 without .rxSens(symmetric =)")
    .ui <- suppressMessages(nlmixr2(.mod()))
    .dirs <- .foceiOuterDirs(.ui)$dirs
    .n <- function(minimal) {
      rm(list = ls(.foceiAnalyticAugCache, all.names = TRUE), envir = .foceiAnalyticAugCache)
      length(rxode2::rxState(.foceiAnalyticAugModelDirs(.ui, .dirs, minimal = minimal)$augMod))
    }
    .with <- c(.n(FALSE), .n(TRUE))
    testthat::local_mocked_bindings(.foceiSymGuardOk = function(model) FALSE, .package = "nlmixr2est")
    expect_equal(c(.n(FALSE), .n(TRUE)), .with)
  })

  test_that("a modeled dur() gives the covariance of the full ordered grid with fewer states", {
    skip_on_cran()
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    .d <- .data(rate = -2)
    .m <- .mod("dur(center) <- exp(0.5 + eta.v)")
    .a <- .covFit(.m, .d)
    .nA <- max(.states(), na.rm = TRUE)
    testthat::local_mocked_bindings(.foceiSymDoseOk = .ordered, .package = "nlmixr2est")
    .b <- .covFit(.m, .d)
    expect_lt(.nA, max(.states(), na.rm = TRUE))
    expect_equal(.a$cov, .b$cov, tolerance = 1e-10)
  })

  test_that("an mtime() stays on the full grid and gives the same covariance", {
    skip_on_cran()
    skip_if_not(.symOk, "rxode2 without .rxSens(symmetric =)")
    .m <- function() {
      ini({
        tka <- 0.4
        tcl <- 1
        tv <- 3.4
        add.sd <- 0.3
        eta.ka ~ 0.3
        eta.cl ~ 0.2
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        mtime(t1) <- exp(0.5 + eta.ka)
        cle <- cl
        if (t >= t1) cle <- 2 * cl
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cle / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- .data()
    .a <- .covFit(.m, .d)
    .nA <- max(.states(), na.rm = TRUE)
    testthat::local_mocked_bindings(.nmRxSens = .full, .package = "nlmixr2est")
    .b <- .covFit(.m, .d)
    expect_equal(.nA, max(.states(), na.rm = TRUE))
    expect_equal(.a$cov, .b$cov, tolerance = 1e-8)
  })
})
