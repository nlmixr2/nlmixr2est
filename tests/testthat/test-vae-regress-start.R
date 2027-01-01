## With exactly one theta without an eta the "regress" step is a one-dimensional
## search over ini() +- 10.  With precise data the valley of the objective is
## narrow and that search ended on the plateau at the edge of the range.

nmTest({
  test_that("vae: the regression step of a single theta keeps the start's valley", {
    skip_on_cran()
    .mod <- function() {
      ini({ tcl <- 0.5; tv <- 2; tka <- 0; add.sd <- 0.6; eta.cl ~ 0.06; eta.v ~ 0.05 })
      model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka)
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central
        cp <- central / v; cp ~ add(add.sd) })
    }
    .t <- c(0.7, 1.9, 4.3, 7.7, 12.9, 14.6, 19.7, 24.9, 26.7, 31.3)
    .etaCl <- c(-0.2, 0.1, 0.25, -0.1, 0, 0.15, -0.3, 0.2)
    .etaV <- c(0.1, -0.1, 0.2, 0, -0.2, 0.1, 0.05, -0.15)
    .dat <- do.call(
      rbind,
      lapply(1:8, function(i) {
        .v <- exp(2 + .etaV[i])
        .k <- exp(0.5 + .etaCl[i]) / .v
        .c <- rowSums(vapply(
          1:3,
          function(j) {
            .s <- pmax(.t - c(0, 12, 24)[j], 0)
            c(100, 80, 120)[j] / .v / (1 - .k) * (exp(-.k * .s) - exp(-.s))
          },
          .t
        ))
        ## a fixed error of +- 0.25
        .d <- data.frame(
          ID = i,
          TIME = c(0, 12, 24, .t),
          DV = c(NA, NA, NA, .c + 0.25 * (-1)^(seq_along(.t) + i)),
          AMT = c(100, 80, 120, 0 * .t),
          EVID = c(1, 1, 1, 0 * .t),
          CMT = c(1, 1, 1, 2 + 0 * .t)
        )
        .d[order(.d$TIME, -.d$EVID), ]
      })
    )
    .r <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      .dat,
      est = "vae",
      control = vaeControl(
        nonMuTheta = "regress",
        print = 0L,
        calcTables = FALSE,
        returnVae = TRUE,
        itersBurnIn = 50L,
        klWarmup = 25L,
        gammaIter = 45L,
        iters = 60L
      )
    )))
    ## simulated 0; without the start tka went to 9.9 in the first step
    expect_lt(abs(.r$regressTheta[["tka"]]), 0.3)
    expect_lt(.r$a[["add.sd"]], 0.6)
  })

  test_that("one-parameter bounded search: the whole range is searched too", {
    ## flat to the right of the start, then a wall; the minimum is to the left
    .f <- function(v) {
      if (v < 0) {
        (v + 3)^2
      } else if (v <= 0.15) {
        9
      } else {
        1e18
      }
    }
    expect_equal(boundedMin1DTest(.f, 0, -10, 10), -3, tolerance = 1e-3)
    ## flat from the start down to the lower bound; the minimum is far above
    .f <- function(v) {
      if (v <= 0) {
        100
      } else if (v <= 0.5) {
        100 + 500 * v^2
      } else {
        (v - 5)^2
      }
    }
    expect_equal(boundedMin1DTest(.f, 0, -0.15, 10), 5, tolerance = 1e-3)
    ## a narrow valley at the start, which the search over the whole range misses
    .f <- function(v) if (abs(v - 1) < 0.05) (v - 1.01)^2 - 1 else (v - 6)^2
    expect_equal(boundedMin1DTest(.f, 1, -10, 10), 1.01, tolerance = 1e-3)
    ## nothing is lower than the start: the start is kept
    expect_identical(boundedMin1DTest(function(v) 2, 1.234, -10, 10), 1.234)
  })

  test_that("one-parameter bounded search: no point is evaluated twice", {
    .x <- numeric(0)
    .f <- function(v) {
      .x <<- c(.x, v)
      (v - 9.5)^2
    }
    ## the bracket around the start covers the whole box
    expect_equal(boundedMin1DTest(.f, 10, 9.25, 10.75), 9.5, tolerance = 1e-3)
    expect_false(anyDuplicated(.x) > 0)
  })

  test_that("one-parameter bounded search: an infeasible start searches the whole range", {
    .f <- function(v) if (v >= 9.4) NaN else (v - 1)^2
    for (.x0 in c(9.5, 10)) {
      expect_equal(boundedMin1DTest(.f, .x0, 0, 10, whole = FALSE), 1, tolerance = 1e-3)
    }
    ## the vae and saem objectives return a finite penalty; the start is far from its edge
    for (.bad in c(1e18, 1e300)) {
      .f <- function(v) if (v >= 9.4) .bad else (v - 1)^2
      expect_equal(boundedMin1DTest(.f, 15, 0, 20, whole = FALSE), 1, tolerance = 1e-3)
    }
  })

  test_that("one-parameter bounded search: the start is evaluated as given", {
    ## on a bound: not moved inward before the search
    expect_identical(boundedMin1DTest(function(v) 2, 0, 0, 10, resid = TRUE), 0)
    ## outside the bounds: clamped
    expect_identical(boundedMin1DTest(function(v) 2, -1, 0, 10), 0)
    ## not finite: the whole range is searched, past the local valley in its middle
    .f <- function(v) if (abs(v - 5) < 1) 5 + (v - 5)^2 else (v - 1)^2
    expect_equal(boundedMin1DTest(.f, NaN, 0, 10, whole = FALSE), 1, tolerance = 1e-3)
  })
})
