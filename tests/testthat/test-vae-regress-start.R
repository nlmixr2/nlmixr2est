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

  test_that("vae: the regression step of a single theta leaves an infeasible start", {
    skip_on_cran()
    ## the rate exp(tl + eta.l) + s * X is negative at the start: the search from
    ## there runs to the lower bound, -16
    .mod <- function() {
      ini({ tl <- 0.5; s <- -4; eta.l ~ 0.1 })
      model({ lam <- exp(tl + eta.l) + s * X
        ll(y) ~ DV * log(lam) - lam - lgamma(DV + 1) })
    }
    .dat <- withr::with_seed(3, {
      .d <- data.frame(ID = rep(1:40, each = 8), TIME = rep(1:8, 40), X = rep(0:1, 160))
      .d$DV <- rpois(nrow(.d), exp(1 + rep(rnorm(40, 0, 0.3), each = 8)) + 3 * .d$X)
      .d
    })
    .r <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      .dat,
      est = "vae",
      control = vaeControl(nonMuTheta = "regress", print = 0L, calcTables = FALSE, returnVae = TRUE)
    )))
    ## simulated 3
    expect_lt(abs(.r$regressTheta[["s"]] - 3), 0.5)
  })
})
