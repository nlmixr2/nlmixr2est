nmTest({
  # A linCmt() slot written as theta * exp(eta) (a product, not exp(theta + eta))
  # gave a wrong second-order eta derivative of the concentration: rxode2's
  # symengine -> text conversion printed L/(a*b) as L/a*b, so the exact
  # inner Hessian (est = "laplace", fast = TRUE) was off and the Laplace
  # objective was wrong (134.98 against 412.49 for the ODE twin).
  .prodData <- function() {
    rxode2::rxWithSeed(
      1781,
      do.call(
        rbind,
        lapply(1:4, function(i) {
          d <- data.frame(
            ID = i,
            TIME = c(0, 0.5, 1, 2, 4, 8, 12, 24),
            EVID = c(1, rep(0, 7)),
            AMT = c(100, rep(0, 7)),
            CMT = c(1, rep(2, 7))
          )
          k <- 0.2 * exp(rxode2::rxnorm(0, 0.3)) / (10 * exp(rxode2::rxnorm(0, 0.2)))
          v <- 10 * exp(rxode2::rxnorm(0, 0.2))
          cp <- 100 / v * 1.5 / (1.5 - k) * (exp(-k * d$TIME) - exp(-1.5 * d$TIME))
          d$DV <- ifelse(d$EVID == 0, cp * (1 + 0.1 * rxode2::rxnorm(0, 1, 8)), NA)
          d
        })
      )
    )
  }

  .prodOde <- function() {
    ini({
      TVCL <- 0.2
      TVV <- 10
      TVKA <- 1.5
      eta.cl ~ 0.09
      eta.v ~ 0.04
      pe <- 0.1
    })
    model({
      CL <- TVCL * exp(eta.cl)
      V <- TVV * exp(eta.v)
      KA <- TVKA
      d/dt(depot) <- -KA * depot
      d/dt(centr) <- KA * depot - CL / V * centr
      cp <- centr / V
      cp ~ prop(pe)
    })
  }

  test_that("est = 'laplace' with a linCmt() slot theta*exp(eta) matches the ODE twin", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder())
    .prodLin <- suppressMessages(rxode2::model(.prodOde, -d/dt(depot), -d/dt(centr), cp <- linCmt()))
    d <- .prodData()
    ctl <- laplaceControl(
      fast = TRUE,
      print = 0L,
      covMethod = "",
      calcTables = TRUE,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(cores = 1L)
    )
    fL <- suppressMessages(suppressWarnings(nlmixr2(.prodLin, d, "laplace", ctl)))
    fO <- suppressMessages(suppressWarnings(nlmixr2(.prodOde, d, "laplace", ctl)))
    # (linCmt() is exact, the ODE twin is solved at the default tolerance)
    expect_equal(fL$objf, fO$objf, tolerance = 1e-4)
    expect_equal(as.matrix(fL$eta[, -1]), as.matrix(fO$eta[, -1]), tolerance = 1e-3)
    # the exact inner Hessian at the EBEs
    for (i in seq_along(fL$etaH)) {
      expect_equal(fL$etaH[[i]], fO$etaH[[i]], tolerance = 1e-3)
    }
  })

  test_that("the exact Laplace outer gradient of a linCmt() model matches the ODE twin", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder())
    .prodLin <- suppressMessages(rxode2::model(.prodOde, -d/dt(depot), -d/dt(centr), cp <- linCmt()))
    d <- .prodData()
    # the gradient at the starting values, taken from the outer optimizer's own hook
    .grad <- function(m) {
      .g <- NULL
      .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        .g <<- gr(par)
        list(x = par, convergence = 0L, message = "hook")
      }
      ctl <- laplaceControl(
        fast = TRUE,
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        outerOpt = .hook,
        rxControl = rxode2::rxControl(cores = 1L)
      )
      .f <- suppressMessages(suppressWarnings(nlmixr2(m, d, "laplace", ctl)))
      list(g = .g, nAnalytic = .f$env$nAnalyticGradDirect)
    }
    gL <- .grad(.prodLin)
    gO <- .grad(.prodOde)
    expect_false(is.null(gL$g))
    # the linCmt() gradient is the analytic one, not a finite-difference fallback
    expect_gt(gL$nAnalytic, 0L)
    expect_equal(gL$g, gO$g, tolerance = 1e-3)
  })
})
