## The M-step of est="vae" regresses a theta without a random effect at the conditional modes of the
## etas, not at the encoder's posterior means (#2651).

nmTest({
  .mm <- function() {
    ini({
      tvm <- log(7)
      tkm <- log(3)
      tvc <- log(15)
      eta.vm ~ 0.1
      eta.vc ~ 0.1
      prop.sd <- 0.2
    })
    model({
      vm <- exp(tvm + eta.vm)
      km <- exp(tkm)
      vc <- exp(tvc + eta.vc)
      cp <- central / vc
      d/dt(central) <- -vm * cp / (km + cp)
      cp ~ prop(prop.sd)
    })
  }

  .mmData <- function(n = 60L) {
    .ev <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        data.frame(
          ID = i,
          TIME = c(0, 0.5, 2, 4, 8, 12, 24, 36),
          EVID = c(1L, rep(0L, 7)),
          AMT = c(c(50, 100, 200, 400)[(i - 1L) %% 4L + 1L], rep(0, 7))
        )
      })
    )
    .true <- suppressMessages(rxode2::ini(.mm, tvm = log(10), tkm = log(2), tvc = log(20), prop.sd = 0.15))
    .sim <- suppressMessages(rxode2::rxWithSeed(42, rxode2::rxSolve(.true, .ev, returnType = "data.frame")))
    .ev$DV <- 0
    .ev$DV[.ev$EVID == 0L] <- .sim$sim
    .ev
  }

  .fit <- function(data, ...) {
    suppressWarnings(suppressMessages(
      nlmixr2(.mm, data, est = "vae", control = vaeControl(print = 0L, calcTables = FALSE, covMethod = "", ...))
    ))
  }

  test_that("a theta correlated with a mu-referenced one does not run away (#2651)", {
    skip_on_cran()
    .d <- .mmData()
    .ref <- suppressWarnings(suppressMessages(
      nlmixr2(.mm, .d, est = "focei", control = foceiControl(print = 0L, calcTables = FALSE, covMethod = ""))
    ))
    for (.mode in c("regress", "grad")) {
      .f <- .fit(.d, nonMuTheta = .mode)
      expect_equal(.f$theta[["tkm"]], .ref$theta[["tkm"]], tolerance = 0.1, info = .mode)
      expect_equal(.f$theta[["tvm"]], .ref$theta[["tvm"]], tolerance = 0.02, info = .mode)
      expect_equal(.f$theta[["prop.sd"]], .ref$theta[["prop.sd"]], tolerance = 0.1, info = .mode)
      ## the objective is evaluated at the modes too
      expect_lt(abs(suppressMessages(setOfv(.f, "focei"))$objf - .ref$objf), 10)
    }
  })

  test_that("a single regressed theta is searched from its current value (#2651)", {
    skip_on_cran()
    ## the objective with re-optimized etas has a local minimum near lv = 0.8, which a search over
    ## the whole bound interval settled in
    .mod <- function() {
      ini({
        lka <- 0.45
        lcl <- 1
        lv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.err <- 0.7
      })
      model({
        ka <- exp(lka + eta.ka)
        cl <- exp(lcl + eta.cl)
        v <- exp(lv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.err)
      })
    }
    .one <- function(est, control) {
      suppressWarnings(suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, est = est, control = control)))
    }
    .ref <- .one("focei", foceiControl(print = 0L, calcTables = FALSE, covMethod = ""))
    .f <- .one(
      "vae",
      vaeControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        itersBurnIn = 10L,
        iters = 30L,
        klWarmup = 5L,
        gammaIter = 20L
      )
    )
    expect_equal(.f$theta[["lv"]], .ref$theta[["lv"]], tolerance = 0.01)
    expect_equal(.f$theta[["add.err"]], .ref$theta[["add.err"]], tolerance = 0.1)
  })

  test_that("the refinement runs only where a theta is regressed on the outer objective", {
    skip_on_cran()
    .short <- function(data, ...) {
      .fit(data, returnVae = TRUE, itersBurnIn = 5L, iters = 12L, klWarmup = 5L, gammaIter = 8L, ...)
    }
    .d <- .mmData(12L)
    ## twice for each of the 7 M-steps after the warmup, and once for the reported etas
    expect_equal(.short(.d)$nEtaRefine, 15L)
    expect_equal(.short(.d, nonMuTheta = "grad")$nEtaRefine, 15L)
    expect_equal(.short(.d, mStepObjective = "elbo")$nEtaRefine, 0L)
    ## only the residual error is regressed
    expect_equal(.short(.d, nonMuTheta = "none")$nEtaRefine, 0L)
  })

  test_that("the reported etas are the conditional modes", {
    skip_on_cran()
    .d <- .mmData(24L)
    ## the inner search of focei/focep, started at the reported etas, stays there
    .ctl <- list(focei = foceiControl, focep = focepControl)
    for (.lik in names(.ctl)) {
      .f <- .fit(.d, likelihood = .lik, itersBurnIn = 5L, iters = 40L, klWarmup = 5L, gammaIter = 30L)
      .p <- suppressWarnings(suppressMessages(
        nlmixr2(
          .f$finalUi,
          .d,
          est = .lik,
          control = .ctl[[.lik]](
            maxOuterIterations = 0L,
            etaMat = as.matrix(.f$eta[, -1]),
            print = 0L,
            calcTables = FALSE,
            covMethod = ""
          )
        )
      ))
      expect_lt(max(abs(as.matrix(.f$eta[, -1]) - as.matrix(.p$eta[, -1]))), 0.01, label = .lik)
    }
  })
})
