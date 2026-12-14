# Jacobian bands of the models an estimation solves through the odeSwap pool
# (rxode2::rxSetModelBand(), nlmixr2/rxode2#2305; issue #1935).

nmTest({
  .bandChain <- function(nTr = 24L) {
    .odes <- c(
      "d/dt(a1) = -ktr*a1",
      sprintf("d/dt(a%d) = ktr*(a%d - a%d)", 2:nTr, 1:(nTr - 1L), 2:nTr),
      sprintf("d/dt(central) = ktr*a%d - kel*central", nTr)
    )
    eval(parse(
      text = sprintf(
        "function() {
        ini({
          tktr <- log(200)
          tkel <- log(0.2)
          tv <- log(10)
          eta.ktr ~ 0.1
          add.sd <- 0.5
        })
        model({
          ktr <- exp(tktr + eta.ktr)
          kel <- exp(tkel)
          v <- exp(tv)
          %s
          cp <- central / v
          cp ~ add(add.sd)
        })
      }",
        paste(.odes, collapse = "\n")
      )
    ))
  }

  test_that("a model too small for band = 'auto' is never loaded to register one", {
    skip_if(is.null(.nlmixr2estSetModelBandFun()), "rxode2 without a usable rxSetModelBand()")
    .m <- rxode2::rxode2("d/dt(a) = -k*a\nd/dt(b) = k*a - b")
    expect_equal(.nlmixr2estSetModelBand(list(.m, "not a model"), rxode2::rxControl()), 0L)
    expect_equal(.nlmixr2estSetModelBand(list(.m), rxode2::rxControl(band = FALSE)), 0L)
  })

  test_that("band = FALSE drops a band an earlier fit registered", {
    skip_if(is.null(.nlmixr2estSetModelBandFun()), "rxode2 without a usable rxSetModelBand()")
    .m <- rxode2::rxode2(paste(
      c("d/dt(a1) = -k*a1", sprintf("d/dt(a%d) = k*(a%d - a%d)", 2:22, 1:21, 2:22)),
      collapse = "\n"
    ))
    .key <- paste(rxode2::rxModelVars(.m)$md5, collapse = "")
    expect_equal(.nlmixr2estSetModelBand(list(.m, .m), rxode2::rxControl(band = TRUE)), 1L)
    expect_true(isTRUE(.nlmixr2estBandModels[[.key]]))
    expect_equal(.nlmixr2estSetModelBand(list(.m), rxode2::rxControl(band = FALSE)), 0L)
    expect_null(.nlmixr2estBandModels[[.key]])
  })

  .bandData <- function(ui) {
    .ev <- rxode2::et(amt = 100, cmt = "a1") |>
      rxode2::et(seq(1, 24, by = 1)) |>
      rxode2::et(id = 1:10)
    .d <- rxode2::rxWithSeed(42, rxode2::rxSolve(ui, .ev, addDosing = TRUE, returnType = "data.frame"))
    .d$DV <- .d$sim
    .d <- .d[, c("id", "time", "amt", "evid", "cmt", "DV")]
    .d$cmt[.d$evid == 0] <- NA
    .d
  }

  # a banded fit, then the dense one; with the models each left registered and
  # the estimation pool's d/dt() count (taken before nlm and saem free it)
  .bandFits <- function(est, control, eta = TRUE) {
    .ui <- .bandChain()
    .d <- .bandData(.ui)
    if (!eta) {
      .ui <- suppressMessages(.ui |> rxode2::model(ktr <- exp(tktr)))
    }
    .ui <- .ui |> rxode2::ini(tkel = log(0.3), tv = log(8))
    rm(list = ls(.nlmixr2estBandModels), envir = .nlmixr2estBandModels)
    lapply(c(band = TRUE, dense = FALSE), function(band) {
      .ctl <- control(rxControl = rxode2::rxControl(band = band))
      nlmixr2global$poolDadtN <- NULL
      .f <- suppressMessages(nlmixr2est::nlmixr2(.ui, .d, est, control = .ctl))
      list(
        fit = .f,
        registered = length(ls(.nlmixr2estBandModels)),
        dadtN = nlmixr2global$poolDadtN
      )
    })
  }

  test_that("a banded focei fit registers its models' bands and matches the dense fit", {
    skip_on_cran()
    skip_if(is.null(.nlmixr2estSetModelBandFun()), "rxode2 without a usable rxSetModelBand()")
    .r <- .bandFits("focei", function(...) {
      foceiControl(print = 0, maxOuterIterations = 5, covMethod = "", calcTables = FALSE, ...)
    })
    # the inner model and its pred peer (predOnly too, though not pooled)
    expect_gte(.r$band$registered, 2L)
    expect_equal(.r$dense$registered, 0L)
    expect_equal(.r$band$fit$objf, .r$dense$fit$objf, tolerance = 1e-4)
    expect_equal(fixef(.r$band$fit), fixef(.r$dense$fit), tolerance = 1e-4)
  })

  test_that("a banded saem fit matches the dense fit with fewer d/dt() calls", {
    skip_on_cran()
    skip_if(is.null(.nlmixr2estSetModelBandFun()), "rxode2 without a usable rxSetModelBand()")
    .r <- .bandFits("saem", function(...) {
      saemControl(print = 0, nBurn = 5, nEm = 5, calcTables = FALSE, covMethod = "", ...)
    })
    expect_gte(.r$band$registered, 1L)
    expect_equal(fixef(.r$band$fit), fixef(.r$dense$fit), tolerance = 1e-3)
    expect_gt(.r$dense$dadtN, 0)
    expect_lt(.r$band$dadtN, .r$dense$dadtN)
  })

  test_that("a banded nlm-family fit matches the dense fit with fewer d/dt() calls", {
    skip_on_cran()
    skip_if(is.null(.nlmixr2estSetModelBandFun()), "rxode2 without a usable rxSetModelBand()")
    .r <- .bandFits(
      "nlminb",
      function(...) {
        nlminbControl(print = 0, eval.max = 20, iter.max = 5, covMethod = "", calcTables = FALSE, ...)
      },
      eta = FALSE
    )
    expect_gte(.r$band$registered, 1L)
    # ktr is barely identified, so the estimates drift along a flat objective
    expect_equal(.r$band$fit$objf, .r$dense$fit$objf, tolerance = 1e-4)
    expect_gt(.r$dense$dadtN, 0)
    expect_lt(.r$band$dadtN, .r$dense$dadtN)
  })
})
