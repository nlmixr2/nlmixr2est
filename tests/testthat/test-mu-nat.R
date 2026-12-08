.muNatMod <- function() {
  ini({
    tcl <- log(2.7)
    tv <- 30
    tka <- log(1.5)
    eta.cl ~ 0.1
    eta.v ~ 0.1
    eta.ka ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- tv * exp(eta.v)
    linCmt() ~ add(add.sd)
  })
}

test_that("a natural-scale typical value is mu-referenced on the log scale", {
  .d <- nlmixr2data::theo_sd
  .mod <- rxode2::rxode2(.muNatMod)
  .r <- suppressWarnings(.uiApplyMuNat(.mod, "saem", .d, saemControl()))
  expect_type(.r, "list")
  .ui <- .r$ui
  expect_true("rxBoundedTr.tv" %in% .ui$muRefDataFrame$theta)
  expect_equal(.ui$iniDf$est[.ui$iniDf$name == "rxBoundedTr.tv"], log(30))
  .tr <- .ui$boundedTransforms
  expect_length(.tr, 1L)
  expect_identical(.tr[[1]]$type, "log")
  expect_identical(.tr[[1]]$lineOrig, "v <- tv * exp(eta.v)")
  expect_identical(.tr[[1]]$lineNew, "v <- exp(rxBoundedTr.tv + eta.v)")
  expect_warning(
    .uiApplyMuNat(.mod, "saem", .d, saemControl()),
    "'tv' fit as log(tv), mu-referenced",
    fixed = TRUE
  )
  expect_equal(.boundedTransformBack(.tr[[1]], log(30)), 30)
  expect_equal(.boundedTransformDeriv(.tr[[1]], 30), 30)
  .warnings <- function(m) {
    .w <- character(0)
    withCallingHandlers(
      .uiApplyMuNat(rxode2::rxode2(m), "saem", .d, saemControl()),
      warning = function(w) {
        .w <<- c(.w, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    .w
  }
  # a finite upper bound is not enforced; a zero lower bound is
  expect_true("bounds of 'tv' not enforced when mu-referenced" %in% .warnings(.muNatMod |> ini(tv = c(0, 30, 100))))
  expect_identical(.warnings(.muNatMod |> ini(tv = c(0, 30))), "'tv' fit as log(tv), mu-referenced")
})

test_that("natural-scale typical values are left alone where not exact or not mu", {
  .d <- nlmixr2data::theo_sd
  .mod <- rxode2::rxode2(.muNatMod)
  expect_null(.uiApplyMuNat(.mod, "focei", .d, foceiControl()))
  expect_null(.uiApplyMuNat(.mod, "mfocei", .d, mfoceiControl(fast = TRUE)))
  expect_null(.uiApplyMuNat(.mod, "saem", .d, list(muRefCovAlg = FALSE)))
  # no log of a non-positive start
  .neg <- .muNatMod |> ini(tv = -30)
  expect_null(.uiApplyMuNat(rxode2::rxode2(.neg), "saem", .d, saemControl()))
  # used in another line
  .shared <- .muNatMod |> model(ka <- exp(tka + eta.ka) + 0 * tv, append = FALSE)
  expect_null(.uiApplyMuNat(rxode2::rxode2(.shared), "saem", .d, saemControl()))
  # an exp() that already holds a theta
  .twice <- .muNatMod |> model(v <- tv * exp(tka + eta.v))
  expect_null(suppressMessages(.uiApplyMuNat(rxode2::rxode2(.twice), "saem", .d, saemControl())))
})

test_that("a natural-scale typical value fits mu-referenced and reports the user's model", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .fit <- suppressMessages(suppressWarnings(
    nlmixr2(.muNatMod, .d, "mfocei", mfoceiControl(print = 0))
  ))
  # the same model written mu-referenced by hand
  .muMod <- .muNatMod |>
    model(v <- exp(tv + eta.v)) |>
    ini(tv = log(30))
  .ref <- suppressMessages(suppressWarnings(
    nlmixr2(.muMod, .d, "mfocei", mfoceiControl(print = 0))
  ))
  expect_identical(.fit$ui$lstExpr[[3]], rxode2::rxode2(.muNatMod)$lstExpr[[3]])
  expect_true(any(grepl("'tv' fit as log(tv)", .fit$runInfo, fixed = TRUE)))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit)[["tv"]], exp(fixef(.ref)[["tv"]]), tolerance = 1e-6)
  # delta-method standard error of the natural-scale value (finite-difference
  # covariances on two scales)
  .se <- .fit$parFixedDf["tv", "SE"]
  .seRef <- .ref$parFixedDf["tv", "SE"] * exp(fixef(.ref)[["tv"]])
  expect_equal(.se, .seRef, tolerance = 0.05)
})

test_that("a line rewritten by both mu5 and the log typical value is restored", {
  .d <- nlmixr2data::theo_sd
  .d$SEX <- as.integer(.d$ID %% 2)
  .mod <- .muNatMod |>
    model(v <- tv * exp(eta.v) * (1 + vSex * SEX)) |>
    ini(vSex = 0.1)
  .ui <- rxode2::rxode2(.mod)
  .r1 <- suppressWarnings(.uiApplyMuNat(.ui, "saem", .d, saemControl()))$ui
  .r2 <- suppressWarnings(.uiApplyMu5(.r1, "saem", .d, saemControl()))$ui
  expect_identical(
    deparse1(.r2$lstExpr[[3]]),
    "v <- exp(rxBoundedTr.tv + eta.v + rxBoundedTr.vSex * SEX)"
  )
  .env <- new.env(parent = emptyenv())
  .back <- .postEstimationBoundedTransformUi(.env, .r2$boundedTransforms, .r2)
  if (is.null(.back)) {
    .back <- .env$ui
  }
  expect_identical(.back$lstExpr[[3]], .ui$lstExpr[[3]])
  expect_true(all(c("tv", "vSex") %in% .back$iniDf$name))
})
