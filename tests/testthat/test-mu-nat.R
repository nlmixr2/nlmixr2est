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

.muNatWarnings <- function(m, .d = nlmixr2data::theo_sd) {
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

test_that("the sign of a natural-scale typical value comes from its bounds and estimate", {
  expect_equal(.muNatSign(-Inf, Inf, 30), structure(1, forced = TRUE))
  expect_equal(.muNatSign(-Inf, Inf, -30), structure(-1, forced = TRUE))
  expect_identical(.muNatSign(0, Inf, 30), 1)
  expect_identical(.muNatSign(1, 100, 30), 1)
  expect_identical(.muNatSign(-Inf, 0, -30), -1)
  expect_identical(.muNatSign(-100, -1, -30), -1)
  expect_equal(.muNatSign(-Inf, 100, 30), structure(1, forced = TRUE))
  expect_equal(.muNatSign(-100, Inf, -30), structure(-1, forced = TRUE))
  # finite bounds on both sides of 0, or a zero start, are refused
  expect_null(.muNatSign(-100, 100, 30))
  expect_null(.muNatSign(-1, 1, -0.5))
  expect_null(.muNatSign(-Inf, Inf, 0))
})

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
  # unbounded: mu-referencing takes away the negative values
  expect_identical(
    .muNatWarnings(.muNatMod),
    c("'tv' fit as log(tv), mu-referenced", "mu-referencing forces 'tv' to be positive")
  )
  expect_equal(.boundedTransformBack(.tr[[1]], log(30)), 30)
  expect_equal(.boundedTransformDeriv(.tr[[1]], 30), 30)
  # a finite upper bound is not enforced; a zero lower bound is
  expect_identical(
    .muNatWarnings(.muNatMod |> ini(tv = c(0, 30, 100))),
    c("'tv' fit as log(tv), mu-referenced", "bounds of 'tv' not enforced when mu-referenced")
  )
  expect_identical(.muNatWarnings(.muNatMod |> ini(tv = c(0, 30))), "'tv' fit as log(tv), mu-referenced")
  expect_identical(
    .muNatWarnings(.muNatMod |> ini(tv = c(-Inf, 30, 100))),
    c(
      "'tv' fit as log(tv), mu-referenced",
      "mu-referencing forces 'tv' to be positive",
      "bounds of 'tv' not enforced when mu-referenced"
    )
  )
})

test_that("a negative typical value is mu-referenced as -exp()", {
  .d <- nlmixr2data::theo_sd
  .neg <- .muNatMod |> ini(tv = c(-Inf, -30, 0))
  .r <- suppressWarnings(.uiApplyMuNat(rxode2::rxode2(.neg), "saem", .d, saemControl()))
  expect_type(.r, "list")
  .ui <- .r$ui
  expect_true("rxBoundedTr.tv" %in% .ui$muRefDataFrame$theta)
  expect_equal(.ui$iniDf$est[.ui$iniDf$name == "rxBoundedTr.tv"], log(30))
  .tr <- .ui$boundedTransforms[[1]]
  expect_identical(.tr$type, "nlog")
  expect_identical(.tr$lineNew, "v <- -exp(rxBoundedTr.tv + eta.v)")
  expect_equal(.boundedTransformBack(.tr, log(30)), -30)
  # d(-exp(x))/dx at x = log(30)
  expect_equal(.boundedTransformDeriv(.tr, -30), -30)
  expect_identical(.muNatWarnings(.neg), "'tv' fit as log(-tv), mu-referenced")
  expect_identical(
    .muNatWarnings(.muNatMod |> ini(tv = -30)),
    c("'tv' fit as log(-tv), mu-referenced", "mu-referencing forces 'tv' to be negative")
  )
  expect_identical(
    .muNatWarnings(.muNatMod |> ini(tv = c(-100, -30, -1))),
    c("'tv' fit as log(-tv), mu-referenced", "bounds of 'tv' not enforced when mu-referenced")
  )
})

test_that("natural-scale typical values are left alone where not exact or not mu", {
  .d <- nlmixr2data::theo_sd
  .mod <- rxode2::rxode2(.muNatMod)
  expect_null(.uiApplyMuNat(.mod, "focei", .d, foceiControl()))
  expect_null(.uiApplyMuNat(.mod, "mfocei", .d, mfoceiControl(fast = TRUE)))
  expect_null(.uiApplyMuNat(.mod, "saem", .d, list(muRefCovAlg = FALSE)))
  # finite bounds on both sides of 0 cannot keep one sign
  .both <- .muNatMod |> ini(tv = c(-100, 30, 100))
  expect_null(.uiApplyMuNat(rxode2::rxode2(.both), "saem", .d, saemControl()))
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

.muNatNegMod <- function() {
  ini({
    tn <- c(-Inf, -2.7, 0)
    tv <- log(30)
    tka <- log(1.5)
    eta.cl ~ 0.1
    eta.v ~ 0.1
    eta.ka ~ 0.1
    add.sd <- 0.7
  })
  model({
    ka <- exp(tka + eta.ka)
    ncl <- tn * exp(eta.cl)
    cl <- -ncl
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}

test_that("a negative typical value fits mu-referenced with a back-transformed SE", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .fit <- suppressMessages(suppressWarnings(
    nlmixr2(.muNatNegMod, .d, "mfocei", mfoceiControl(print = 0))
  ))
  # the same model written mu-referenced by hand
  .muMod <- .muNatNegMod |>
    model(ncl <- -exp(tn + eta.cl)) |>
    ini(tn = log(2.7))
  .ref <- suppressMessages(suppressWarnings(
    nlmixr2(.muMod, .d, "mfocei", mfoceiControl(print = 0))
  ))
  expect_identical(.fit$ui$lstExpr[[2]], rxode2::rxode2(.muNatNegMod)$lstExpr[[2]])
  expect_true(any(grepl("'tn' fit as log(-tn)", .fit$runInfo, fixed = TRUE)))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit)[["tn"]], -exp(fixef(.ref)[["tn"]]), tolerance = 1e-6)
  # delta method: |d(-exp(x))/dx| = exp(x)
  .seRef <- .ref$parFixedDf["tn", "SE"] * exp(fixef(.ref)[["tn"]])
  expect_equal(.fit$parFixedDf["tn", "SE"], .seRef, tolerance = 0.05)
  expect_equal(.fit$iniDf$upper[.fit$iniDf$name == "tn"], 0)
})
