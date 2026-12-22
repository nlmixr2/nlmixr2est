# M2 (CENS = 0 with a LIMIT) in saem's M-step (#2406).  The models are closed
# form with one eta, so the reference is the exact marginal optimum (61-node
# Gauss-Hermite quadrature), pinned here.

# 40 subjects, oral 1-cmt; rows at or under 1.5 are dropped and the rest are M2
# (m2 = FALSE: every row, uncensored)
.m2Data <- function(add = 0, prop = 0, m2 = TRUE) {
  .d <- rxode2::rxWithSeed(42, {
    .tt <- c(0.5, 1, 4, 12, 24)
    .k <- rep(3 * exp(rxode2::rxnorm(0, 0.3, 40)) / 24, each = 5)
    .f <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .tt) - exp(-1.5 * .tt))
    .g <- sqrt(add^2 + (prop * .f)^2)
    data.frame(
      ID = rep(1:40, each = 5),
      TIME = .tt,
      AMT = 0,
      EVID = 0,
      DV = .f + .g * rxode2::rxnorm(0, 1, 200)
    )
  })
  if (!m2) {
    return(.d)
  }
  .d <- .d[.d$DV > 1.5, ]
  .d$CENS <- 0
  .d$LIMIT <- 1.5
  .d
}

.m2Mod <- function(err, ini) {
  eval(parse(
    text = sprintf(
      "function() {
      ini({ tka <- log(1.5); tcl <- log(3); tv <- log(24); eta.cl ~ 0.1; %s })
      model({ ka <- exp(tka); v <- exp(tv); k <- exp(tcl + eta.cl) / v
        cp <- 100 * ka / (v * (ka - k)) * (exp(-k * t) - exp(-ka * t))
        cp ~ %s })
    }",
      ini,
      err
    )
  ))
}

.m2Fit <- function(mod, data, seed = 1) {
  suppressMessages(suppressWarnings(nlmixr2(
    mod,
    data,
    "saem",
    saemControl(print = 0, seed = seed, calcTables = FALSE, covMethod = "")
  )))
}

test_that("a proportional error with M2 rows does not run away (#2406)", {
  skip_on_cran()
  .f <- .m2Fit(.m2Mod("prop(prop.sd)", "prop.sd <- 0.2"), .m2Data(prop = 0.6))
  # without the limit in the residual update prop.sd ended above 1e8
  expect_equal(fixef(.f)[["prop.sd"]], 0.488, tolerance = 0.15)
  expect_equal(fixef(.f)[["tv"]], 3.228, tolerance = 0.1)
})

test_that("ar() with M2 rows recovers the exact optimum (#2406)", {
  skip_on_cran()
  .d <- rxode2::rxWithSeed(7, {
    .n <- 60
    .tt <- c(1, 2, 4, 6, 8, 12, 16, 24)
    .k <- exp(rxode2::rxnorm(log(0.12), 0.3, .n))
    .e <- matrix(rxode2::rxnorm(0, 1, .n * 8), .n)
    for (.j in 2:8) {
      .p <- 0.8^(.tt[.j] - .tt[.j - 1])
      .e[, .j] <- .p * .e[, .j - 1] + sqrt(1 - .p^2) * .e[, .j]
    }
    data.frame(
      ID = rep(seq_len(.n), each = 8),
      TIME = .tt,
      AMT = 0,
      EVID = 0,
      DV = as.vector(t(5 * exp(-.k %o% .tt) + 0.6 * .e))
    )
  })
  .d <- .d[.d$DV > 1, ]
  .d$CENS <- 0
  .d$LIMIT <- 1
  .mod <- function() {
    ini({
      tc <- log(5)
      tk <- log(0.12)
      eta.k ~ 0.1
      add.sd <- 0.6
      cr <- c(0, 0.5, 1)
    })
    model({
      cp <- exp(tc) * exp(-exp(tk + eta.k) * t)
      cp ~ add(add.sd) + ar(cr)
    })
  }
  .f <- .m2Fit(.mod, .d)
  # ignoring the limit gave add.sd 0.70 and cr 0.86
  expect_lt(abs(fixef(.f)[["add.sd"]] - 0.619), 0.04)
  expect_lt(abs(fixef(.f)[["cr"]] - 0.799), 0.03)
})

test_that("ar() with an optimized residual model and M2 rows keeps its correlation (#2406)", {
  skip_on_cran()
  .fit <- function(limit) {
    .d <- .m2Data(prop = 0.1)
    if (!limit) {
      .d$LIMIT <- NULL
    }
    .m2Fit(.m2Mod("pow(prop.sd, pw) + ar(cr)", "prop.sd <- 0.1; pw <- 0.9; cr <- c(0, 0.5, 1)"), .d)
  }
  # these residuals are not standardized, so the correlation update leaves the
  # limit out; scored at the wrong SD it gave 0.93 instead of 0.04
  expect_lt(abs(fixef(.fit(TRUE))[["cr"]] - fixef(.fit(FALSE))[["cr"]]), 0.1)
})

test_that("an estimated boxCox() with M2 rows recovers the exact optimum (#2406)", {
  skip_on_cran()
  .f <- .m2Fit(.m2Mod("add(add.sd) + boxCox(lam)", "add.sd <- 0.3; lam <- 0.8"), .m2Data(add = 0.3))
  # ignoring the limit gave add.sd 0.39 and lam 1.36
  expect_lt(abs(fixef(.f)[["add.sd"]] - 0.175), 0.05)
  expect_lt(abs(fixef(.f)[["lam"]] - 0.569), 0.2)
})

test_that("a combined2() endpoint refines thetas without an eta with its own SD (#2406)", {
  skip_on_cran()
  .f <- .m2Fit(.m2Mod("add(add.sd) + prop(prop.sd)", "add.sd <- 0.2; prop.sd <- 0.1"), .m2Data(0.6, 0.3, m2 = FALSE))
  # scored as add.sd + prop.sd * f, tv ended at 3.210
  expect_lt(abs(fixef(.f)[["tv"]] - 3.171), 0.015)
  expect_lt(abs(fixef(.f)[["tka"]] - 0.475), 0.015)
})

test_that("a transformed propF() endpoint refines thetas without an eta with its own SD (#2406)", {
  skip_on_cran()
  .d <- .m2Data(add = 0.1, prop = 0.3, m2 = FALSE)
  .d <- .d[.d$DV > 0.2, ]
  .f <- .m2Fit(
    .m2Mod("add(add.sd) + propF(prop.sd, cp) + boxCox(lam)", "add.sd <- 0.1; prop.sd <- 0.2; lam <- fix(0.5)"),
    .d
  )
  # scored on the transformed prediction, tv ended at 3.193
  expect_lt(abs(fixef(.f)[["tv"]] - 3.242), 0.025)
})

test_that("a pow() endpoint refines thetas without an eta with its own SD (#2406)", {
  skip_on_cran()
  .f <- .m2Fit(.m2Mod("pow(prop.sd, pw)", "prop.sd <- 0.4; pw <- fix(0.5)"), .m2Data(prop = 0.4, m2 = FALSE))
  # scored without the power, tcl and tv ended above 40
  expect_lt(abs(fixef(.f)[["tka"]] - 0.441), 0.03)
  expect_lt(abs(fixef(.f)[["tcl"]] - 1.069), 0.05)
  expect_lt(abs(fixef(.f)[["tv"]] - 3.134), 0.03)
})

test_that("thetas without an eta are refined on the truncated likelihood (#2406)", {
  skip_on_cran()
  .f <- .m2Fit(.m2Mod("add(add.sd)", "add.sd <- 0.3"), .m2Data(add = 1.5))
  # scored as ordinary observations tv ended at 3.148
  expect_lt(abs(fixef(.f)[["tv"]] - 3.250), 0.07)
  # the limit waits for the burn-in: from the first iteration on, a proportional
  # error fell into the mode at f -> 0 and prop.sd -> Inf (3 of 3 seeds)
  .f <- .m2Fit(.m2Mod("prop(prop.sd)", "prop.sd <- 0.2"), .m2Data(prop = 0.6), seed = 2)
  expect_equal(fixef(.f)[["prop.sd"]], 0.488, tolerance = 0.15)
  expect_lt(abs(fixef(.f)[["tka"]] - 0.619), 0.08)
})

test_that("the non-centered eta steps condition on M2 limits (#2406)", {
  skip_on_cran()
  .f <- suppressMessages(suppressWarnings(nlmixr2(
    .m2Mod("add(add.sd)", "add.sd <- 0.3"),
    .m2Data(add = 1.5),
    "saem",
    saemControl(
      print = 0,
      seed = 1,
      calcTables = FALSE,
      covMethod = "",
      muNonCentered = TRUE,
      omegaNonCentered = TRUE,
      nonCenteredPhase = "burnin"
    )
  )))
  # exact SD 1.29; scored as ordinary observations it collapsed to 0
  expect_gt(sqrt(.f$omega[1, 1]), 0.9)
})

test_that("optimized residual models score M3 rows as censored (#2406)", {
  skip_on_cran()
  .d <- .m2Data(add = 0.2, prop = 0.1, m2 = FALSE)
  .d$CENS <- as.integer(.d$DV <= 1.5)
  .d$DV <- pmax(.d$DV, 1.5)
  .f <- .m2Fit(.m2Mod("add(add.sd) + prop(prop.sd)", "add.sd <- 0.2; prop.sd <- 0.1"), .d)
  # read as observations at the limit: add.sd 0.64, prop.sd 0
  expect_lt(fixef(.f)[["add.sd"]], 0.1)
  expect_lt(abs(fixef(.f)[["prop.sd"]] - 0.111), 0.02)
  .d <- .m2Data(add = 0.3, m2 = FALSE)
  .d$CENS <- as.integer(.d$DV <= 1.5)
  .d$DV <- pmax(.d$DV, 1.5)
  .f <- .m2Fit(.m2Mod("add(add.sd) + boxCox(lam)", "add.sd <- 0.3; lam <- 0.8"), .d)
  # read as observations at the limit: add.sd 1.1, lam 2.5
  expect_lt(abs(fixef(.f)[["add.sd"]] - 0.148), 0.05)
  expect_lt(abs(fixef(.f)[["lam"]] - 0.399), 0.15)
})
