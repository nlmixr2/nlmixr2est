nmTest({
  .etaPriorWeightMod <- function() {
    ini({
      ta <- 2
      tb <- 0.5
      eta.a ~ 0.4
      eta.b ~ 0.05
      add.sd <- 0.3
    })
    model({
      a <- ta + eta.a
      b <- tb + eta.b
      ipred <- a + b * t
      ipred ~ add(add.sd)
    })
  }

  .etaPriorWeightData <- function() {
    set.seed(1736)
    .d <- expand.grid(TIME = 0:6, ID = 1:6)
    .ea <- rnorm(6, sd = 0.8)
    .eb <- rnorm(6, sd = 0.3)
    .d$DV <- 2 + .ea[.d$ID] + (0.5 + .eb[.d$ID]) * .d$TIME + rnorm(nrow(.d), sd = 0.3)
    .d
  }

  # closed-form MAP of the linear model: eta = (X'X/s2 + W Oi W)^-1 X'(y - mu)/s2
  .etaPriorWeightMap <- function(d, w) {
    .oi <- diag(1 / c(0.4, 0.05))
    .sw <- diag(sqrt(w))
    .p <- .sw %*% .oi %*% .sw
    t(vapply(
      split(d, d$ID),
      function(s) {
        .x <- cbind(1, s$TIME)
        .r <- s$DV - (2 + 0.5 * s$TIME)
        drop(solve(crossprod(.x) / 0.09 + .p, crossprod(.x, .r) / 0.09))
      },
      double(2)
    ))
  }

  .etaPriorWeightFit <- function(w, d = .etaPriorWeightData()) {
    suppressWarnings(nlmixr2(
      .etaPriorWeightMod,
      d,
      "posthoc",
      posthocControl(print = 0, etaPriorWeight = w, sigdig = 6)
    ))
  }

  test_that("etaPriorWeight validates its input", {
    expect_error(foceiControl(etaPriorWeight = 0), "positive")
    expect_error(foceiControl(etaPriorWeight = -1), "positive")
    expect_error(foceiControl(etaPriorWeight = NA_real_), "positive")
    expect_error(foceiControl(etaPriorWeight = Inf), "positive")
    expect_error(foceiControl(etaPriorWeight = "a"), "positive")
    expect_error(foceiControl(etaPriorWeight = c(a = 1, a = 2)), "unique")
    .ui <- rxode2::rxode2(.etaPriorWeightMod)
    expect_null(.foceiEtaPriorWeight(.ui, 1))
    expect_null(.foceiEtaPriorWeight(.ui, c(eta.b = 1)))
    expect_equal(.foceiEtaPriorWeight(.ui, 2), c(eta.a = 2, eta.b = 2))
    expect_equal(.foceiEtaPriorWeight(.ui, c(eta.b = 3)), c(eta.a = 1, eta.b = 3))
    expect_equal(.foceiEtaPriorWeight(.ui, c(0.5, 2)), c(eta.a = 0.5, eta.b = 2))
    expect_error(.foceiEtaPriorWeight(.ui, c(1, 2, 3)), "needs 1 or 2")
    expect_error(.foceiEtaPriorWeight(.ui, c(eta.c = 2)), "eta.c")
  })

  test_that("etaPriorWeight matches the weighted MAP", {
    skip_on_cran()
    .d <- .etaPriorWeightData()
    .f1 <- .etaPriorWeightFit(1, .d)
    .f0 <- suppressWarnings(nlmixr2(.etaPriorWeightMod, .d, "posthoc", posthocControl(print = 0, sigdig = 6)))
    # weights of 1 are the unweighted fit
    expect_identical(.f1$eta, .f0$eta)
    expect_identical(.f1$objf, .f0$objf)
    expect_equal(.f1$control$etaPriorWeight, 1)
    expect_equal(as.matrix(.f1$eta[, -1]), .etaPriorWeightMap(.d, c(1, 1)), tolerance = 1e-4, ignore_attr = TRUE)

    for (.w in list(c(0.25, 1), c(1, 4), c(2, 0.5))) {
      .f <- .etaPriorWeightFit(.w, .d)
      expect_equal(as.matrix(.f$eta[, -1]), .etaPriorWeightMap(.d, .w), tolerance = 1e-4, ignore_attr = TRUE)
    }

    # a per-eta weight: the other weight stays 1
    .fa <- .etaPriorWeightFit(c(eta.a = 0.25), .d)
    expect_false(isTRUE(all.equal(.fa$eta$eta.a, .f1$eta$eta.a)))
    expect_equal(.fa$eta$eta.b, .etaPriorWeightMap(.d, c(0.25, 1))[, 2], tolerance = 1e-4, ignore_attr = TRUE)

    # a tiny weight approaches the individual least-squares estimate; a large one pins at 0
    .fs <- .etaPriorWeightFit(1e-6, .d)
    .ls <- t(vapply(
      split(.d, .d$ID),
      function(s) {
        drop(qr.solve(cbind(1, s$TIME), s$DV - (2 + 0.5 * s$TIME)))
      },
      double(2)
    ))
    expect_equal(as.matrix(.fs$eta[, -1]), .ls, tolerance = 1e-3, ignore_attr = TRUE)
    .fl <- .etaPriorWeightFit(1e6, .d)
    expect_true(all(abs(as.matrix(.fl$eta[, -1])) < 1e-3))

    expect_true(any(grepl("etaPriorWeight", .fa$runInfo)))
  })

  test_that("etaPriorWeight prior-centered AGQ keeps the weighted Jacobian", {
    skip_on_cran()
    .d <- .etaPriorWeightData()
    .o <- vapply(
      c("mode", "prior"),
      function(cc) {
        suppressWarnings(nlmixr2(
          .etaPriorWeightMod,
          .d,
          "posthoc",
          posthocControl(print = 0, etaPriorWeight = 2, nAGQ = 15, agqCenter = cc)
        ))$objf
      },
      double(1)
    )
    # without the log|W| term the two differ by 2 * nsub * log(2) = 8.3
    expect_lt(abs(.o[["prior"]] - .o[["mode"]]), 0.5)
  })

  test_that("etaPriorWeight is refused with outer iterations", {
    skip_on_cran()
    expect_error(
      nlmixr2(.etaPriorWeightMod, .etaPriorWeightData(), "focei", foceiControl(print = 0, etaPriorWeight = 0.5)),
      "posthoc"
    )
    expect_error(
      nlmixr2(
        .etaPriorWeightMod,
        .etaPriorWeightData(),
        "posthoc",
        posthocControl(print = 0, etaPriorWeight = 0.5, covMethod = "sa")
      ),
      "covariance"
    )
    # nothing to weight without etas
    .ui <- rxode2::rxode2(.etaPriorWeightMod)
    .pop <- rxode2::rxode2(function() {
      ini({
        ta <- 2
        add.sd <- 0.3
      })
      model({
        ipred <- ta
        ipred ~ add(add.sd)
      })
    })
    expect_null(.foceiEtaPriorWeight(.pop, 0.5))
    .ctl <- .foceiEtaPriorWeightControl(.pop, foceiControl(etaPriorWeight = 0.5))
    expect_equal(.ctl$etaPriorWeight, 1)
    # the output pass runs no outer iterations whatever the control says
    expect_warning(
      .ctl <- .foceiEtaPriorWeightControl(.ui, foceiControl(etaPriorWeight = 0.5), noOuter = TRUE),
      "marginal likelihood"
    )
    expect_equal(.ctl$etaPriorWeight, c(eta.a = 0.5, eta.b = 0.5))
    expect_identical(.ctl$covMethod, 0L)
  })
})
