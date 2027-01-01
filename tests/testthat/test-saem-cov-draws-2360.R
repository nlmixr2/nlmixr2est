nmTest({
  # one eta on a mean: the marginal likelihood is Gaussian, so the observed
  # information is exact.  Subject means have variance om + 1/n, so the omega
  # estimate is near om, however small.
  .drawsMod <- function() {
    ini({
      tmu <- 5
      eta.mu ~ 0.1
      add.sd <- 1
    })
    model({
      mu <- tmu + eta.mu
      cp <- mu + 0 * time
      cp ~ add(add.sd)
    })
  }
  .drawsN <- 4L
  .drawsData <- function(om) {
    rxode2::rxWithSeed(1, {
      .m <- as.numeric(scale(rxode2::rxnorm(n = 40))) * sqrt(om + 1 / .drawsN)
      do.call(
        rbind,
        lapply(seq_along(.m), function(i) {
          .e <- as.numeric(scale(rxode2::rxnorm(n = .drawsN)))
          data.frame(ID = i, TIME = seq_len(.drawsN), DV = 5 + .m[i] + .e, EVID = 0)
        })
      )
    })
  }
  .drawsFit <- function(d, covMethod, seed, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      .drawsMod,
      d,
      "saem",
      control = saemControl(print = 0, seed = seed, calcTables = FALSE, covMethod = covMethod, ...)
    )))
  }
  # SEs of tmu, om.eta.mu and add.sd from the exact observed information at the
  # fit's estimates
  .drawsExact <- function(d, fit) {
    .y <- matrix(d$DV, nrow = .drawsN)
    .m <- colMeans(.y)
    .ssw <- sum(sweep(.y, 2, .m)^2)
    .ll <- function(x) {
      .v <- x[3]^2 + .drawsN * x[2]
      -.ssw /
        (2 * x[3]^2) -
        .drawsN * sum((.m - x[1])^2) / (2 * .v) -
        length(.m) * ((.drawsN - 1) * log(x[3]) + 0.5 * log(.v))
    }
    .x <- unname(c(fit$theta["tmu"], fit$omega[1, 1], fit$theta["add.sd"]))
    sqrt(diag(solve(-stats::optimHess(.x, .ll, control = list(ndeps = c(1e-3, 1e-2 * .x[2], 1e-3))))))
  }
  .drawsNm <- c("tmu", "om.eta.mu", "add.sd")

  test_that("fim resolves the population SE when omega is near 0 (#2360)", {
    skip_on_cran()
    for (.om in c(0.5, 0.03, 0.003)) {
      .d <- .drawsData(.om)
      .fit <- .drawsFit(.d, "fim", 3)
      .r <- sqrt(diag(.fit$cov))[.drawsNm] / .drawsExact(.d, .fit)
      # the summed score's covariance gave 0.88 and 0.83 at the two small omegas
      expect_equal(unname(.r["tmu"]), 1, tolerance = 0.06, label = paste("omega", .om))
    }
  })
})
