nmTest({
  # The -2LL of a saem fit scores a censored row by its censored likelihood, with
  # neither a log(2*pi) nor a DV-transform Jacobian for an M3/M4 row (#2577).
  # The reference integrates the single eta numerically in plain R.
  .scTimes <- c(0.5, 1, 2, 4, 8)
  .scData <- function(type) {
    .d <- rxode2::rxWithSeed(
      2,
      {
        do.call(
          rbind,
          lapply(1:12, function(i) {
            data.frame(
              ID = i,
              TIME = .scTimes,
              EVID = 0,
              DV = 10 * exp(0.3 * rxode2::rxnorm(n = 1) - 0.25 * .scTimes + 0.2 * rxode2::rxnorm(n = 5))
            )
          })
        )
      }
    )
    if (type == "M2") {
      .d <- .d[.d$DV > 2, ]
      .d$CENS <- 0
      .d$LIMIT <- 2
      return(.d)
    }
    .d$CENS <- ifelse(.d$DV < 2, 1, 0)
    .d$DV <- pmax(.d$DV, 2)
    if (type == "M4") {
      .d$LIMIT <- ifelse(.d$CENS == 1, 0.5, NA_real_)
    }
    .d
  }
  .scLnorm <- function() {
    ini({
      ta <- log(10)
      s <- 0.2
      eta.a ~ 0.09
    })
    model({
      f <- exp(ta + eta.a) * exp(-0.25 * time)
      f ~ lnorm(s)
    })
  }
  .scAdd <- function() {
    ini({
      ta <- log(10)
      s <- 0.5
      eta.a ~ 0.09
    })
    model({
      f <- exp(ta + eta.a) * exp(-0.25 * time)
      f ~ add(s)
    })
  }
  .scWeight <- function() {
    ini({
      ta <- log(10)
      s <- 0.5
      eta.a ~ 0.09
    })
    model({
      f <- exp(ta + eta.a) * exp(-0.25 * time)
      wsd <- s * W
      f ~ add(wsd)
    })
  }
  .scRef <- function(d, fit, tr = identity, ljac = function(y) 0 * y) {
    .ta <- fit$theta[["ta"]]
    .s <- fit$theta[["s"]] * (if (is.null(d$W)) rep(1, nrow(d)) else d$W)
    .om <- sqrt(fit$omega[1, 1])
    .lim <- if (is.null(d$LIMIT)) rep(NA_real_, nrow(d)) else d$LIMIT
    .ll <- vapply(
      split(seq_len(nrow(d)), d$ID),
      function(i) {
        .one <- function(eta) {
          .f <- tr(exp(.ta + eta) * exp(-0.25 * d$TIME[i]))
          .p <- function(x) ifelse(is.na(x), 0, pnorm((tr(x) - .f) / .s[i]))
          .above <- pnorm((tr(.lim[i]) - .f) / .s[i], lower.tail = FALSE, log.p = TRUE)
          .cens <- d$CENS[i] == 1
          .num <- ifelse(
            .cens,
            log(.p(d$DV[i]) - .p(.lim[i])),
            dnorm(tr(d$DV[i]), .f, .s[i], log = TRUE) + ljac(d$DV[i])
          )
          sum(.num - ifelse(is.na(.above), 0, .above)) + dnorm(eta, 0, .om, log = TRUE)
        }
        .g <- seq(-5, 5, length.out = 4001) * .om
        .v <- vapply(.g, .one, numeric(1))
        max(.v) + log(sum(exp(.v - max(.v))) * (.g[2] - .g[1]))
      },
      numeric(1)
    )
    -2 * sum(.ll)
  }
  .scFit <- function(mod, d) {
    .nlmixr(
      mod,
      d,
      "saem",
      control = saemControl(nBurn = 30, nEm = 30, seed = 1, print = 0L, calcTables = FALSE, logLik = TRUE)
    )
  }
  .scCheck <- function(mod, d, info, ...) {
    .f <- .scFit(mod, d)
    .ref <- .scRef(d, .f, ...)
    .got <- suppressMessages(calc.2LL(.f$saem, nnodes.gq = 25, nsd.gq = 6, .f$phiM))
    expect_equal(.got, .ref, tolerance = 5e-4, info = info)
    # the reported -2LL is the same quantity on a coarser grid
    expect_equal(-2 * as.numeric(logLik(.f)), .ref, tolerance = 0.05, info = info)
    # only the rows that are densities carry log(2*pi)
    expect_equal(
      -2 * as.numeric(logLik(.f)) - .f$objf,
      sum(d$CENS == 0) * log(2 * pi),
      tolerance = 1e-6,
      info = info
    )
  }

  test_that("saem's -2LL of censored lnorm() and add() data is the censored likelihood (#2577)", {
    for (.type in c("M3", "M4", "M2")) {
      .d <- .scData(.type)
      expect_equal(any(.d$CENS == 1), .type != "M2")
      .scCheck(.scLnorm, .d, paste("lnorm", .type), tr = log, ljac = function(y) -log(y))
      .scCheck(.scAdd, .d, paste("add", .type))
    }
  })

  test_that("a failed solve of a censored row is not scored as a sure event (#2577)", {
    .d <- .scData("M3")
    # right-censored, so an infinite prediction has censored probability 1
    .d$CENS <- ifelse(.d$DV > 8, -1, 0)
    .d$DV <- pmin(.d$DV, 8)
    .f <- .scFit(.scLnorm, .d)
    .row <- which(.d$CENS == -1)[1]
    .withFail <- function(value, calls) {
      .s <- .f$saem
      .pred <- attr(.s, "dopred")
      .n <- 0L
      attr(.s, "dopred") <- function(...) {
        .n <<- .n + 1L
        .r <- .pred(...)
        if (.n <= calls) {
          .r[.row] <- value
        }
        .r
      }
      suppressMessages(calc.2LL(.s, nnodes.gq = 9, nsd.gq = 4, .f$phiM))
    }
    .ok <- .withFail(1.0e99, 0L)
    expect_gt(.withFail(1.0e99, Inf), .ok + 100)
    # an outer node that fails is dropped from the quadrature
    expect_equal(.withFail(NaN, 1L), .ok, tolerance = 0.01)
  })

  test_that("a known residual weight adds no scaling term for a censored row (#2577)", {
    .d <- .scData("M3")
    .d$W <- 0.5 + .d$TIME / 8
    expect_length(.saemResidWeightSpecs(rxode2::rxode2(.scWeight), "f"), 1L)
    .scCheck(.scWeight, .d, "weight")
  })
})
