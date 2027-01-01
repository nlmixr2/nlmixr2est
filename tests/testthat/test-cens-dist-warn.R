nmTest({
  # Tests for the catch-all "censoring ignored" warning (#979): any
  # distribution the M2/M3/M4 machinery does not understand (everything
  # except norm/dnorm, and -- nlm-family only -- t()/cauchy()) should warn
  # instead of silently scoring a censored row as uncensored.

  one.cmt.pois <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      lam <- 1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      lambda <- exp(lam) * cp
      cp ~ pois(lambda)
    })
  }

  one.cmt.t <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      nu <- fix(5)
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + t(nu)
    })
  }

  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 2, ]
  .dat$CENS <- ifelse(.dat$DV < 3 & .dat$EVID == 0, 1L, 0L)
  .dat$DV[.dat$CENS == 1] <- 3

  test_that("pois() + CENS warns (censoring ignored) on nlm", {
    fit <- suppressMessages(suppressWarnings(
      nlmixr2(one.cmt.pois, .dat, est = "nlm", control = list(print = 0))
    ))
    expect_true(any(grepl("censoring ignored for 'pois'", fit$runInfo, fixed = TRUE)))
  })

  test_that("t() + CENS does not warn on nlm or focei (#979, #992)", {
    # both kernels apply doCensT1() now -- src/nlm.cpp for the population-only
    # family, src/inner.cpp's likInner0 for the FOCEi family
    fitNlm <- suppressMessages(suppressWarnings(
      nlmixr2(one.cmt.t, .dat, est = "nlm", control = list(print = 0))
    ))
    expect_false(any(grepl("censoring ignored", fitNlm$runInfo, fixed = TRUE)))
    expect_no_warning(
      .preProcessCensDistWarn(rxode2::rxode2(one.cmt.t), "trust", .dat, NULL),
      message = "censoring ignored"
    )

    fitFocei <- suppressMessages(suppressWarnings(
      nlmixr2(one.cmt.t, .dat, est = "focei", control = list(print = 0))
    ))
    expect_false(any(grepl("censoring ignored", fitFocei$runInfo, fixed = TRUE)))
  })

  test_that("t() + CENS does not warn on the focei-family delegates", {
    .ui <- rxode2::rxode2(one.cmt.t)
    for (.e in c("foceif", "afoceif", "focef", "ifoceif", "mfoceif", "agqf")) {
      expect_no_warning(.preProcessCensDistWarn(.ui, .e, .dat, NULL), message = "censoring ignored")
    }
    expect_warning(.preProcessCensDistWarn(.ui, "saem", .dat, NULL), "censoring ignored for 't'")
  })

  test_that("ar() + CENS warns on the nlm family only (#1001)", {
    .m <- function() {
      ini({
        t1 <- 3
        add.sd <- 0.5
        cor <- 0.3
      })
      model({
        cp <- t1
        cp ~ add(add.sd) + ar(cor)
      })
    }
    .ui <- rxode2::rxode2(.m)
    # the correlation as a model variable
    .ui2 <- rxode2::rxode2(function() {
      ini({
        t1 <- 3
        lrho <- 0.1
        add.sd <- 0.5
      })
      model({
        cp <- t1
        rho <- expit(lrho)
        cp ~ add(add.sd) + ar(rho)
      })
    })
    for (.u in list(.ui, .ui2)) {
      for (.e in c("nlm", "trust")) {
        expect_warning(.preProcessCensDistWarn(.u, .e, .dat, NULL), "censoring ignored for 'ar()'", fixed = TRUE)
      }
    }
    expect_no_warning(.preProcessCensDistWarn(.ui, "focei", .dat, NULL), message = "censoring ignored")
  })

  test_that("pois() + CENS still warns on focei", {
    # only norm/dnorm/t/cauchy have an M2/M3/M4 correction; a generalized
    # endpoint on any kernel still scores a censored row uncensored
    fit <- suppressMessages(suppressWarnings(
      nlmixr2(one.cmt.pois, .dat, est = "focei", control = list(print = 0))
    ))
    expect_true(any(grepl("censoring ignored for 'pois'", fit$runInfo, fixed = TRUE)))
  })

  test_that("censoring-ignored warning text stays under 75 characters", {
    for (.d in c(
      "pois",
      "binom",
      "beta",
      "chisq",
      "dexp",
      "f",
      "geom",
      "unif",
      "weibull",
      "dgamma",
      "ordinal",
      "t",
      "cauchy"
    )) {
      expect_lt(nchar(paste0("censoring ignored for '", .d, "' endpoint(s)")), 75)
    }
  })
})
