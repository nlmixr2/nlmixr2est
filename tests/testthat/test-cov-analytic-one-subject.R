# rxSolve() returns no id column when it solved one subject, so the augmented
# solve of the analytic covariance has to take all rows as that subject's.  The
# neighbour case is a fit where only one subject has observations.  An S matrix
# needs more subjects than parameters: the subjects' scores sum to zero at the
# optimum.

nmTest({
  .osMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .osFit <- function(data, covMethod = "analytic") {
    suppressWarnings(suppressMessages(nlmixr2(
      .osMod,
      data,
      "focei",
      foceiControl(print = 0, calcTables = FALSE, covMethod = covMethod)
    )))
  }

  .osData <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID == 1, ]

  test_that("analytic covariance of a one-subject fit", {
    .an <- .osFit(.osData)
    expect_identical(.an$covMethod, "r (analytic)")
    expect_identical(sub("^exact route: ", "", .an$env$covTried$outcome), "used")
    # the full R is indefinite here (omega at its lower bound), so the thetas are reported
    # with covMethod "r" of the thetas alone: the inverse of the theta-only R, as the
    # difference route's, and not the theta block of the indefinite matrix's inverse
    .r <- .osFit(.osData, "r")
    expect_identical(.r$covMethod, "r")
    expect_equal(sqrt(diag(.an$cov)), sqrt(diag(.r$cov)), tolerance = 0.005)
    expect_equal(sum(grepl("analytic (full)", .an$runInfo, fixed = TRUE)), 1L) # said once
    # two copies of the subject have the same optimum and twice the information
    .two <- .osFit(rbind(.osData, transform(.osData, ID = 2)))
    expect_equal(sqrt(diag(.an$cov)), sqrt(2 * diag(.two$cov)), tolerance = 1e-4)
  })

  test_that("analytic covariance when one subject alone has observations", {
    .d <- nlmixr2data::theo_sd[nlmixr2data::theo_sd$ID %in% 1:3, ]
    .an <- .osFit(.d[.d$ID == 1 | .d$EVID != 0, ])
    expect_identical(.an$covMethod, "r (analytic)")
    expect_equal(.an$cov, .osFit(.osData)$cov, tolerance = 1e-4)
  })
  # .osMod has 4 estimated thetas, the full covariance 6 parameters
  .osS <- function(n, covMethod, fast, covFull) {
    suppressWarnings(suppressMessages(nlmixr2(
      .osMod,
      nlmixr2data::theo_sd[as.integer(as.character(nlmixr2data::theo_sd$ID)) <= n, ],
      "focei",
      foceiControl(print = 0, calcTables = FALSE, covMethod = covMethod, fast = fast, covFull = covFull)
    )))
  }

  test_that("an S without more subjects than thetas is declined", {
    for (.fast in c(TRUE, FALSE)) {
      for (.n in c(1, 3, 4)) {
        .why <- paste0("S not PD: ", .n, " subjects <= 4 parameters")
        .s <- .osS(.n, "s", .fast, FALSE)
        expect_identical(.s$covMethod, "failed")
        expect_identical(sub("^exact route: ", "", .s$env$covTried$outcome), .why)
        .rs <- .osS(.n, "r,s", .fast, TRUE)
        expect_identical(.rs$covMethod, "r")
        expect_identical(sub("^exact route: ", "", .rs$env$covTried$outcome), c(.why, "used"))
        expect_false(any(grepl("subjects <= 6", .rs$runInfo))) # said once
      }
      .s <- .osS(5, "s", .fast, FALSE)
      expect_identical(.s$covMethod, "s")
    }
  })

  test_that("the full S needs more subjects than all parameters", {
    for (.fast in c(TRUE, FALSE)) {
      for (.n in 5:6) {
        .s <- .osS(.n, "s", .fast, TRUE)
        expect_identical(.s$covMethod, "s")
        expect_true(any(grepl(paste0(.n, " subjects <= 6"), .s$runInfo, fixed = TRUE)))
      }
      expect_identical(.osS(7, "s", .fast, TRUE)$covMethod, "s (full)")
    }
  })

  # subject 3 moves no theta (only Omega): the theta-only S has two scores for two thetas
  test_that("a subject that adds to Omega alone does not count for the theta-only S", {
    .m <- function() {
      ini({
        a <- 5
        b <- 2
        add.sd <- fix(1)
        eta ~ 2.1666666666666667
      })
      model({
        cp <- a * X + b * Z + eta
        cp ~ add(add.sd)
      })
    }
    .d <- data.frame(
      ID = rep(1:3, each = 2),
      TIME = rep(0:1, 3),
      X = c(1, 1, 1, 1, 0, 0),
      Z = c(-1, 1, -1, 1, 0, 0),
      DV = c(1, 5, 5, 9, 0, 0)
    )
    for (.fast in c(TRUE, FALSE)) {
      .f <- suppressWarnings(suppressMessages(nlmixr2(
        .m,
        .d,
        "focei",
        foceiControl(print = 0, calcTables = FALSE, maxOuterIterations = 0, covMethod = "s", fast = .fast)
      )))
      expect_identical(attr(.f$env$S0, "nScore"), 2L)
      expect_identical(.f$covMethod, "failed")
    }
  })

  # the prior is not in S, so the scores do not sum to zero at the penalized optimum
  test_that("with a prior one subject gives S for one parameter", {
    .m <- function() {
      ini({
        a <- 0.5
        add.sd <- fix(1)
        eta ~ fix(1)
        prior(a) ~ dnorm(0, 1)
      })
      model({
        cp <- a + eta
        cp ~ add(add.sd)
      })
    }
    .d <- data.frame(ID = 1, TIME = 0, DV = 3)
    for (.fast in c(TRUE, FALSE)) {
      .f <- suppressWarnings(suppressMessages(nlmixr2(
        .m,
        .d,
        "focei",
        foceiControl(print = 0, calcTables = FALSE, covMethod = "s", fast = .fast)
      )))
      expect_equal(.f$theta[["a"]], 1, tolerance = 1e-3)
      expect_match(.f$covMethod, "^s")
      # score of the data term: -(3 - a) / (sd^2 + omega) = -1, and S = 1
      expect_equal(.f$cov["a", "a"], 1, tolerance = 1e-3)
    }
  })

  test_that("a prior on Omega alone leaves the theta scores summing to zero", {
    .m <- function() {
      ini({
        a <- 5
        b <- 2
        add.sd <- fix(1)
        eta ~ 2
        prior(eta) ~ invWishart(4)
      })
      model({
        cp <- a + b * Z + eta
        cp ~ add(add.sd)
      })
    }
    .d <- data.frame(
      ID = rep(1:2, each = 3),
      TIME = rep(0:2, 2),
      Z = c(-1, 0, 1, -1, 0, 2),
      DV = c(1, 3.5, 5, 5, 8, 12)
    )
    .f <- suppressWarnings(suppressMessages(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(print = 0, calcTables = FALSE, covMethod = "s", covFull = FALSE)
    )))
    expect_true(attr(.f$env$S0, "sumZero"))
    expect_identical(.f$covMethod, "failed")
  })

  test_that(".covSFewSubjects() counts the subjects that add a score", {
    .S <- diag(3)
    expect_identical(.covSFewSubjects(.S, 4L), "")
    expect_identical(.covSFewSubjects(.S, 3L), "3 subjects <= 3 parameters")
    attr(.S, "nScore") <- 2L
    expect_identical(.covSFewSubjects(.S, 10L), "2 subjects <= 3 parameters")
    attr(.S, "sumZero") <- FALSE
    expect_identical(.covSFewSubjects(.S, 10L), "2 subjects < 3 parameters")
    attr(.S, "nScore") <- 3L
    expect_identical(.covSFewSubjects(.S, 10L), "")
  })
})
