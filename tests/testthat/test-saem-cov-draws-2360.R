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

  test_that("sa and fim never report an SE the draws do not resolve (#2360)", {
    skip_on_cran()
    .splice <- FALSE
    for (.cm in c("sa", "fim")) {
      for (.om in c(0.5, 0.03, 0.003)) {
        .lab <- paste(.cm, "omega", .om)
        .d <- .drawsData(.om)
        .fit <- .drawsFit(.d, .cm, 3)
        .se <- sqrt(diag(.fit$cov))[.drawsNm]
        # om.eta.mu was 0.21 to 0.41 of the exact one at the two small omegas
        expect_lt(max(abs(.se / .drawsExact(.d, .fit) - 1)), 0.15, label = .lab)
        .noisy <- any(grepl("draws too noisy; \"linFim\" SE for .*om\\.eta\\.mu", .fit$runInfo))
        # with a large omega the draws resolve every SE
        if (.om == 0.5) {
          expect_equal(.fit$covMethod, .cm, label = .lab)
          expect_false(.noisy, label = .lab)
        } else {
          expect_true(.noisy || .fit$covMethod == "linFim", label = .lab)
        }
        .splice <- .splice || .noisy
      }
    }
    expect_true(.splice)
  })

  test_that("the information is the mean of its batches (#2360)", {
    skip_on_cran()
    # 35 of 355 iterations are burn-in; the other 320 are 10 full batches of 32
    .s <- .drawsFit(.drawsData(0.5), "sa", 1, nSaCov = 355, saCovAutoStop = FALSE)$env$saem
    expect_equal(dim(.s$HaSaBatch), c(3L, 3L, 10L))
    expect_equal(apply(.s$HaSaBatch, 1:2, mean), .s$HaSa, tolerance = 1e-8)
    expect_gte(dim(.s$HaBatch)[3], 10L)
  })

  test_that("relative Monte Carlo error of the SEs from batches (#2360)", {
    .h <- diag(c(4, 1))
    .dev <- c(-1, 1, -1, 1, -1, 1)
    .b <- vapply(.dev, function(.x) .h + diag(c(0.4 * .x, 0)), .h)
    # d(C11) = d(I11) / I11^2 and C11 = 1 / I11, halved for the SE
    expect_equal(.saemFimRelMcse(solve(.h), .b, 1:2), c(0.4 / 4 / 2 * stats::sd(.dev) / sqrt(6), 0))
    expect_equal(.saemFimRelMcse(solve(.h[2, 2, drop = FALSE]), .b, 2L), 0)
    # too few batches cannot be judged; a fit saved without them is not
    expect_equal(.saemFimRelMcse(solve(.h), .b[,, 1:3], 1:2), c(Inf, Inf))
    expect_null(.saemFimRelMcse(solve(.h), NULL, 1:2))
  })

  test_that("only resolved rows of a SAEM covariance are kept (#2360)", {
    .nm <- c("tcl", "om.eta.cl", "add.sd")
    .cov <- matrix(0.1, 3, 3, dimnames = list(.nm, .nm)) + diag(3)
    expect_identical(.saemFimResolved(.cov, NULL, "tcl"), .cov)
    expect_identical(.saemFimResolved(.cov, c(0.05, 0.05, 0.05), "tcl"), .cov)
    .r <- .saemFimResolved(.cov, c(0.05, 0.4, NA), "tcl")
    expect_equal(rownames(.r), "tcl")
    expect_equal(attr(.r, "unresolved"), c("om.eta.cl", "add.sd"))
    expect_equal(.saemFimResolved(.cov, c(0.4, 0.4, 0.05), "tcl"), "the draws do not resolve the SE of tcl")
    expect_warning(
      expect_warning(
        .saemFimUnresolvedWarn(c("om.eta.cl", "add.sd"), structure(.cov[1:2, 1:2], noisy = "om.eta.cl"), "sa"),
        "\"linFim\" SE for om.eta.cl$"
      ),
      "no SE for add.sd$"
    )
    expect_no_warning(.saemFimUnresolvedWarn(NULL, .cov, "sa"))
  })

  test_that("the linFim splice names the rows it takes for noisy draws (#2360)", {
    .nm <- c("om.eta.cl", "om.eta.v", "add.sd")
    .vc <- diag(3)
    dimnames(.vc) <- list(.nm, .nm)
    .cov <- diag(2)
    dimnames(.cov) <- list(c("tcl", "om.eta.v"), c("tcl", "om.eta.v"))
    .env <- list(ui = list(iniDf = data.frame(name = c("tcl", "add.sd"), ntheta = 1:2, err = c(NA, "add"))))
    .noisy <- function(diagonal, unres) {
      local_mocked_bindings(
        .saemLinFimVarBlock = function(...) .vc,
        .saemOmegaIsDiagonal = function(...) diagonal
      )
      attr(.saemSpliceLinFimVar(.cov, .env, unres), "noisy")
    }
    expect_equal(.noisy(TRUE, "om.eta.cl"), "om.eta.cl")
    # a correlated Omega takes the whole block: because of the draws when they
    # left out all that is missing, and whatever they did otherwise
    expect_equal(.noisy(FALSE, c("om.eta.cl", "add.sd")), .nm)
    expect_null(.noisy(FALSE, "om.eta.cl"))
  })

  test_that("pooled occasion variances are judged by their tied SE (#2360)", {
    .grp <- list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2"))
    .nm <- c("tcl", "om.rx.iov.cl.1", "om.rx.iov.cl.2")
    .tie <- .saemFimTie(3L, 1:3, .nm, .grp)
    expect_equal(.tie, c(1L, 2L, 2L))
    expect_equal(.saemFimTie(3L, 1:3, .nm, NULL), 1:3)
    # errors that cancel between the copies leave the pooled variance resolved
    .h <- diag(c(4, 2, 2))
    .b <- vapply(c(-1, 1, -1, 1), function(.x) .h + diag(c(0, .x, -.x)), .h)
    expect_true(all(.saemFimRelMcse(solve(.h), .b, 1:3)[2:3] > 0.1))
    expect_equal(.saemFimRelMcse(solve(.h), .b, 1:3, .tie), c(0, 0, 0))
    # and the copies stand or fall together
    .b <- vapply(c(-1, 1, -1, 1), function(.x) .h + diag(c(0, 2 * .x, 0)), .h)
    .r <- .saemFimRelMcse(solve(.h), .b, 1:3, .tie)
    expect_gt(.r[2], 0.1)
    expect_equal(.r[2], .r[3])
    .cov <- diag(2)
    dimnames(.cov) <- list(.nm[1:2], .nm[1:2])
    expect_warning(.saemFimUnresolvedWarn(.nm[2:3], .cov[1, 1, drop = FALSE], "sa", .grp), "no SE for om.iov.cl$")
  })

  test_that("the Ha covariance warns when the draws do not resolve it (#2360)", {
    skip_on_cran()
    .fit <- .drawsFit(.drawsData(0.5), "r,s", 1)
    .env <- list(ui = .fit$ui, saem = .fit$env$saem)
    expect_no_warning(.saemHaThetaCov(.env))
    .b <- .env$saem$HaBatch
    .env$saem$HaBatch <- .b * rep(c(0.1, 1.9), length.out = dim(.b)[3])[slice.index(.b, 3)]
    expect_warning(.saemHaThetaCov(.env), "draws too noisy; SEs may be too small")
  })
})
