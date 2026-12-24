nmTest({
  .msaemSharedEtaMod <- function() {
    ini({
      tka <- log(1.5)
      tcl1 <- log(2)
      tcl2 <- log(4)
      tv <- log(24)
      p1 <- 0.5
      eta.cl ~ 0.1
      eta.v ~ 0.01
      add.sd <- fix(0.1)
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .msaemSharedEtaData <- function(cl1, cl2, tt = c(0.5, 1, 2, 4, 8, 12, 24), sd = 0.1) {
    rxode2::rxWithSeed(42, {
      .n <- 40
      .z <- rxode2::rxbinom(1, 0.5, n = .n) == 1
      .cl <- ifelse(.z, cl1, cl2) * exp(rxode2::rxnorm(0, 0.2, .n))
      .t <- tt
      .ret <- do.call(
        rbind,
        lapply(seq_len(.n), function(i) {
          .k <- .cl[i] / 24
          .cp <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .t) - exp(-1.5 * .t)) + rxode2::rxnorm(0, sd, length(.t))
          data.frame(
            ID = i,
            TIME = c(0, .t),
            AMT = c(100, rep(0, length(.t))),
            EVID = c(1, rep(0, length(.t))),
            DV = c(0, .cp),
            CMT = c(1, rep(2, length(.t)))
          )
        })
      )
      attr(.ret, "cl") <- .cl
      attr(.ret, "z") <- .z
      .ret
    })
  }

  # sampling only at 4 and 24 h leaves ka unidentified, and the data has no
  # variability on v, so both are fixed (#2328)
  .msaemSparseMod <- function() {
    rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3), tka = fix(log(1.5)), eta.v = fix(0.01))
  }
  .msaemExpectSe <- function(se, ref, tol, label) {
    expect_lt(max(abs(se / ref - 1)), tol, label = label)
  }
  .msaemSparseSe <- c("tcl1", "tcl2", "tv", "add.sd", "om.eta.cl")
  .msaemExpectIdentified <- function(fit, label) {
    .ev <- eigen(fit$cov, symmetric = TRUE, only.values = TRUE)$values
    expect_lt(max(.ev) / min(.ev), 1e5, label = label)
  }

  test_that("msaem keeps shared-eta mixture components apart (#1977)", {
    skip_on_cran()
    .d <- .msaemSharedEtaData(1.2, 6.0)
    .cl <- attr(.d, "cl")
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .msaemSharedEtaMod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 99,
        calcTables = FALSE,
        covMethod = "fim",
        mixSampleMethod = "msaem"
      )
    )))
    # the shared-eta thetas are recentered, not sampled
    expect_equal(sort(.fit$env$saem$mixOwnPhi), c(1L, 2L))
    # the eta's information, close to the parallel sampler's (0.057, 0.049)
    expect_equal(unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"]), c(0.057, 0.049), tolerance = 0.2)
    .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
    expect_equal(.tcl, log(c(1.2, 6)), tolerance = 0.1)
    .pure <- tapply(.cl > 3, .fit$mixNum$mixnum, function(x) length(unique(x)) == 1L)
    expect_length(.pure, 2L)
    expect_true(all(.pure))
    # the component thetas are the component means of the shared eta
    .m <- tapply(.fit$ranef$eta.cl, .fit$mixNum$mixnum, mean)
    expect_true(all(abs(.m) < 0.05))
  })

  test_that("msaem shared-eta thetas stay apart on overlapping components (#1977, #2289)", {
    skip_on_cran()
    # dense data under the fixed (regress) assignment: recentering on the
    # assignment instead of msaem's posterior drove tcl2 to ~40.  Sparse, noisy
    # data under soft EM: a cross-component eta offset merged them (0.98/0.98).
    .cases <- list(
      list(cl = c(2, 3), tt = c(0.5, 1, 2, 4, 8, 12, 24), sd = 0.1, method = "regress"),
      list(cl = c(2, 3.5), tt = c(4, 24), sd = 0.3, method = "regularized")
    )
    for (.c in .cases) {
      .d <- .msaemSharedEtaData(.c$cl[1], .c$cl[2], .c$tt, .c$sd)
      .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = .c$sd)
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "saem",
        control = saemControl(
          print = 0,
          seed = 1,
          calcTables = FALSE,
          covMethod = "",
          mixSampleMethod = "msaem",
          mixProbMethod = .c$method,
          # keep several chains: with one, per-chain and pooled weights coincide
          nmc = 3
        )
      )))
      .tcl <- sort(unname(.fit$theta[c("tcl1", "tcl2")]))
      expect_lt(max(abs(.tcl - log(.c$cl))), 0.3, label = .c$method)
      expect_gt(diff(.tcl), 0.2, label = .c$method)
      # recentering on the pooled posterior throughout overstated the
      # simulated groups' separation by ~0.23 in both cases (#2289)
      .lcl <- log(attr(.d, "cl"))
      .sep <- mean(.lcl[!attr(.d, "z")]) - mean(.lcl[attr(.d, "z")])
      expect_lt(abs(diff(.tcl) - .sep), 0.15, label = .c$method)
    }
  })
  test_that("linFim gives shared-eta component thetas an SE under both samplers (#2280)", {
    skip_on_cran()
    .d <- .msaemSharedEtaData(1.2, 6.0)
    for (.m in c("parallel", "msaem")) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .msaemSharedEtaMod,
        .d,
        "saem",
        control = saemControl(
          print = 0,
          seed = 99,
          calcTables = FALSE,
          covMethod = "linFim",
          mixSampleMethod = .m
        )
      )))
      expect_equal(.fit$covMethod, "linFim", label = .m)
      # each component is linearized at its own posterior
      .mp <- .fit$env$saem$mpostPhiMix
      expect_length(.mp, 2L)
      if (.m == "msaem") {
        # msaem weights its one trajectory's draws by their responsibilities
        # (#2286): the components' means average back to the posterior mean
        .w <- attr(.mp, "w")
        .i1 <- attr(.fit$env$saem, "saem.cfg")$i1 + 1L
        .avg <- .mp[[1]][, .i1] * .w[, 1] + .mp[[2]][, .i1] * .w[, 2]
        expect_equal(.avg, .fit$env$saem$mpost_phi[, .i1], tolerance = 1e-8)
        expect_equal(rowSums(.w), rep(1, nrow(.w)), tolerance = 1e-8)
      }
      # each subject linearized under its own component: close to the FIM SEs
      expect_equal(unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"]), c(0.057, 0.049), tolerance = 0.1, label = .m)
      # the regress assignment fixes the labels: p1 is estimated with the
      # thetas (#2286), and its SE is the binomial one
      .p <- unname(.fit$parFixedDf["p1", "Estimate"])
      expect_true("p1" %in% rownames(.fit$cov), label = .m)
      expect_equal(unname(.fit$parFixedDf["p1", "SE"]), sqrt(.p * (1 - .p) / 40), tolerance = 1e-6, label = .m)
    }
  })
  test_that("FIM drops a fixed eta variance's row (#2328)", {
    .idf <- data.frame(
      name = c("tka", "eta.cl", "eta.v", "eta.ka"),
      neta1 = c(NA, 1, 2, 3),
      neta2 = c(NA, 1, 2, 3),
      fix = c(FALSE, FALSE, TRUE, FALSE)
    )
    .etaN <- c("eta.cl", "eta.v", "eta.ka")
    expect_equal(.saemFimFixedOmegaRows(.idf, .etaN, c(3L, 1L, 2L), 4L), 5L)
    expect_equal(.saemFimFixedOmegaRows(.idf, .etaN, NULL, 4L), integer(0))
    .idf$fix <- FALSE
    expect_equal(.saemFimFixedOmegaRows(.idf, .etaN, 1:3, 4L), integer(0))
  })
  test_that("FIM SEs of shared-eta thetas include the label variance (#2280)", {
    skip_on_cran()
    # sparse, noisy data under soft EM: the components overlap and subjects are
    # only softly classified, so the label adds score variance (to the
    # residual score too, as add.sd is estimated)
    .d <- .msaemSharedEtaData(2, 6, c(4, 24), 0.3)
    .mod <- .msaemSparseMod()
    # the exact marginal observed information's SEs at each fit's estimates, from
    # adaptive Gauss-Hermite quadrature (#2331)
    .ref <- list(
      parallel = c(0.104, 0.0886, 0.0464, 0.0398, 0.0315),
      msaem = c(0.0896, 0.0801, 0.0588, 0.0849, 0.0332)
    )
    # p1, estimated with the thetas
    .ref1 <- list(parallel = 0.0999, msaem = 0.0962)
    for (.m in names(.ref)) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "saem",
        control = saemControl(
          print = 0,
          seed = 1,
          calcTables = FALSE,
          covMethod = "fim",
          mixSampleMethod = .m,
          mixProbMethod = "regularized"
        )
      )))
      expect_equal(.fit$covMethod, "fim", label = .m)
      .w <- .fit$env$saem$mixWeights
      expect_gt(mean(.w[, 1] * (1 - .w[, 1])), 0.01, label = .m)
      .msaemExpectIdentified(.fit, .m)
      # the fixed eta.v variance has no row (#2328)
      expect_false("om.eta.v" %in% rownames(.fit$cov), label = .m)
      .se <- unname(sqrt(diag(.fit$cov))[.msaemSparseSe])
      if (.m == "parallel") {
        .msaemExpectSe(.se, .ref[[.m]], 0.15, .m)
      } else {
        # omega is near 0: the draws only partly resolve the little information
        # left, so the component thetas are bounded (0.34 and 0.38 before #2331)
        expect_true(all((.se / .ref[[.m]])[1:2] > 0.5), label = .m)
      }
      # p1 has the kernel's last information row (#2286): its complete-data
      # information less the label variance is the exact observed information
      # (msaem scores each draw at its own responsibilities, #2308, so its
      # information also carries their variance over the draws)
      .s <- .fit$env$saem
      expect_equal(.s$HaMixP, 1L, label = .m)
      # msaem scores each draw at its own responsibilities (#2308)
      if (.m == "msaem") {
        expect_gt(.s$mixFimDrawsN, 0L)
      } else {
        expect_equal(.s$mixFimDrawsN, 0L)
      }
      .p <- .s$mixProb[1]
      .H <- .s$Ha
      if (.m == "parallel") {
        # Ha is averaged over the last iterations, .w is the final weights
        expect_equal(.H[nrow(.H), nrow(.H)], sum(((.w[, 1] - .p) / (.p * (1 - .p)))^2), tolerance = 0.1)
      }
      expect_true(all(.fit$cov["p1", c("tcl1", "tcl2")] != 0), label = .m)
      .msaemExpectSe(.fit$parFixedDf["p1", "SE"], .ref1[[.m]], 0.15, .m)
    }
  })
  test_that("FIM does not understate SEs when most information is missing (#2331)", {
    skip_on_cran()
    # overlapping components: what is left after the missing information is
    # within the draws' noise, so "fim" either resolves it or gives way to linFim
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .msaemSparseMod(),
      .msaemSharedEtaData(2, 3.5, c(4, 24), 0.3),
      "saem",
      control = saemControl(
        print = 0,
        seed = 1,
        calcTables = FALSE,
        covMethod = "fim",
        mixSampleMethod = "msaem",
        mixProbMethod = "regularized"
      )
    )))
    # the exact marginal observed information's SEs; "fim" gave 0.0155 and 0.0254
    .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2", "p1"), "SE"])
    expect_true(all(.se / c(0.0714, 0.157, 0.117) > 0.6))
  })
  test_that("FIM reports only the free, stationary probability rows (#2286)", {
    # three components, p2 fixed: only p1's row follows the core rows
    .w <- rbind(c(0.7, 0.2, 0.1), c(0.1, 0.3, 0.6), c(0.4, 0.4, 0.2), c(0.2, 0.3, 0.5))
    .p <- colMeans(.w)
    .env <- new.env()
    .env$ui <- list(
      mixProbs = c("p1", "p2"),
      iniDf = data.frame(name = c("tcl", "p1", "p2"), fix = c(FALSE, FALSE, TRUE))
    )
    .env$saem <- list(mixWeights = .w, mixProb = .p)
    expect_equal(.saemFimMixProbRows(.env, 5L, 2L), list(rows = 6L, names = "p1"))
    # p2 free too: both rows, in order
    .env$ui$iniDf$fix[3] <- FALSE
    expect_equal(.saemFimMixProbRows(.env, 5L, 2L), list(rows = 6:7, names = c("p1", "p2")))
    # away from the score zero (a penalized estimate): the fit's own block
    .env$saem$mixProb <- c(0.5, 0.3, 0.2)
    expect_equal(.saemFimMixProbRows(.env, 5L, 2L)$rows, integer(0))
    # a kernel without the probability slots
    expect_equal(.saemFimMixProbRows(.env, 5L, 0L)$rows, integer(0))
  })
  test_that("linFim takes the label variance out of a mixture's information (#2280)", {
    # two subjects: one torn evenly between components, one certain
    .w <- rbind(c(0.5, 0.5), c(1, 0))
    .pk <- list(
      list(list(s = c(1, 0)), list(s = c(2, 3))),
      list(list(s = c(0, 1)), list(s = c(9, 9)))
    )
    expect_equal(.saemLinFimLabelVar(.w, .pk), 0.25 * rbind(c(1, -1), c(-1, 1)))
    # a subject without a linearized score (an ll() row) is left out; the
    # certain one has no label variance
    .pk[[1]][[1]]$s <- NULL
    expect_warning(.lv <- .saemLinFimLabelVar(.w, .pk), "ll\\(\\) rows")
    expect_equal(.lv, matrix(0, 2, 2))
    .X <- diag(2)
    expect_equal(.saemLinFimLabelCov(.X, diag(c(0.5, 0.5)), diag(2)), diag(c(2, 2)))
    expect_warning(
      .r <- .saemLinFimLabelCov(.X, diag(2), diag(2)),
      "label variance left out"
    )
    expect_equal(.r, diag(2))
    # an indefinite information is not inverted into negative variances
    expect_warning(
      .r <- .saemLinFimLabelCov(.X, diag(c(0.5, 1.5)), diag(2)),
      "not positive definite"
    )
    expect_equal(.r, diag(2))
    # a linear shared-eta mixture, y = tcl_k + eta + eps: the corrected
    # information is the exact marginal mixture likelihood's observed information
    .n <- 7
    .y <- rbind(
      log(2) + c(-0.21, -0.02, 0.11, -0.3, 0.05, -0.12, 0.08),
      log(2.8) + c(0.1, 0.28, -0.05, 0.2, 0.31, 0.02, 0.15),
      log(2.4) + c(0.03, -0.1, 0.12, 0.0, -0.06, 0.09, 0.01),
      log(2) + c(0.4, 0.3, 0.5, 0.35, 0.42, 0.28, 0.33),
      log(2.8) + c(-0.3, -0.42, -0.25, -0.38, -0.31, -0.29, -0.4)
    )
    .V <- 0.1 + diag(0.04, .n)
    .ldens <- function(y, m) {
      -0.5 * (drop(crossprod(y - m, solve(.V, y - m))) + determinant(.V)$modulus + .n * log(2 * pi))
    }
    .ll <- function(th) {
      sum(apply(.y, 1, function(y) log(sum(0.5 * exp(vapply(th, function(t) .ldens(y, t), double(1)))))))
    }
    .th <- optim(log(c(2, 2.8)), function(x) -.ll(x), method = "BFGS", control = list(reltol = 1e-14))$par
    .h <- 1e-4
    .H <- matrix(0, 2, 2)
    for (.a in 1:2) {
      for (.b in 1:2) {
        .f <- function(da, db) {
          .t <- .th
          .t[.a] <- .t[.a] + da
          .t[.b] <- .t[.b] + db
          .ll(.t)
        }
        .H[.a, .b] <- -(.f(.h, .h) - .f(.h, -.h) - .f(-.h, .h) + .f(-.h, -.h)) / (4 * .h^2)
      }
    }
    .e <- eigen(.V, symmetric = TRUE)
    .iV5 <- diag(1 / sqrt(.e$values)) %*% t(.e$vectors)
    .pk <- lapply(1:2, function(k) {
      lapply(seq_len(nrow(.y)), function(i) {
        .x <- matrix(0, .n, 2)
        .x[, k] <- 1
        .x <- .iV5 %*% .x
        list(x = .x, s = drop(crossprod(.x, .iV5 %*% (.y[i, ] - .th[k]))))
      })
    })
    .w <- t(apply(.y, 1, function(y) {
      .l <- vapply(.th, function(t) .ldens(y, t), double(1))
      exp(.l - max(.l)) / sum(exp(.l - max(.l)))
    }))
    expect_gt(mean(.w[, 1] * .w[, 2]), 0.05)
    .X <- do.call(
      rbind,
      lapply(1:2, function(k) {
        do.call(rbind, lapply(seq_along(.pk[[k]]), function(i) sqrt(.w[i, k]) * .pk[[k]][[i]]$x))
      })
    )
    .cov <- .saemLinFimLabelCov(.X, .saemLinFimLabelVar(.w, .pk), solve(crossprod(.X)))
    expect_equal(.cov, solve(.H), tolerance = 1e-4)
    skip_on_cran()
    .mod <- .msaemSparseMod()
    # parallel merges the components at CL 2/3.5, where the exact information is
    # indefinite: it is checked at CL 2/6 against the exact SEs (#2331)
    .cl2 <- c(parallel = 6, msaem = 3.5)
    .tol <- c(parallel = 0.15, msaem = 0.03)
    .ref <- list(
      parallel = c(0.104, 0.0884, 0.0464, 0.0399, 0.0315),
      msaem = c(0.0755, 0.174, 0.0401, 0.0633, 0.0273)
    )
    for (.m in names(.ref)) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .msaemSharedEtaData(2, .cl2[[.m]], c(4, 24), 0.3),
        "saem",
        control = saemControl(
          print = 0,
          seed = 1,
          calcTables = FALSE,
          covMethod = "linFim",
          mixSampleMethod = .m,
          mixProbMethod = "regularized"
        )
      )))
      expect_equal(.fit$covMethod, "linFim", label = .m)
      # the variance block stays joint with the thetas
      expect_false(any(grepl("not joint|left out", .fit$runInfo)), label = .m)
      .se <- unname(sqrt(diag(.fit$cov))[.msaemSparseSe])
      .msaemExpectSe(.se, .ref[[.m]], .tol[[.m]], .m)
      # free tka gave condition numbers of 2e6 (parallel) and 5e7 (msaem)
      .msaemExpectIdentified(.fit, .m)
    }
  })
  test_that("linFim estimates the mixing probability with the thetas (#2286)", {
    # a linear shared-eta mixture, y = tcl_k + eta + eps, with p free: the
    # corrected joint information is the exact marginal observed information
    .n <- 7
    .y <- rbind(
      log(2) + c(-0.21, -0.02, 0.11, -0.3, 0.05, -0.12, 0.08),
      log(2.8) + c(0.1, 0.28, -0.05, 0.2, 0.31, 0.02, 0.15),
      log(2.4) + c(0.03, -0.1, 0.12, 0.0, -0.06, 0.09, 0.01),
      log(2) + c(0.4, 0.3, 0.5, 0.35, 0.42, 0.28, 0.33),
      log(2.8) + c(-0.3, -0.42, -0.25, -0.38, -0.31, -0.29, -0.4)
    )
    .V <- 0.01 + diag(0.04, .n)
    .ldens <- function(y, m) {
      -0.5 * (drop(crossprod(y - m, solve(.V, y - m))) + determinant(.V)$modulus + .n * log(2 * pi))
    }
    .lw <- function(th) {
      t(apply(.y, 1, function(y) log(c(th[3], 1 - th[3])) + vapply(th[1:2], function(t) .ldens(y, t), double(1))))
    }
    .ll <- function(th) {
      .l <- .lw(th)
      sum(log(rowSums(exp(.l))))
    }
    .th <- optim(
      c(log(c(2, 2.8)), 0.5),
      function(x) -.ll(x),
      method = "L-BFGS-B",
      lower = c(-Inf, -Inf, 0.01),
      upper = c(Inf, Inf, 0.99),
      control = list(factr = 1e-2, pgtol = 0)
    )$par
    .h <- 1e-4
    .H <- matrix(0, 3, 3)
    for (.a in 1:3) {
      for (.b in 1:3) {
        .f <- function(da, db) {
          .t <- .th
          .t[.a] <- .t[.a] + da
          .t[.b] <- .t[.b] + db
          .ll(.t)
        }
        .H[.a, .b] <- -(.f(.h, .h) - .f(.h, -.h) - .f(-.h, .h) + .f(-.h, -.h)) / (4 * .h^2)
      }
    }
    .e <- eigen(.V, symmetric = TRUE)
    .iV5 <- diag(1 / sqrt(.e$values)) %*% t(.e$vectors)
    .pk <- lapply(1:2, function(k) {
      lapply(seq_len(nrow(.y)), function(i) {
        .x <- matrix(0, .n, 2)
        .x[, k] <- 1
        .x <- .iV5 %*% .x
        list(x = .x, s = drop(crossprod(.x, .iV5 %*% (.y[i, ] - .th[k]))))
      })
    })
    .w <- exp(.lw(.th))
    .w <- .w / rowSums(.w)
    expect_gt(mean(.w[, 1] * .w[, 2]), 0.03)
    .X <- do.call(
      rbind,
      lapply(1:2, function(k) {
        do.call(rbind, lapply(seq_along(.pk[[k]]), function(i) sqrt(.w[i, k]) * .pk[[k]][[i]]$x))
      })
    )
    .p <- c(.th[3], 1 - .th[3])
    .pA <- .saemLinFimMixProbScore(.p, TRUE, .w)
    expect_equal(.pA, matrix(c(1 / .p[1], -1 / .p[2]), 1))
    .mixInfo <- .pA %*% (colSums(.w) * t(.pA))
    .cov <- .saemLinFimLabelCov(.X, .saemLinFimLabelVar(.w, .pk, .pA), solve(crossprod(.X)), .mixInfo)
    expect_equal(.cov, solve(.H), tolerance = 1e-4)
    # a fixed probability has no score; a penalized one is not at its score zero
    expect_null(.saemLinFimMixProbScore(.p, FALSE, .w))
    expect_null(.saemLinFimMixProbScore(.p + c(0.1, -0.1), TRUE, .w))
    # three components, the second fixed: the free probability's information
    # less its label variance is the observed sum_i (A w_i)^2 at any p
    .w3 <- rbind(c(0.6, 0.3, 0.1), c(0.1, 0.1, 0.8), c(0, 0.2, 0.8), c(0.1, 0.6, 0.3))
    .p3 <- colMeans(.w3)
    .a3 <- .saemLinFimMixProbScore(.p3, c(TRUE, FALSE), .w3)
    expect_equal(.a3, matrix(c(1 / .p3[1], 0, -1 / .p3[3]), 1))
    .pk3 <- lapply(1:3, function(k) lapply(1:4, function(i) list(s = 0)))
    .lv3 <- .saemLinFimLabelVar(.w3, .pk3, .a3)
    .si <- drop(.a3 %*% t(.w3))
    expect_equal(drop(.a3 %*% (colSums(.w3) * t(.a3))) - .lv3[2, 2], sum(.si^2))
    skip_on_cran()
    .mod <- .msaemSparseMod()
    # parallel at CL 2/6 against the exact SEs, as above
    .cl2 <- c(parallel = 6, msaem = 3.5)
    .tol <- c(parallel = 0.15, msaem = 0.03)
    .ref <- list(parallel = c(0.104, 0.0884, 0.0998), msaem = c(0.0755, 0.174, 0.122))
    for (.m in names(.ref)) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .msaemSharedEtaData(2, .cl2[[.m]], c(4, 24), 0.3),
        "saem",
        control = saemControl(
          print = 0,
          seed = 1,
          calcTables = FALSE,
          covMethod = "linFim",
          mixSampleMethod = .m,
          mixProbMethod = "regularized"
        )
      )))
      expect_equal(.fit$covMethod, "linFim", label = .m)
      # estimated jointly: p1 correlates with the component thetas
      expect_true(all(.fit$cov["p1", c("tcl1", "tcl2")] != 0), label = .m)
      .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2", "p1"), "SE"])
      .msaemExpectSe(.se, .ref[[.m]], .tol[[.m]], .m)
      expect_equal(.se[3], sqrt(.fit$cov["p1", "p1"]), label = .m)
    }
  })
  test_that("the residual variance's second derivative matches its first (#2286)", {
    .f <- c(0.5, 2, 7)
    .w <- c(1, 1.3, 0.8)
    for (.ap in 1:2) {
      # the first derivative at parameters (a, b, c)
      .d1 <- function(type, th) {
        .fac <- .f^th[3]
        .g <- .w * if (.ap == 1) th[1] + th[2] * .fac else sqrt(th[1]^2 + th[2]^2 * .fac^2)
        .saemResidVarDeriv(type, .g, .fac, th[1], th[2], .w, .ap, log(.f))
      }
      .th <- c(0.3, 0.2, 0.7)
      .fac <- .f^.th[3]
      .g <- .w * if (.ap == 1) .th[1] + .th[2] * .fac else sqrt(.th[1]^2 + .th[2]^2 * .fac^2)
      for (.x in 1:3) {
        for (.y in 1:3) {
          .h <- replace(numeric(3), .y, 1e-6)
          .fd <- (.d1(.x, .th + .h) - .d1(.x, .th - .h)) / 2e-6
          .an <- .saemResidVarDeriv2(.x, .y, .g, .fac, .th[1], .th[2], .w, .ap, log(.f))
          expect_equal(.an, .fd, tolerance = 1e-6, label = paste(.ap, .x, .y))
        }
      }
    }
  })
  test_that("a residual pair's second derivative stays on its own endpoint (#2286)", {
    # endpoint 1: add + prop (combined2); endpoint 2: add; rows 1:2 / 3:4
    .v <- list(
      resNames = c("a1", "b1", "a2"),
      resType = c(1L, 2L, 1L),
      resEndpnt = c(1L, 1L, 2L),
      endpnt = c(1L, 1L, 2L, 2L),
      g = c(0.5, 0.7, 0.3, 0.3),
      fac0 = c(1, 2, 3, 4),
      ares = c(0.2, 0.2, 0.3, 0.3),
      bres = c(0.25, 0.25, 0, 0),
      resW = rep(1, 4),
      addProp = c(2, 2, 1, 1),
      logBase0 = rep(0, 4),
      gZero = c(FALSE, FALSE, FALSE, TRUE)
    )
    .d2 <- .saemLinFimVarD2(1:4, .v)
    expect_null(.d2[[1, 3]])
    expect_null(.d2[[2, 3]])
    expect_equal(.d2[[1, 1]], c(2, 2, 0, 0))
    expect_equal(.d2[[2, 2]], c(2, 8, 0, 0))
    expect_equal(.d2[[1, 2]], c(0, 0, 0, 0))
    # a replaced (zero) SD row is constant
    expect_equal(.d2[[3, 3]], c(0, 0, 2, 0))
  })
  test_that("linFim inverts a mixture's theta and variance blocks jointly (#2286)", {
    # y = tcl_k + eta + eps with Omega estimated: by Louis' identity the
    # corrected observed information is the exact marginal one
    .n <- 7
    .y <- rbind(
      log(2) + c(-0.21, -0.02, 0.11, -0.3, 0.05, -0.12, 0.08),
      log(2.8) + c(0.1, 0.28, -0.05, 0.2, 0.31, 0.02, 0.15),
      log(2.4) + c(0.03, -0.1, 0.12, 0.0, -0.06, 0.09, 0.01),
      log(2) + c(0.4, 0.3, 0.5, 0.35, 0.42, 0.28, 0.33),
      log(2.8) + c(-0.3, -0.42, -0.25, -0.38, -0.31, -0.29, -0.4)
    )
    .one <- rep(1, .n)
    .Vf <- function(om, sd) om * tcrossprod(.one) + diag(sd^2, .n)
    .ldens <- function(y, m, om, sd) {
      .V <- .Vf(om, sd)
      -0.5 * (drop(crossprod(y - m, solve(.V, y - m))) + determinant(.V)$modulus + .n * log(2 * pi))
    }
    .lw <- function(th) {
      t(apply(.y, 1, function(y) log(0.5) + vapply(th[1:2], function(t) .ldens(y, t, th[3], th[4]), double(1))))
    }
    .ll <- function(th) sum(log(rowSums(exp(.lw(th)))))
    .th <- optim(
      c(log(c(2, 2.8)), 0.01, 0.2),
      function(x) -.ll(x),
      method = "L-BFGS-B",
      lower = c(-Inf, -Inf, 1e-4, 0.01),
      control = list(factr = 1e-2, pgtol = 0)
    )$par
    .hs <- c(1e-4, 1e-4, 1e-6, 1e-5)
    .H <- matrix(0, 4, 4)
    for (.a in 1:4) {
      for (.b in 1:4) {
        .f <- function(da, db) {
          .t <- .th
          .t[.a] <- .t[.a] + da
          .t[.b] <- .t[.b] + db
          .ll(.t)
        }
        .ha <- .hs[.a]
        .hb <- .hs[.b]
        .H[.a, .b] <- -(.f(.ha, .hb) - .f(.ha, -.hb) - .f(-.ha, .hb) + .f(-.ha, -.hb)) / (4 * .ha * .hb)
      }
    }
    .V <- .Vf(.th[3], .th[4])
    .iV <- solve(.V)
    .e <- eigen(.V, symmetric = TRUE)
    .iV5 <- diag(1 / sqrt(.e$values)) %*% t(.e$vectors)
    # the residual SD first, as .saemLinFimVarA() orders them, then Omega
    .sd <- rep(.th[4], .n)
    .A <- list(.iV * rep(.saemResidVarDeriv(1L, .sd, 1, .sd, 0, 1, 1), each = .n), .iV %*% tcrossprod(.one))
    .d2 <- matrix(list(.saemResidVarDeriv2(1L, 1L, .sd, 1, .sd, 0, 1, 1)), 1, 1)
    .pk <- lapply(1:2, function(k) {
      lapply(seq_len(nrow(.y)), function(i) {
        .d <- matrix(0, .n, 2)
        .d[, k] <- 1
        .r <- .y[i, ] - .th[k]
        .vr <- .iV %*% .r
        c(
          list(
            x = .iV5 %*% .d,
            b = .saemLinFimVarInfo(.A),
            s = drop(crossprod(.d, .vr)),
            bo = .saemLinFimVarObs(.A, .vr, .V, diag(.iV), .d2)
          ),
          .saemLinFimVarScore(.A, .r, .vr, .d)
        )
      })
    })
    .w <- exp(.lw(.th))
    .w <- .w / rowSums(.w)
    expect_gt(max(.w[, 1] * .w[, 2]), 0.2)
    .sum <- function(f) {
      Reduce(`+`, unlist(lapply(1:2, function(k) lapply(1:5, function(i) f(k, i))), recursive = FALSE))
    }
    .X <- do.call(
      rbind,
      lapply(1:2, function(k) do.call(rbind, lapply(1:5, function(i) sqrt(.w[i, k]) * .pk[[k]][[i]]$x)))
    )
    .vi <- list(
      C = .sum(function(k, i) .w[i, k] * .pk[[k]][[i]]$cr),
      B = .sum(function(k, i) .w[i, k] * .pk[[k]][[i]]$b)
    )
    .bo <- .sum(function(k, i) .w[i, k] * .pk[[k]][[i]]$bo)
    .cov <- .saemLinFimLabelCov(
      .X,
      .saemLinFimLabelVar(.w, .pk),
      solve(crossprod(.X)),
      varInfo = list(C = .vi$C, B = .bo)
    )
    .cr <- attr(.cov, "crossCov")
    .info <- solve(rbind(cbind(.cov, .cr), cbind(t(.cr), attr(.cov, "varCov"))))
    expect_equal(.info, .H[c(1, 2, 4, 3), c(1, 2, 4, 3)], tolerance = 1e-4)
    # an indefinite joint block keeps the thetas' correction apart from it
    .vi$B <- .vi$B / 1e4
    expect_warning(
      .c2 <- .saemLinFimLabelCov(.X, .saemLinFimLabelVar(.w, .pk), solve(crossprod(.X)), varInfo = .vi),
      "not joint"
    )
    expect_null(attr(.c2, "varCov"))
    expect_equal(solve(.c2), .H[1:2, 1:2], tolerance = 1e-4)
    # the joint block needs soft labels and Gaussian (uncensored) residuals
    expect_true(.saemLinFimMixSoft(.w))
    expect_false(.saemLinFimMixSoft(rbind(c(1, 0), c(0, 1))))
    .env <- new.env()
    .env$origData <- data.frame(ID = 1, DV = 1:2, cens = c(0, 1))
    expect_true(.saemLinFimCensored(.env))
    .env$origData$cens <- 0
    expect_false(.saemLinFimCensored(.env))
    skip_on_cran()
    # identified, softly classified; closer components merge under parallel, where
    # the exact information is indefinite (#2331)
    .d <- .msaemSharedEtaData(2, 6, c(4, 24), 0.3)
    .mod <- .msaemSparseMod()
    .fit <- suppressMessages(nlmixr2(
      .mod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 1,
        calcTables = FALSE,
        covMethod = "linFim",
        mixSampleMethod = "parallel",
        mixProbMethod = "regularized"
      )
    ))
    expect_equal(.fit$covMethod, "linFim")
    .w <- .fit$env$saem$mixWeights
    expect_gt(mean(.w[, 1] * .w[, 2]), 0.03)
    expect_false(any(grepl("not joint|left out", .fit$runInfo)))
    expect_true(all(.fit$cov[c("tcl1", "tcl2"), c("add.sd", "om.eta.cl")] != 0))
    .se <- sqrt(diag(.fit$cov))[c("tcl1", "tcl2", "add.sd", "om.eta.cl")]
    # the exact marginal observed information's SEs
    .msaemExpectSe(unname(.se), c(0.104, 0.0884, 0.0399, 0.0315), 0.15, "linFim")
  })
  test_that("linFim keeps the thetas' label variance with the probabilities apart (#2308)", {
    .X <- diag(sqrt(10), 2)
    # the theta-probability label covariance leaves the joint block indefinite
    .lv <- matrix(c(1, 0, 4.9, 0, 1, 0, 4.9, 0, 4), 3)
    expect_warning(
      .cov <- .saemLinFimLabelCov(.X, .lv, solve(crossprod(.X)), matrix(5)),
      "probabilities not joint"
    )
    expect_equal(.cov, diag(1 / 9, 2))
    # with a variance block, it stays joint with the thetas
    .vi <- list(C = matrix(0.5, 2, 1), B = matrix(4))
    .lv4 <- matrix(0, 4, 4)
    .lv4[-3, -3] <- .lv
    .lv4[3, 3] <- 1
    expect_warning(
      .cov <- .saemLinFimLabelCov(.X, .lv4, solve(crossprod(.X)), matrix(5), .vi),
      "probabilities not joint"
    )
    .inf <- rbind(cbind(diag(9, 2), 0.5), c(0.5, 0.5, 3))
    expect_equal(attr(.cov, "varCov"), solve(.inf)[3, 3, drop = FALSE])
    # positive definite: the probability rows are appended
    .lv[c(3, 7)] <- 1
    expect_equal(dim(.saemLinFimLabelCov(.X, .lv, solve(crossprod(.X)), matrix(5))), c(3L, 3L))
  })
  test_that("msaem scores the probabilities at draw-averaged responsibilities (#2308)", {
    skip_on_cran()
    # closer components, or less residual noise, have an indefinite observed
    # information here (#2331)
    .d <- .msaemSharedEtaData(2, 4.5, sd = 0.3)
    .mod <- .msaemSparseMod()
    .se <- lapply(c(fim = "fim", linFim = "linFim"), function(.cm) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "saem",
        control = saemControl(
          print = 0,
          seed = 1,
          calcTables = FALSE,
          covMethod = .cm,
          mixSampleMethod = "msaem",
          mixProbMethod = "regularized"
        )
      )))
      expect_equal(.fit$covMethod, .cm)
      # the reported weights are averaged over the draws, and p1 is their mean
      .s <- .fit$env$saem
      .w <- attr(.s$mpostPhiMix, "w")
      expect_equal(.s$mixWeights, .w / rowSums(.w), tolerance = 1e-10)
      expect_equal(.s$mixProb[1], mean(.w[, 1] / rowSums(.w)), tolerance = 1e-10)
      # one draw's weights were nearly 0/1; the overlap shows over the draws
      expect_gt(mean(.w[, 1] * (1 - .w[, 1])), 0.02)
      if (.cm == "fim") {
        expect_equal(.s$HaMixP, 1L)
        expect_gt(.s$mixFimDrawsN, 0L)
        expect_true(all(.fit$cov["p1", c("tcl1", "tcl2")] != 0))
      }
      unname(.fit$parFixedDf[c("tcl1", "tcl2", "p1"), "SE"])
    })
    # the two information matrices agree once both use the same weights
    expect_equal(.se$linFim, .se$fim, tolerance = 0.15)
    # and with the exact marginal information, from adaptive quadrature
    .msaemExpectSe(.se$fim, c(0.103, 0.0666, 0.104), 0.08, "fim")
  })
})
