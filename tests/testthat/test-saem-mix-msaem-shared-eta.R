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
      # each component is linearized at its own posterior; msaem has one eta
      expect_length(.fit$env$saem$mpostPhiMix, if (.m == "parallel") 2L else 0L)
      # each subject linearized under its own component: close to the FIM SEs
      expect_equal(unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"]), c(0.057, 0.049), tolerance = 0.1, label = .m)
    }
  })
  test_that("FIM SEs of shared-eta thetas include the label variance (#2280)", {
    skip_on_cran()
    # overlapping components under soft EM: the parallel fit classifies
    # subjects only softly, so the label adds score variance (to the residual
    # score too, as add.sd is estimated)
    .d <- .msaemSharedEtaData(2, 3.5, c(0.5, 1, 2, 4, 8, 12, 24), 0.3)
    .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3))
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 1,
        calcTables = FALSE,
        covMethod = "fim",
        mixSampleMethod = "parallel",
        mixProbMethod = "regularized"
      )
    )))
    expect_equal(.fit$covMethod, "fim")
    .w <- .fit$env$saem$mixWeights
    expect_gt(mean(.w[, 1] * (1 - .w[, 1])), 0.1)
    # with the weights standing in for the labels: 0.074/0.073/0.0131; the
    # label-corrected linFim of the same fit gives 0.129/0.135
    .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2", "add.sd"), "SE"])
    expect_equal(.se, c(0.136, 0.134, 0.0136), tolerance = 0.05)
  })

  test_that("msaem's label variance keeps its FIM positive definite (#2280)", {
    skip_on_cran()
    # the label taken at the pooled posterior turned the information indefinite
    # (fim fell back to linFim), and its mean and variance disagreed (0.063/0.071)
    .d <- .msaemSharedEtaData(2, 3.5, c(0.5, 1, 2, 4, 8, 12, 24), 0.3)
    .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3))
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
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
    expect_equal(.fit$covMethod, "fim")
    # the same fit's linFim SEs, an independent route: 0.054/0.055/0.0167
    .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2", "add.sd"), "SE"])
    expect_equal(.se, c(0.054, 0.055, 0.0167), tolerance = 0.1)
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
    expect_warning(.lv <- .covSite(".saemLinFimLabelVar", .saemLinFimLabelVar(.w, .pk)), "ll\\(\\) rows")
    expect_equal(.lv, matrix(0, 2, 2))
    .X <- diag(2)
    expect_equal(.saemLinFimLabelCov(.X, diag(c(0.5, 0.5)), diag(2)), diag(c(2, 2)))
    expect_warning(
      .r <- .covSite(".saemLinFimLabelCov", .saemLinFimLabelCov(.X, diag(2), diag(2))),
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
    .d <- .msaemSharedEtaData(2, 3.5, c(0.5, 1, 2, 4, 8, 12, 24), 0.3)
    .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3))
    # parallel: close to its own FIM SEs (0.136/0.134); with the weights
    # standing in for the labels linFim gave 0.077/0.079.  msaem was 0.052/0.052
    .ref <- list(parallel = c(0.136, 0.134), msaem = c(0.0539, 0.0548))
    .tol <- list(parallel = 0.1, msaem = 0.03)
    for (.m in names(.ref)) {
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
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
      .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"])
      expect_equal(.se, .ref[[.m]], tolerance = .tol[[.m]], label = .m)
    }
  })
})
