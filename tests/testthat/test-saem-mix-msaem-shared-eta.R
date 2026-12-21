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
    # sparse, noisy data under soft EM: the components overlap and subjects are
    # only softly classified, so the label adds score variance (to the
    # residual score too, as add.sd is estimated)
    .d <- .msaemSharedEtaData(2, 3.5, c(4, 24), 0.3)
    .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3))
    # with the weights standing in for the labels: parallel 0.071/0.070/0.0273,
    # msaem 0.0192/0.0291/0.0288
    .ref <- list(parallel = c(0.124, 0.121, 0.0315), msaem = c(0.0208, 0.0355, 0.0332))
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
      .se <- unname(.fit$parFixedDf[c("tcl1", "tcl2", "add.sd"), "SE"])
      expect_equal(.se, .ref[[.m]], tolerance = 0.05, label = .m)
    }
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
    expect_equal(.saemLinFimLabelVar(.w, .pk), matrix(0, 2, 2))
    .X <- diag(2)
    expect_equal(.saemLinFimLabelCov(.X, diag(c(0.5, 0.5)), diag(2)), diag(c(2, 2)))
    expect_warning(
      .r <- .saemLinFimLabelCov(.X, diag(2), diag(2)),
      "label variance left out"
    )
    expect_equal(.r, diag(2))
    skip_on_cran()
    .d <- .msaemSharedEtaData(2, 3.5, c(4, 24), 0.3)
    .mod <- rxode2::ini(.msaemSharedEtaMod, add.sd = unfix(0.3))
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .mod,
      .d,
      "saem",
      control = saemControl(
        print = 0,
        seed = 1,
        calcTables = FALSE,
        covMethod = "linFim",
        mixSampleMethod = "msaem",
        mixProbMethod = "regularized"
      )
    )))
    expect_equal(.fit$covMethod, "linFim")
    # with the weights standing in for the labels these were 0.352/0.881
    expect_equal(unname(.fit$parFixedDf[c("tcl1", "tcl2"), "SE"]), c(0.379, 0.958), tolerance = 0.03)
  })
})
