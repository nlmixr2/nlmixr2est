nmTest({
  # 40 subjects, two clearances with 20% variability, closed-form oral 1-cmt
  .mixMergeData <- function(cl, tt, sd) {
    rxode2::rxWithSeed(42, {
      .n <- 40
      .cl <- ifelse(rxode2::rxbinom(1, 0.5, n = .n) == 1, cl[1], cl[2]) * exp(rxode2::rxnorm(0, 0.2, .n))
      .z <- rep(0, length(tt))
      do.call(
        rbind,
        lapply(seq_len(.n), function(i) {
          .k <- .cl[i] / 24
          .cp <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * tt) - exp(-1.5 * tt)) + rxode2::rxnorm(0, sd, length(tt))
          data.frame(ID = i, TIME = c(0, tt), AMT = c(100, .z), EVID = c(1, .z), DV = c(0, .cp), CMT = c(1, .z + 2))
        })
      )
    })
  }

  .mixMergeMod <- function() {
    ini({
      tka <- fix(log(1.5))
      tcl1 <- log(2)
      tcl2 <- log(4)
      tv <- log(24)
      p1 <- 0.5
      eta.cl ~ 0.1
      eta.v ~ fix(0.01)
      add.sd <- 0.3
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

  .mixMergeFit <- function(mod, data, seed) {
    suppressMessages(suppressWarnings(nlmixr2(
      mod,
      data,
      "saem",
      control = saemControl(
        print = 0,
        seed = seed,
        calcTables = FALSE,
        covMethod = "",
        mixProbMethod = "regularized",
        mixSampleMethod = "parallel"
      )
    )))
  }

  test_that("the parallel sampler keeps overlapping components apart on sparse data (#2361)", {
    skip_on_cran()
    .d <- .mixMergeData(c(2, 3.5), c(4, 24), 0.3)
    # exact EM (quadrature) ends at tcl1/tcl2 0.855/1.314 with the regularized
    # probability and at 0.892/1.536 without; the sampler ended near 1.12/1.01
    for (.seed in 1:2) {
      .fit <- .mixMergeFit(.mixMergeMod, .d, .seed)
      .tcl <- unname(.fit$theta[c("tcl1", "tcl2")])
      expect_gt(diff(.tcl), 0.3, label = paste("separation, seed", .seed))
      expect_equal(.tcl[1], 0.855, tolerance = 0.12)
      # soft weights, not a fixed classification
      .w <- .fit$env$saem$mixWeights
      expect_true(any(.w > 0.05 & .w < 0.95))
    }
  })

  test_that("shared-eta components started at the same value separate (#2361)", {
    skip_on_cran()
    # equal starts are a stationary point of EM; sampling noise alone left
    # seeds 2, 3 and 5 merged
    .d <- .mixMergeData(c(1.2, 6), c(0.5, 1, 2, 4, 8, 12, 24), 0.1)
    .mod <- rxode2::ini(.mixMergeMod, tcl1 = log(3), tcl2 = log(3), add.sd = 0.1)
    .fit <- .mixMergeFit(.mod, .d, 2)
    expect_equal(sort(unname(.fit$theta[c("tcl1", "tcl2")])), log(c(1.2, 6)), tolerance = 0.1)
  })

  test_that("averaging does not hold components at equal or near-equal starts (#2361)", {
    skip_on_cran()
    # averaging from the first iteration merged both of these seeds
    .d <- .mixMergeData(c(1.2, 6), c(0.5, 1, 2, 4, 8, 12, 24), 0.1)
    .split <- function() {
      ini({
        tka <- fix(log(1.5))
        tcl1 <- log(3)
        tcl2 <- log(3)
        tv <- log(24)
        p1 <- 0.5
        eta.cl1 ~ 0.1
        eta.cl2 ~ 0.1
        eta.v ~ 0.01
        add.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .two <- function() {
      ini({
        tka <- fix(log(1.5))
        tcl1 <- log(3)
        tcl2 <- log(3)
        tv1 <- log(20)
        tv2 <- log(28)
        p1 <- 0.5
        eta.cl ~ 0.1
        eta.v ~ 0.01
        add.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- mix(exp(tv1 + eta.v), p1, exp(tv2 + eta.v))
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    for (.m in list(list("split eta", .split, 1), list("two parameters", .two, 2))) {
      .fit <- .mixMergeFit(.m[[2]], .d, .m[[3]])
      expect_equal(
        sort(unname(.fit$theta[c("tcl1", "tcl2")])),
        log(c(1.2, 6)),
        tolerance = 0.1,
        label = .m[[1]]
      )
    }
  })

  test_that("saem warns when the components nearly merge, not when they are apart (#2361)", {
    skip_on_cran()
    .d <- .mixMergeData(c(2, 3.5), c(4, 24), 0.3)
    .warn <- function(fit) grep("nearly merged", fit$runInfo, value = TRUE)
    # component clearances held 10% apart: no subject is classified
    .near <- rxode2::ini(.mixMergeMod, tcl1 = fix(log(2.6)), tcl2 = fix(log(2.86)))
    expect_equal(
      .warn(.mixMergeFit(.near, .d, 1)),
      "mixture classes 1 and 2 nearly merged; their SEs are unreliable"
    )
    expect_length(.warn(.mixMergeFit(.mixMergeMod, .d, 1)), 0L)
    # tka free without an eta: its sampling keeps the weights at one iteration's
    # draws, whose noise hid the merge
    .free <- rxode2::ini(.near, tka = unfix(log(1.5)))
    .fit <- .mixMergeFit(.free, .d, 1)
    expect_length(.warn(.fit), 1L)
    expect_false(isTRUE(all.equal(.fit$env$saem$mixWeights, .fit$env$saem$mixWeightsAvg)))
  })
})
