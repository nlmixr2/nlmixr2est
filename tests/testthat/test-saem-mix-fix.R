test_that("a free proportion beside a fix()ed one gets the constrained SE (#2698)", {
  .mod <- function() {
    ini({
      tcl <- log(3)
      tcl2 <- log(5)
      tcl3 <- log(8)
      tv <- log(20)
      p1 <- fix(0.4)
      p2 <- 0.18
      eta.cl ~ 0.1
      add.sd <- 0.1
    })
    model({
      cl <- mix(exp(tcl + eta.cl), p1, exp(tcl2 + eta.cl), p2, exp(tcl3 + eta.cl))
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  # hard memberships 50/15/35: p2 is 15/50 of the 0.6 that p1 leaves
  .r <- cbind(
    rep(c(1, 0, 0), c(50, 15, 35)),
    rep(c(0, 1, 0), c(50, 15, 35)),
    rep(c(0, 0, 1), c(50, 15, 35))
  )
  .e <- new.env(parent = emptyenv())
  .e$ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
  .e$mixProbabilities <- c(0.4, 0.18, 0.42)
  .e$cov <- matrix(4, 1, 1, dimnames = list("tcl", "tcl"))
  .e$mixList <- lapply(1:3, function(.j) data.frame(prob = .r[, .j]))
  .mixCovAppendBlock(.e)
  expect_equal(rownames(.e$cov), c("tcl", "p2"))
  expect_equal(unname(.e$cov["p2", "p2"]), 0.36 * 0.3 * 0.7 / 50)
})

nmTest({
  test_that("saem keeps a fix()ed mixing probability (#2698)", {
    .testSeed(2698)
    .nSub <- 40L
    .grp <- rep(1:3, c(18L, 8L, 14L))
    .times <- c(0.5, 1, 2, 4, 8, 12)
    .dat <- do.call(
      rbind,
      lapply(seq_len(.nSub), function(i) {
        .cl <- c(1, 4, 12)[.grp[i]]
        .cp <- 320 / 20 * 1.1 / (1.1 - .cl / 20) * (exp(-.cl / 20 * .times) - exp(-1.1 * .times))
        data.frame(
          ID = i,
          TIME = c(0, .times),
          DV = c(NA, .cp + rxode2::rxnorm(0, 0.05, length(.times))),
          AMT = c(320, 0 * .times),
          EVID = c(1, 0 * .times)
        )
      })
    )
    .two <- function() {
      ini({
        tka <- fix(log(1.1))
        tcl1 <- fix(log(1))
        tcl2 <- fix(log(12))
        tv <- fix(log(20))
        p1 <- fix(0.3)
        eta.cl ~ 0.01
        add.sd <- fix(0.05)
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .three <- function() {
      ini({
        tka <- fix(log(1.1))
        tcl1 <- fix(log(1))
        tcl2 <- fix(log(4))
        tcl3 <- fix(log(12))
        tv <- fix(log(20))
        p1 <- fix(0.3)
        p2 <- 0.3
        eta.cl ~ 0.01
        add.sd <- fix(0.05)
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl), p2, exp(tcl3 + eta.cl))
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- function(mod, method) {
      suppressWarnings(nlmixr2(
        mod,
        .dat,
        est = "saem",
        saemControl(print = 0, nBurn = 30L, nEm = 30L, calcTables = FALSE, mixProbMethod = method)
      ))
    }
    for (.m in c("regress", "regularized", "annealed")) {
      .f <- .fit(.two, .m)
      expect_equal(unname(.f$env$mixProbabilities), c(0.3, 0.7), info = .m)
      expect_equal(unname(.f$parFixedDf["p1", "Estimate"]), 0.3, info = .m)
      expect_false("p1" %in% rownames(.f$cov), info = .m)
      # held at every iteration, not only in the reported value
      expect_equal(unique(.f$parHistData$p1), 0.3, info = .m)

      .f <- .fit(.three, .m)
      .p <- unname(.f$env$mixProbabilities)
      .w <- colMeans(.f$env$saem$mixWeights)
      expect_equal(.p[1], 0.3, info = .m)
      # the free ones share the remaining 0.7 in proportion to their memberships
      expect_equal(.p[2:3], 0.7 * .w[2:3] / sum(.w[2:3]), info = .m)
      expect_true(is.finite(.f$cov["p2", "p2"]), info = .m)
      expect_false("p1" %in% rownames(.f$cov), info = .m)
    }
  })
})
