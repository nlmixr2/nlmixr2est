nmTest({
  # the design of #2385: 40 subjects, two overlapping clearances, closed-form
  # oral 1-cmt
  .mixNonMuData <- function(cl = c(2, 3.5), v = c(24, 24)) {
    rxode2::rxWithSeed(42, {
      .tt <- c(1, 4, 12, 24)
      .c2 <- 2L - (rxode2::rxbinom(1, 0.5, n = 40) == 1)
      .cl <- cl[.c2] * exp(rxode2::rxnorm(0, 0.2, 40))
      do.call(
        rbind,
        lapply(1:40, function(i) {
          .v <- v[.c2[i]]
          .k <- .cl[i] / .v
          .cp <- 100 * 1.5 / (.v * (1.5 - .k)) * (exp(-.k * .tt) - exp(-1.5 * .tt))
          data.frame(ID = i, TIME = .tt, AMT = 0, EVID = 0, DV = .cp + rxode2::rxnorm(0, 0.3, 4))
        })
      )
    })
  }

  .mixNonMuFit <- function(mod, data, ...) {
    suppressMessages(suppressWarnings(nlmixr2(
      mod,
      data,
      "saem",
      saemControl(print = 0, seed = 1, nBurn = 150, nEm = 150, calcTables = FALSE, covMethod = "", ...)
    )))
  }

  .mixMethods <- list(
    list(mixProbMethod = "regress"),
    list(mixProbMethod = "regularized"),
    list(mixProbMethod = "regularized", mixSampleMethod = "msaem")
  )

  test_that("saem mix() estimates thetas without an eta on a normal endpoint (#2385)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl1 <- log(2)
        tcl2 <- log(4)
        tv <- log(24)
        p1 <- 0.5
        eta.cl ~ 0.1
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
        v <- exp(tv)
        k <- cl / v
        cp <- 100 * ka / (v * (ka - k)) * (exp(-k * t) - exp(-ka * t))
        cp ~ add(add.sd)
      })
    }
    .d <- .mixNonMuData()
    for (.m in .mixMethods) {
      .f <- do.call(.mixNonMuFit, c(list(.mod, .d), .m))
      .info <- paste(unlist(.m), collapse = "/")
      expect_true(any(grepl("numerical (newton): tka, tv", .f$runInfo, fixed = TRUE)), info = .info)
      # exact marginal optimum (quadrature): ka 1.68, v 24.8; sampled per
      # component, ka ended between 3 and 6
      expect_equal(unname(exp(fixef(.f)["tka"])), 1.68, tolerance = 0.05, info = .info)
      expect_equal(unname(exp(fixef(.f)["tv"])), 24.8, tolerance = 0.03, info = .info)
      # the shared-eta component thetas still follow their eta's recentering
      expect_false(isTRUE(all.equal(unname(fixef(.f)["tcl2"]), log(4))), info = .info)
      if (.m$mixProbMethod == "regress") {
        expect_equal(unname(fixef(.f)[c("tcl1", "tcl2")]), c(0.775, 1.308), tolerance = 0.08, info = .info)
      }
    }
  })

  test_that("saem mix() keeps component-specific thetas without an eta apart (#2385)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(3)
        tv1 <- log(20)
        tv2 <- log(40)
        p1 <- 0.5
        eta.cl ~ 0.1
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- mix(exp(tv1), p1, exp(tv2))
        k <- cl / v
        cp <- 100 * ka / (v * (ka - k)) * (exp(-k * t) - exp(-ka * t))
        cp ~ add(add.sd)
      })
    }
    .d <- .mixNonMuData(cl = c(3, 3), v = c(18, 45))
    for (.m in .mixMethods) {
      .f <- do.call(.mixNonMuFit, c(list(.mod, .d), .m))
      # msaem may swap the labels
      expect_equal(
        sort(unname(exp(fixef(.f)[c("tv1", "tv2")]))),
        c(18, 45),
        tolerance = 0.1,
        info = paste(unlist(.m), collapse = "/")
      )
    }
  })
})
