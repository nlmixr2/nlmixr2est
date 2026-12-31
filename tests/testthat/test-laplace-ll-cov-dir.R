nmTest({
  # An ll() endpoint on the chain-rule route with a mu-referenced covariate coefficient: the coefficient's
  # first derivative is its eta's column scaled by the covariate, written after the chain-rule columns.
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wt_cl <- 0.75
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + wt_cl * log(WT / 70) + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  test_that("ll() chain rule: a covariate direction scales its eta's first-derivative column", {
    skip_on_cran()
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(.m)))
    .ui$control <- list(foceiConstCovs = "WT")
    .d <- .foceiOuterDirsLL(.ui)
    .am <- suppressMessages(.foceiAnalyticAugModelDirs(.ui, .d$dirs, third = TRUE))
    expect_false(is.null(.am))
    .l <- strsplit(rxode2::rxNorm(.am$augMod), "\n")[[1]]
    .wt <- paste0("rx_f1_THETA_", .ui$iniDf$ntheta[which(.ui$iniDf$name == "wt_cl")], "_=")
    .cov <- .l[startsWith(.l, .wt)]
    expect_length(.cov, 1L)
    expect_true(grepl("*rx_f1_ETA_", .cov, fixed = TRUE))
    # the eta column it reads comes from the chain rule and is written before it
    .eta <- which(startsWith(.l, "rx_f1_ETA_"))
    expect_true(length(.eta) > 0L)
    expect_true(all(grepl("rx_Lp1_", .l[.eta], fixed = TRUE)))
    expect_true(all(.eta < which(startsWith(.l, .wt))))
  })
  test_that("outerShare = FALSE writes the log-density partials without shared temporaries", {
    skip_on_cran()
    skip_if_not(.rxHasSeShare())
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(.m)))
    .d <- .foceiOuterDirsLL(.ui)
    .n <- function(share) {
      .ui$control <- list(foceiConstCovs = "WT", outerShare = share)
      .am <- suppressMessages(.foceiAnalyticAugModelDirs(.ui, .d$dirs, third = TRUE))
      sum(grepl("^rx_expr_L[0-9]+__", strsplit(rxode2::rxNorm(.am$augMod), "\n")[[1]]))
    }
    expect_gt(.n(TRUE), 0L)
    expect_identical(.n(FALSE), 0L)
  })
  test_that("ll() chain rule with a covariate direction: analytic gradient matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .th <- rxode2::rxCores()
    on.exit(rxode2::setRxThreads(.th), add = TRUE)
    rxode2::setRxThreads(1L)
    fit <- suppressWarnings(suppressMessages(nlmixr2(
      .m,
      nlmixr2data::theo_sd,
      "laplace",
      laplaceControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        sigdig = 10L,
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      )
    )))
    og <- nlmixr2ObjGrad(fit)
    expect_gt(attr(og, "nAnalyticGradDirect"), 0L)
    th <- fit$theta
    .obj <- function(t) nlmixr2ObjGrad(fit, theta = t)$objective
    fd <- vapply(
      names(th),
      function(n) {
        .d <- function(h) {
          tp <- th
          tm <- th
          tp[n] <- th[[n]] + h
          tm[n] <- th[[n]] - h
          (.obj(tp) - .obj(tm)) / (2 * h)
        }
        h <- 1e-3 * max(abs(th[[n]]), 0.1)
        (4 * .d(h / 2) - .d(h)) / 3
      },
      numeric(1)
    )
    for (n in names(th)) {
      expect_equal(og$gradient[[n]], fd[[n]], tolerance = 1e-4, label = n)
    }
  })
})
