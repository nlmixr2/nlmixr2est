nmTest({
  # A log-density with more than five arguments u still goes through the C++ chain rule (#1905).
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- c(0, 0.7)
      lsd <- c(0, 0.5)
      k1 <- c(0, 0.01)
      k2 <- c(0, 0.001)
      k3 <- c(0, 1e-5)
      k4 <- c(0, 0.02)
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * ((DV - cp) / add.sd)^2 - log(add.sd) - 0.5 * ((log(DV + 1) - log(cp + 1)) / lsd)^2 -
        log(lsd) - k1 * DV - k2 * DV^2 - k3 * DV^4 - k4 * sqrt(DV + 1)
    })
  }
  test_that("a log-density with more than five arguments is split", {
    skip_on_cran()
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(.m)))
    .d <- .foceiOuterDirsLL(.ui)
    .am <- .foceiAnalyticAugModelDirs(.ui, .d$dirs, third = TRUE)
    expect_false(is.null(.am))
    .lhs <- rxode2::rxLhs(.am$augMod)
    expect_gt(.am$cols$lap$nA, 5L)
    expect_true(any(grepl("^rx_Lp2_", .lhs)))
    expect_false(any(grepl("^rx_f2_", .lhs)))
  })
  test_that("the inner eta Hessian also splits more than five arguments", {
    skip_on_cran()
    .et <- c("ETA_1_", "ETA_2_")
    .st <- paste0("s", 1:4)
    .L <- symengine::S("-DV*exp(ETA_1_) - DV^2*exp(ETA_2_) - DV^3*s1 - DV^4*s2 - DV^5*s3 - DV^6*s4")
    expect_gt(length(.foceiLapSplit(.L, c(.st, .et))$syms), 5L)
    .D <- function(.e, .p) symengine::D(symengine::S(.e), symengine::S(.p))
    .lines <- .foceiHdEta2Chain(
      .L,
      .st,
      .et,
      .D,
      function(.e, .p, .q) .D(.D(.e, .q), .p),
      function(.l) {
        force(.l)
        rxode2::rxFromSE(.l)
      }
    )
    expect_false(is.null(.lines))
    expect_true(any(grepl("^rx__d2pred_", .lines)))
  })
  test_that("the split gives the same gradient as the plain build", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .fit <- function(fast) {
      suppressMessages(nlmixr2(
        .m,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          fast = fast,
          maxOuterIterations = 0L,
          calcTables = FALSE,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
        )
      ))
    }
    .f1 <- .fit(TRUE)
    .f0 <- .fit(FALSE)
    .g1 <- nlmixr2ObjGrad(.f1, theta = .f1$theta * 1.02, omega = .f1$omega * 1.1)
    .g0 <- nlmixr2ObjGrad(.f0, theta = .f0$theta * 1.02, omega = .f0$omega * 1.1)
    expect_gt(attr(.g1, "nAnalyticGradDirect"), 0L)
    expect_equal(unname(.g1$gradient), unname(.g0$gradient), tolerance = 1e-4)
  })
})
