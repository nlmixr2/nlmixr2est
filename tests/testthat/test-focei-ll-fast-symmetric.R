nmTest({
  # The outer model of an ll() endpoint integrates each distinct state sensitivity once: x, x_a for the
  # directions that move a state, x_ab for (eta, any direction), x_abc for (eta, eta, any direction), each
  # unordered index once.  A residual-error parameter moves no state and has none.
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }
  test_that("the ll() outer model has one state per distinct needed sensitivity", {
    skip_on_cran()
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(.m)))
    .d <- .foceiOuterDirsLL(.ui)
    .am <- .foceiAnalyticAugModelDirs(.ui, .d$dirs, third = TRUE)
    expect_false(is.null(.am))
    .st <- rxode2::rxState(.am$augMod)
    # directions: 2 etas, tka (no eta), add.sd (moves no state): 2 states x (1 + 3 + 5 + 7)
    expect_length(.st, 32L)
    # no state for a residual-error direction and none for a (theta, theta) pair
    expect_false(any(grepl(paste0("THETA_", .ui$iniDf$ntheta[.ui$iniDf$name == "add.sd"], "_"), .st)))
    expect_false(any(grepl("THETA_1__BY_THETA_1_", .st, fixed = TRUE)))
    # each unordered index once
    .sorted <- vapply(
      strsplit(sub("^rx__sens_[a-z]+_BY_", "", sub("__$", "", .st[grepl("^rx__sens_", .st)])), "_BY_"),
      function(.x) paste(sort(.x), collapse = ","),
      ""
    )
    .key <- paste(sub("^rx__sens_([a-z]+)_BY_.*$", "\\1", .st[grepl("^rx__sens_", .st)]), .sorted)
    expect_false(anyDuplicated(.key) > 0L)
  })
  test_that("the symmetric outer model gives the same gradient as the central difference", {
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
