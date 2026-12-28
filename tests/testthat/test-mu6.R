.mu6Ini <- c(
  "tka <- log(1.5)",
  "tcl <- log(2.7)",
  "tv <- log(30)",
  "b <- 0.5",
  "eta.ka ~ 0.1",
  "eta.cl ~ 0.1",
  "eta.v ~ 0.1",
  "add.sd <- 0.7"
)

.mu6Lines <- function(cl, v = "v <- exp(tv + eta.v)") {
  c("ka <- exp(tka + eta.ka)", cl, v, "linCmt() ~ add(add.sd)")
}

test_that("mu6: power-law covariates outside exp() are mu-referenced", {
  skip_on_cran()
  .ok <- list(
    c("cl <- exp(tcl + eta.cl) * (WT/70)^b", "b * log(WT/70)"),
    c("cl <- (WT/70)^b * exp(tcl + eta.cl)", "b * log(WT/70)"),
    c("cl <- exp(tcl + eta.cl) * WT^b", "b * log(WT)"),
    c("cl <- exp(tcl + eta.cl) * ((WT/70)^b)", "b * log(WT/70)"),
    c("cl <- exp(tcl + eta.cl) * (WT/70)**b", "b * log(WT/70)"),
    # divided: log(1/base), since a negative coefficient is not mu-referenced
    c("cl <- exp(tcl + eta.cl) / (WT/70)^b", "b * log(1/(WT/70))"),
    # split exp() factors are merged
    c("cl <- exp(tcl) * exp(eta.cl) * (WT/70)^b", "b * log(WT/70)"),
    # other factors stay outside
    c("cl <- 2 * exp(tcl + eta.cl) * (WT/70)^b / 3", "b * log(WT/70)"),
    c("cl <- exp(tcl + eta.cl) * (WT/70)^0.75 * (AGE/40)^b", "b * log(AGE/40)"),
    c("cl <- exp(tcl + eta.cl) * (WT/70)^b * (1 + 0.1*(AGE-40))", "b * log(WT/70)"),
    # time-varying covariate
    c("cl <- exp(tcl + eta.cl) * (WTTV/70)^b", "b * log(WTTV/70)"),
    # a base computed in the model, read as symengine loads it
    c("wtr <- WT/70\ncl <- exp(tcl + eta.cl) * wtr^b", "b * log(WT/70)")
  )
  for (.c in .ok) {
    .r <- .muRwRun(.muRwModel(.mu6Lines(.c[1]), .mu6Ini))
    expect_identical(.r$mu[["tcl"]], "eta.cl", label = .c[1])
    expect_true("b" %in% .r$cov, label = .c[1])
    expect_true(paste0(.muLabel(6), " item: ", .c[2]) %in% .r$notes, label = .c[1])
    expect_true(.r$restored, label = .c[1])
    expect_false(any(grepl("\\^b", .r$lines)), label = .c[1])
  }
  # two exponents on one line
  .r <- .muRwRun(.muRwModel(
    .mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b * (AGE/40)^c"),
    c(.mu6Ini, "c <- 0.2")
  ))
  expect_true(all(c("b", "c") %in% .r$cov))
  expect_true(.r$restored)
  # the data column holds log(base)
  .r <- .muRwRun(.muRwModel(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), .mu6Ini))
  .col <- grep("^nlmixrMuDerCov", names(.r$data), value = TRUE)
  expect_length(.col, 1L)
  expect_equal(.r$data[[.col]], log(.r$data$WT / 70))
})

test_that("mu6: forms that are not exact or not mu-referenced are left alone", {
  skip_on_cran()
  .same <- function(lines, ini = .mu6Ini, ...) {
    .r <- .muRwRun(.muRwModel(lines, ini), ...)
    expect_false(any(grepl(.muLabel(6), .r$notes, fixed = TRUE)), label = lines[2])
    expect_true(.r$restored, label = lines[2])
    .r
  }
  # the exponent is shared by two parameters
  .same(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b", "v <- exp(tv + eta.v) * (WT/70)^b"))
  # a fixed exponent is not estimated
  .same(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), sub("b <- 0.5", "b <- fix(0.5)", .mu6Ini))
  # no eta on the parameter
  .same(
    c("ka <- exp(tka + eta.ka)", "cl <- exp(tcl) * (WT/70)^b", "v <- exp(tv + eta.v)", "linCmt() ~ add(add.sd)"),
    setdiff(.mu6Ini, "eta.cl ~ 0.1")
  )
  # a base that is not positive
  .d0 <- .muRwData()
  .d0$WT[.d0$ID == 1] <- 0
  .same(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), data = .d0)
  # a non-mu method, muRefCovAlg = FALSE and fast = TRUE
  .same(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), est = "focei", control = foceiControl(print = 0))
  .same(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), control = saemControl(print = 0, muRefCovAlg = FALSE))
  .same(
    .mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"),
    est = "mfocei",
    control = mfoceiControl(print = 0, fast = TRUE)
  )
})

test_that("mu6: a power-law covariate fits mu-referenced and reports the user's model", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .mod <- .muRwModel(.mu6Lines("cl <- exp(tcl + eta.cl) * (WT/70)^b"), .mu6Ini)
  .fit <- suppressMessages(suppressWarnings(
    nlmixr2(.mod, .d, "mfocei", mfoceiControl(print = 0, covMethod = ""))
  ))
  # the same model written mu-referenced by hand
  .ref <- suppressMessages(suppressWarnings(nlmixr2(
    .muRwModel(.mu6Lines("cl <- exp(tcl + eta.cl + b * log(WT/70))"), .mu6Ini),
    .d,
    "mfocei",
    mfoceiControl(print = 0, covMethod = "")
  )))
  expect_identical(.fit$ui$lstExpr[[2]], rxode2::rxode2(.mod)$lstExpr[[2]])
  expect_false(any(grepl("nlmixrMuDerCov", names(.fit))))
  expect_true(any(grepl(paste0(.muLabel(6), " item: b * log(WT/70)"), .fit$runInfo, fixed = TRUE)))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit), fixef(.ref), tolerance = 1e-6)
})
