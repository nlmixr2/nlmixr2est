# The forward outer model of a linCmt() model emits the kernel slot values, their first and second eta
# derivatives (dslot, d2slot) and dR/df for the costate sweep of rxode2lincmt (.foceiLinCmtSlotLines()); every column
# is checked against central finite differences of the model itself.  Its own first-order columns are 0.

.lcSlotModels <- list(
  oral1 = function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  },
  iv1 = function() {
    ini({
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  },
  oral2 = function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tq <- 0.5
      tvp <- 3.9
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.q ~ 0.15
      eta.vp ~ 0.2
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      q <- exp(tq + eta.q)
      vp <- exp(tvp + eta.vp)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  },
  iv2 = function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tq <- 0.5
      tvp <- 3.9
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.q ~ 0.2
      eta.vp ~ 0.2
      prop.sd <- 0.2
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      q <- exp(tq + eta.q)
      vp <- exp(tvp + eta.vp)
      cp <- linCmt()
      cp ~ prop(prop.sd) + add(add.sd)
    })
  }
)

# solve the outer model at theta (the initial estimates) and the given eta; one row per observation
.lcSlotSolve <- function(am, ui, eta, oral) {
  .thr <- ui$iniDf[!is.na(ui$iniDf$ntheta), ]
  .thr <- .thr[order(.thr$ntheta), ]
  .p <- c(
    stats::setNames(.thr$est, paste0("THETA_", .thr$ntheta, "_")),
    stats::setNames(eta, paste0("ETA_", seq_along(eta), "_"))
  )
  .et <- rxode2::et(amt = 100, cmt = if (oral) "depot" else "central") |>
    rxode2::et(c(0.5, 1, 2, 4, 8, 16))
  as.data.frame(rxode2::rxSolve(am$augMod, .p, .et, atol = 1e-12, rtol = 1e-12, returnType = "data.frame"))
}

.lcSlotCase <- function(name, oral) {
  .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.lcSlotModels[[name]]))
  .neta <- sum(!is.na(.ui$iniDf$neta1) & .ui$iniDf$neta1 == .ui$iniDf$neta2)
  .dirs <- paste0("ETA_", seq_len(.neta), "_")
  .am <- .foceiAnalyticAugModelDirs(.ui, .dirs, order = 1L, lcSlots = TRUE)
  expect_false(is.null(.am))
  .lc <- .am$cols$lc
  .eta0 <- seq(0.05, by = 0.07, length.out = .neta)
  .h <- 1e-5
  .s0 <- .lcSlotSolve(.am, .ui, .eta0, oral)
  .step <- function(i, s) {
    .e <- .eta0
    .e[i] <- .e[i] + s * .h
    .lcSlotSolve(.am, .ui, .e, oral)
  }
  .fd <- lapply(seq_len(.neta), function(i) list(p = .step(i, 1), m = .step(i, -1)))
  .rel <- function(a, b) max(abs(a - b) / pmax(abs(b), 1e-8))
  .worst <- c(d = 0, d2 = 0, rf = 0)
  # every derivative against the one it is the derivative of; what is not a column is 0
  .at <- matrix(.lc$at, nrow = 4L)
  for (.l in seq_along(.lc$used)) {
    .first <- function(i) .lc$d[.at[1L, ] == .l & .at[2L, ] == i & .at[3L, ] == 0L]
    for (.i in seq_len(.neta)) {
      for (.j in c(0L, .i:.neta)) {
        .of <- if (.j == 0L) .lc$slot[.l] else .first(.i)
        .by <- if (.j == 0L) .i else .j
        .num <- if (length(.of)) (.fd[[.by]]$p[[.of]] - .fd[[.by]]$m[[.of]]) / (2 * .h) else 0
        .col <- .lc$d[.at[1L, ] == .l & .at[2L, ] == .i & .at[3L, ] == .j]
        .w <- if (.j == 0L) "d" else "d2"
        .worst[.w] <- max(.worst[.w], .rel(if (length(.col)) .s0[[.col]] else 0, .num))
      }
    }
  }
  # dR/df: R moves with an eta through the prediction only
  for (.i in seq_len(.neta)) {
    .df <- .fd[[.i]]$p$rx_predf_ - .fd[[.i]]$m$rx_predf_
    .dr <- .fd[[.i]]$p$rx_rvarf_ - .fd[[.i]]$m$rx_rvarf_
    .worst["rf"] <- max(.worst["rf"], max(abs(.s0[[.lc$r[1L]]] * .df - .dr)) / (2 * .h))
  }
  # the prediction and R are those of the plain model; the first-order columns, which the sweep replaces, are 0
  .am0 <- .foceiAnalyticAugModelDirs(.ui, .dirs, order = 1L)
  .p0 <- .lcSlotSolve(.am0, .ui, .eta0, oral)
  .nm <- c("rx_predf_", "rx_rvarf_")
  list(
    worst = .worst,
    first = max(abs(as.matrix(.s0[paste0("rx_f1_ETA_", seq_len(.neta), "_")]))),
    maxdiff = max(abs(as.matrix(.p0[.nm]) - as.matrix(.s0[.nm]))),
    plainHasLc = any(grepl("^rx_lc", names(.p0)))
  )
}

for (.nm in c("oral1", "iv1", "oral2", "iv2")) {
  test_that(paste("linCmt() slot derivatives match finite differences:", .nm), {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder())
    .r <- .lcSlotCase(.nm, grepl("^oral", .nm))
    message(.nm, ": ", paste(names(.r$worst), signif(.r$worst, 3), collapse = " "), " maxdiff ", .r$maxdiff)
    expect_lt(.r$worst[["d"]], 1e-6)
    expect_lt(.r$worst[["d2"]], 1e-6)
    expect_lt(.r$worst[["rf"]], 1e-6)
    expect_identical(.r$first, 0)
    expect_lt(.r$maxdiff, 1e-12)
    expect_false(.r$plainHasLc)
  })
}

test_that("a theta that is not mu-referenced declines the linCmt() slot derivatives with a reason", {
  skip_on_cran()
  skip_if_not(.foceiLinCmtHasSecondOrder())
  .mod <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tq <- 0.5
      tvp <- 3.9
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      vp <- exp(tvp)
      q <- exp(tq)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.mod))
  .r <- .foceiLinCmtSlotLines(.ui, .ui$loadPruneSens, c("ETA_1_", "ETA_2_"))
  expect_true(is.character(.r))
  expect_match(.r, "mu-referenced")
  .ok <- .foceiLinCmtAdjOk(.ui)
  if (isTRUE(.foceiLinCmtAdjOk())) {
    expect_false(isTRUE(.ok))
    expect_match(attr(.ok, "reason"), "mu-referenced")
  }
})
