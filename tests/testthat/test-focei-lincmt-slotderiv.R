# The forward outer model of a linCmt() model emits the kernel slot values, their first and second eta
# derivatives (dslot, d2slot) and the A-level first-order lane value g for rxode2's costate sweep
# (.foceiLinCmtSlotLines()); every column is checked against central finite differences of the model itself.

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
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      q <- exp(tq + eta.q)
      vp <- exp(tvp + eta.vp)
      cp <- linCmt()
      cp ~ add(add.sd)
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
  .nU <- length(.lc$used)
  .worst <- c(d = 0, d2 = 0, g = 0)
  for (.l in seq_len(.nU)) {
    for (.i in seq_len(.neta)) {
      .an <- .s0[[.lc$d[(.l - 1L) * .neta + .i]]]
      .num <- (.fd[[.i]]$p[[.lc$slot[.l]]] - .fd[[.i]]$m[[.lc$slot[.l]]]) / (2 * .h)
      .worst["d"] <- max(.worst["d"], .rel(.an, .num))
    }
    .pr <- 0L
    for (.j in seq_len(.neta)) {
      for (.i in seq_len(.j)) {
        .pr <- .pr + 1L
        .col <- (.l - 1L) * (.neta * (.neta + 1L) / 2L) + .pr
        .an <- .s0[[.lc$d2[.col]]]
        .dcol <- .lc$d[(.l - 1L) * .neta + .i]
        .num <- (.fd[[.j]]$p[[.dcol]] - .fd[[.j]]$m[[.dcol]]) / (2 * .h)
        .worst["d2"] <- max(.worst["d2"], .rel(.an, .num))
      }
    }
  }
  # g (A level): d(v1 C)/d eta_i = sum_k g_k dslot_k/deta_i, v1 C from the plain prediction
  for (.i in seq_len(.neta)) {
    .gd <- Reduce(
      `+`,
      lapply(seq_len(.nU), function(.l) {
        .s0[[.lc$g[.l]]] * .s0[[.lc$d[(.l - 1L) * .neta + .i]]]
      })
    )
    .A <- function(sol) sol[[.lc$slot[match(2L, .lc$used)]]] * sol$rx_predf_
    .num <- (.A(.fd[[.i]]$p) - .A(.fd[[.i]]$m)) / (2 * .h)
    .worst["g"] <- max(.worst["g"], .rel(.gd, .num))
  }
  # the plain model is unchanged by the extra columns
  .am0 <- .foceiAnalyticAugModelDirs(.ui, .dirs, order = 1L)
  .p0 <- .lcSlotSolve(.am0, .ui, .eta0, oral)
  .nm <- c("rx_predf_", paste0("rx_f1_ETA_", seq_len(.neta), "_"), "rx_rvarf_")
  list(
    worst = .worst,
    same = identical(.p0[.nm], .s0[.nm]),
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
    expect_lt(.r$worst[["g"]], 1e-6)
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
