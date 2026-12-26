# adjointGrad = TRUE on a linCmt() model with an eta in the residual variance besides the prediction (#2520): the
# costate sweep follows the prediction, and dR/deta, d2R/df deta, d2R/deta2 and d2R/dsigma deta come from the model.
.dat <- function(oral, n = 8L) {
  .t <- c(0.5, 1, 2, 4, 6, 9, 12, 24)
  .e <- matrix(rxode2::rxWithSeed(7, rxode2::rxnorm(n = n * length(.t))), n)
  do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .dv <- 5 * exp(-0.15 * .t) * exp(0.15 * (1 + i %% 3) * .e[i, ]) + 0.1
      data.frame(
        ID = i,
        TIME = c(0, .t),
        DV = c(NA, .dv),
        AMT = c(100, rep(0, length(.t))),
        EVID = c(1, rep(0, length(.t))),
        CMT = c(1, rep(if (oral) 2 else 1, length(.t)))
      )
    })
  )
}

# the gradient at a point next to the initial estimates; `fd` adds central differences of the objective there
.gr <- function(f, dat, adj, est = "focei", fd = FALSE, ...) {
  .res <- new.env()
  .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    .x <- par + 0.01 * rep_len(c(1, -1), length(par))
    fn(.x)
    .res$g <- gr(.x)
    if (fd) {
      .res$fd <- vapply(
        seq_along(.x),
        function(.i) {
          .h <- replace(numeric(length(.x)), .i, 1e-3)
          (8 * (fn(.x + .h) - fn(.x - .h)) - (fn(.x + 2 * .h) - fn(.x - 2 * .h))) / 12e-3
        },
        numeric(1)
      )
    }
    list(x = par, convergence = 0L, message = "hook")
  }
  .msg <- character(0)
  .fit <- withCallingHandlers(
    suppressWarnings(nlmixr2(
      f,
      dat,
      est,
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        adjointGrad = adj,
        etaPolish = "none",
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L),
        outerOpt = .hook,
        ...
      )
    )),
    message = function(c) {
      .msg <<- c(.msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    }
  )
  list(g = .res$g, fd = .res$fd, env = .fit$env, msg = .msg)
}

.lcSkip <- function() {
  .r <- attr(.foceiLinCmtAdjOk(), "reason")
  if (is.null(.r)) "linCmt() costate sweep" else .r
}

# the sweep ran, was not declined, and its gradient is the forward one
.expectServed <- function(f, dat, label, est = "focei", tol = 1e-8, ...) {
  .a <- .gr(f, dat, TRUE, est, ...)
  .f <- .gr(f, dat, FALSE, est, ...)
  expect_gt(.a$env$nAdjSeeded, 0L, label = label)
  expect_false(any(grepl("declin|does not apply|refused", .a$msg)), label = label)
  expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), tol, label = label)
  invisible(.a)
}

.rEtaMods <- list(
  add = function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tsd <- -0.4; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.sd ~ 0.2 })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); sd <- exp(tsd + eta.sd)
      cp <- linCmt(); cp ~ add(sd)
    })
  },
  prop = function() {
    ini({ tcl <- 1; tv <- 3.45; tsd <- -1.5; eta.cl ~ 0.3; eta.v ~ 0.1; eta.sd ~ 0.2 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); sd <- exp(tsd + eta.sd)
      cp <- linCmt(); cp ~ prop(sd)
    })
  },
  # combined1: (add + f prop)^2 has a mixed derivative in the sigma and the eta
  combined1 = function() {
    ini({ tcl <- 1; tv <- 3.45; tsd <- -1.5; add.sd <- 0.5; eta.cl ~ 0.3; eta.v ~ 0.1; eta.sd ~ 0.2 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); sd <- exp(tsd + eta.sd)
      cp <- linCmt(); cp ~ add(add.sd) + prop(sd) + combined1()
    })
  },
  # two etas of R, correlated, on two compartments
  two = function() {
    ini({
      tcl <- 1; tv <- 3.45; tq <- 0.5; tvp <- 3.9; tsd <- -1.5; tad <- -0.7
      eta.cl ~ 0.3; eta.v ~ 0.1; eta.q ~ 0.15; eta.vp ~ 0.2
      eta.sd + eta.ad ~ c(0.2, 0.05, 0.15)
    })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); q <- exp(tq + eta.q); vp <- exp(tvp + eta.vp)
      sd <- exp(tsd + eta.sd); ad <- exp(tad + eta.ad)
      cp <- linCmt(); cp ~ add(ad) + prop(sd)
    })
  },
  # an eta of R correlated with one of the prediction: its FOCE mode is not 0
  corr = function() {
    ini({ tcl <- 1; tv <- 3.45; tsd <- -0.4; eta.v ~ 0.1; eta.cl + eta.sd ~ c(0.3, 0.1, 0.2) })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); sd <- exp(tsd + eta.sd)
      cp <- linCmt(); cp ~ add(sd)
    })
  },
  # an eta that moves both a linCmt() parameter and the variance
  shared = function() {
    ini({ tcl <- 1; tv <- 3.45; tsd <- -2; eta.cl ~ 0.3; eta.v ~ 0.1; eta.sd ~ 0.2 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      sd <- exp(tsd + eta.sd) * (1 + 0.2 * cl)
      cp <- linCmt(); cp ~ prop(sd)
    })
  }
)

test_that("FOCEI: an eta in the residual error of a linCmt() model stays on the adjoint gradient", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  for (.n in names(.rEtaMods)) {
    .expectServed(.rEtaMods[[.n]], .dat(.n == "add"), .n)
  }
})

test_that("the gradient with an eta in the residual error agrees with central differences", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  # (sigdig: the differences need a tight inner mode)
  for (.n in c("prop", "shared")) {
    .a <- .gr(.rEtaMods[[.n]], .dat(FALSE), TRUE, fd = TRUE, sigdig = 8)
    expect_gt(.a$env$nAdjSeeded, 0L, label = .n)
    expect_lt(max(abs(.a$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = .n)
  }
})

# the error rows of iniDf do not show that these variances move: R has to come from the eta = 0 solve
test_that("FOCE with a frozen variance that reads an eta agrees with central differences", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  for (.n in c("combined1", "corr")) {
    .a <- .gr(.rEtaMods[[.n]], .dat(FALSE), TRUE, "foce", fd = TRUE, foce = "nonmem", sigdig = 8)
    .f <- .gr(.rEtaMods[[.n]], .dat(FALSE), FALSE, "foce", foce = "nonmem", sigdig = 8)
    expect_gt(.a$env$nAdjSeeded, 0L, label = .n)
    expect_lt(max(abs(.a$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = .n)
    expect_lt(max(abs(.f$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = paste(.n, "forward"))
  }
})

test_that("whether a residual parameter is computed in the model", {
  expect_true(.foceiSdComputed(rxode2::assertRxUi(.rEtaMods$combined1)))
  expect_true(.foceiSdComputed(rxode2::assertRxUi(.rEtaMods$corr)))
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.5; prop.sd <- 0.2 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv); cp <- linCmt(); cp ~ add(add.sd) + prop(prop.sd) })
  }
  expect_false(.foceiSdComputed(rxode2::assertRxUi(.m)))
})

test_that("FOCE, frozen and live variance: an eta in the residual error stays on the adjoint gradient", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  for (.foce in c("nonmem", "foce+")) {
    for (.n in c("add", "corr", "prop", "combined1", "shared")) {
      .expectServed(.rEtaMods[[.n]], .dat(.n == "add"), paste(.n, .foce), "foce", foce = .foce)
    }
  }
})

test_that("censored observations with an eta in the residual error", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .d <- .dat(FALSE)
  .d$CENS <- as.integer(.d$EVID == 0 & .d$DV < 0.6)
  .d$DV[.d$CENS == 1L] <- 0.6
  expect_gt(sum(.d$CENS), 0L)
  .expectServed(.rEtaMods$combined1, .d, "M3")
})

test_that("the outer model's columns of R's own etas match finite differences", {
  skip_on_cran()
  skip_if_not(.foceiLinCmtHasSecondOrder())
  .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.rEtaMods$combined1))
  .eta <- paste0("ETA_", 1:3, "_")
  .am <- .foceiAnalyticAugModelDirs(.ui, .eta, order = 1L, lcSlots = TRUE)
  .lc <- .am$cols$lc
  expect_identical(as.integer(.lc$rEta), 3L)
  .thr <- .ui$iniDf[!is.na(.ui$iniDf$ntheta), ]
  .th <- stats::setNames(.thr$est, paste0("THETA_", .thr$ntheta, "_"))
  .sig <- paste0("THETA_", .thr$ntheta[.thr$name == "add.sd"], "_")
  .et <- rxode2::et(amt = 100, cmt = "central") |> rxode2::et(c(0.5, 1, 2, 4, 8, 16))
  .sol <- function(p = character(0), h = 0) {
    .p <- c(.th, stats::setNames(c(0.05, 0.12, 0.19), .eta))
    .p[p] <- .p[p] + h
    as.data.frame(rxode2::rxSolve(.am$augMod, .p, .et, returnType = "data.frame"))
  }
  .d <- function(col, p) (.sol(p, 1e-5)[[col]] - .sol(p, -1e-5)[[col]]) / 2e-5
  .s <- .sol()
  # (eta.sd moves R alone, so its total derivative is the one at a fixed prediction)
  expect_equal(.s[[.lc$re]], .d("rx_rvarf_", .eta[3]), tolerance = 1e-6)
  expect_equal(.s[[.lc$rfe]], .d(.lc$rf, .eta[3]), tolerance = 1e-6)
  expect_equal(.s[[.lc$ree]], .d(.lc$re, .eta[3]), tolerance = 1e-6)
  expect_equal(.s[[.lc$res]], .d(.lc$re, .sig), tolerance = 1e-6)
  expect_true(any(.s[[.lc$res]] != 0))
})

test_that("a residual variance that reads a linCmt() amount declines with its own reason", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; tsd <- -1.5; eta.cl ~ 0.3; eta.v ~ 0.1; eta.sd ~ 0.2 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      cp <- linCmt()
      sd <- exp(tsd + eta.sd) * (1 + 0.01 * central)
      cp ~ add(sd)
    })
  }
  .ok <- .foceiLinCmtAdjOk(rxode2::rxode2(.m))
  expect_false(isTRUE(.ok))
  expect_match(attr(.ok, "reason"), "residual variance that reads a linCmt() amount", fixed = TRUE)
})
