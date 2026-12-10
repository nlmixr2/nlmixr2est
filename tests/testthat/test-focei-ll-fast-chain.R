nmTest({
  # The outer model of an ll() endpoint carries the arguments u of its log-density (and the partials of
  # the log-density in u); `foceiLapChain` forms the order-2 and order-3 derivatives of the log-density
  # by the chain rule.  They must equal the symbolic derivatives of the log-density itself.
  .chainCheck <- function(m, L, ev, vals) {
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(m)))
    .d <- .foceiOuterDirsLL(.ui)
    .am <- .foceiAnalyticAugModelDirs(.ui, .d$dirs, third = TRUE)
    expect_false(is.null(.am$cols$lap))
    expect_length(.am$cols$f2, 0L)
    .oc <- .vaeOuterCols(.am)
    expect_false(is.null(.oc))
    .pars <- as.data.frame(as.list(c(ID = 1, vals)))
    .sol <- as.data.frame(rxode2::rxSolve(
      .am$augMod,
      params = .pars,
      events = ev,
      returnType = "data.frame",
      addDosing = NULL
    ))
    .M <- as.matrix(.sol[, as.character(rxode2::rxModelVars(.am$augMod)$lhs), drop = FALSE])
    .res <- foceiLapChain(.M, .oc$lap, .oc$iiF, .oc$jjF, length(.am$dirs), .oc$i3, .oc$j3, .oc$k3)
    .e <- parse(text = L)[[1]]
    .D <- function(e, v) D(e, v)
    .ev <- function(e) {
      vapply(seq_len(nrow(ev)), function(k) eval(e, c(as.list(vals), as.list(ev[k, , drop = FALSE]))), 0)
    }
    .dirs <- .am$dirs
    # order 1 (the L lines of the model) and 2
    for (.r in seq_along(.oc$iiF)) {
      .a <- .dirs[.oc$iiF[.r] + 1L]
      .b <- .dirs[.oc$jjF[.r] + 1L]
      expect_equal(.res$A[, .oc$iiF[.r] + 1L, .oc$jjF[.r] + 1L], .ev(.D(.D(.e, .a), .b)), tolerance = 1e-12)
    }
    # order 3 over the (eta, eta, direction) block
    .ne <- .am$cols$lap$neta
    for (.r in seq_along(.oc$i3)) {
      .t <- .dirs[c(.oc$i3[.r], .oc$j3[.r], .oc$k3[.r]) + 1L]
      .ref <- .ev(.D(.D(.D(.e, .t[1L]), .t[2L]), .t[3L]))
      .col <- .oc$i3[.r] + .ne * (.oc$j3[.r] + .ne * .oc$k3[.r]) + 1L
      expect_equal(.res$A3[, .col], .ref, tolerance = 1e-12)
    }
    expect_gt(length(.oc$i3), 0L)
  }
  .ev <- data.frame(ID = 1, TIME = 1:5, EVID = 0, x = c(0.2, 0.7, 1.1, 1.9, 2.4), DV = c(0, 2, 1, 4, 3))
  test_that("chain rule equals the symbolic derivatives: Poisson", {
    skip_on_cran()
    .m <- function() {
      ini({ tint <- 1.2; tslp <- 0.5; eta.int ~ 0.4; eta.slp ~ 0.2 })
      model({ lam <- exp(tint + eta.int + (tslp + eta.slp) * x); cp ~ pois(lam) })
    }
    .chainCheck(
      .m,
      "DV * log(exp(THETA_1_ + ETA_1_ + (THETA_2_ + ETA_2_) * x)) - exp(THETA_1_ + ETA_1_ + (THETA_2_ + ETA_2_) * x) - lgamma(DV + 1)",
      .ev,
      c(THETA_1_ = 1.2, THETA_2_ = 0.5, ETA_1_ = 0.13, ETA_2_ = -0.07)
    )
  })
  test_that("chain rule equals the symbolic derivatives: free ll() with a scale parameter", {
    skip_on_cran()
    .m <- function() {
      ini({ tint <- 1.2; tslp <- 0.5; eta.int ~ 0.4; eta.slp ~ 0.2; add.sd <- 0.7 })
      model({
        mu <- tint + eta.int + (tslp + eta.slp) * x
        ll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - mu) / add.sd)^2
      })
    }
    .chainCheck(
      .m,
      "-0.5 * log(2 * pi) - log(THETA_3_) - 0.5 * ((DV - (THETA_1_ + ETA_1_ + (THETA_2_ + ETA_2_) * x)) / THETA_3_)^2",
      .ev,
      c(THETA_1_ = 1.2, THETA_2_ = 0.5, THETA_3_ = 0.7, ETA_1_ = 0.13, ETA_2_ = -0.07)
    )
  })
  test_that("chain rule equals the symbolic derivatives: Bernoulli", {
    skip_on_cran()
    .m <- function() {
      ini({ tint <- -0.3; tslp <- 0.5; eta.int ~ 0.4; eta.slp ~ 0.2 })
      model({
        p <- 1 / (1 + exp(-(tint + eta.int + (tslp + eta.slp) * x)))
        ll(y) ~ DV * log(p) + (1 - DV) * log(1 - p)
      })
    }
    .e2 <- .ev
    .e2$DV <- c(0, 1, 1, 0, 1)
    .p <- "(1 / (1 + exp(-(THETA_1_ + ETA_1_ + (THETA_2_ + ETA_2_) * x))))"
    .chainCheck(
      .m,
      paste0("DV * log(", .p, ") + (1 - DV) * log(1 - ", .p, ")"),
      .e2,
      c(THETA_1_ = -0.3, THETA_2_ = 0.5, ETA_1_ = 0.13, ETA_2_ = -0.07)
    )
  })
})
