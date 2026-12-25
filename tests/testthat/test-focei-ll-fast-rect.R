nmTest({
  # A modeled f()/alag()/rate()/dur(), mtime() or linCmt() keeps the ordered sensitivity layout (rxode2's dose
  # jumps address it), but the ll() outer model integrates only (direction, eta) and (direction, eta, eta) (#1905).
  .m <- function(extra = "f(depot) <- exp(tf)", etaF = FALSE, linCmt = FALSE) {
    .ini <- quote(ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- -1
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    }))
    if (etaF) {
      .ini[[2]] <- as.call(c(as.list(.ini[[2]]), list(quote(eta.f ~ 0.05))))
    }
    .ode <- if (linCmt) {
      "cpl <- linCmt()\nd/dt(center) <- 0.5 * (cpl - center) * v"
    } else {
      "d/dt(depot) <- -ka * depot\nd/dt(center) <- ka * depot - cl / v * center"
    }
    .body <- str2lang(paste0(
      "model({ka <- exp(tka)\ncl <- exp(tcl + eta.cl)\nv <- exp(tv + eta.v)\n",
      .ode,
      "\n",
      extra,
      "\ncp <- center / v\nll(err) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2})"
    ))
    .f <- function() {}
    body(.f) <- as.call(list(quote(`{`), .ini, .body))
    .f
  }
  .dat <- function(rate = 0) {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID != 0] <- 1L
    if (rate != 0) {
      .d$RATE <- ifelse(.d$EVID != 0, rate, 0)
    }
    .d
  }
  .sensSets <- function(st) {
    .s <- st[grepl("^rx__sens_", st)]
    strsplit(sub("^rx__sens_[^_]+_BY_", "", sub("__$", "", .s)), "_BY_")
  }

  .layout <- function(m) {
    .ui <- suppressWarnings(rxode2::rxUiDecompress(rxode2::rxode2(m)))
    .am <- .foceiAnalyticAugModelDirs(.ui, .foceiOuterDirsLL(.ui)$dirs, third = TRUE)
    expect_false(is.null(.am))
    .sets <- .sensSets(rxode2::rxState(.am$augMod))
    .hi <- Filter(function(.x) length(.x) > 1L, .sets)
    expect_gt(length(.hi), 0L)
    # every higher-order index after the first is an eta
    expect_true(all(vapply(.hi, function(.x) all(startsWith(.x[-1L], "ETA_")), logical(1))))
    # third-order states are there (a theta-only f() or mtime() has zero 3rd-order jumps)
    expect_true(any(lengths(.sets) == 3L))
    # ordered, not symmetric: both orders of an eta pair are states
    .keys <- vapply(.hi, paste, "", collapse = ",")
    expect_true(all(c("ETA_1_,ETA_2_", "ETA_2_,ETA_1_") %in% .keys))
  }
  test_that("a modeled f() integrates no (theta, theta) pair and no (eta, theta) order", {
    skip_on_cran()
    .layout(.m())
  })
  test_that("an mtime() model takes the same ordered layout", {
    skip_on_cran()
    # layout only: the gradient of an mtime() parameter is #2290
    .layout(.m("mtime(t1) <- exp(tf)\nsw <- 1 + 0.1 * (t >= t1)\nd/dt(eff) <- sw - eff"))
  })

  .cases <- list(
    `f()` = list(m = .m(), rate = 0),
    `f() with an eta` = list(m = .m("f(depot) <- exp(tf + eta.f)", etaF = TRUE), rate = 0),
    `alag()` = list(m = .m("alag(depot) <- exp(tf)"), rate = 0),
    `dur()` = list(m = .m("dur(depot) <- exp(tf)"), rate = -2),
    `rate()` = list(m = .m("rate(depot) <- 100 * exp(tf)"), rate = -1),
    `linCmt() with an ODE` = list(m = .m("f(depot) <- exp(tf)", linCmt = TRUE), rate = 0)
  )
  for (.n in names(.cases)) {
    test_that(paste("the ordered layout gives the central-difference gradient:", .n), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .th0 <- rxode2::rxCores()
      on.exit(rxode2::setRxThreads(.th0), add = TRUE)
      rxode2::setRxThreads(1L)
      .c <- .cases[[.n]]
      .fit <- suppressMessages(suppressWarnings(nlmixr2(
        .c$m,
        .dat(.c$rate),
        "laplace",
        laplaceControl(
          print = 0L,
          covMethod = "",
          fast = TRUE,
          sigdig = 10L,
          maxOuterIterations = 0L,
          calcTables = FALSE,
          rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11, atolSens = 1e-11, rtolSens = 1e-11)
        )
      )))
      .st <- rxode2::rxState(.fit$env$foceiModel$outer)
      .hi <- Filter(function(.x) length(.x) > 1L, .sensSets(.st))
      expect_gt(length(.hi), 0L)
      expect_true(all(vapply(.hi, function(.x) all(startsWith(.x[-1L], "ETA_")), logical(1))))
      .th <- .fit$theta
      .og <- nlmixr2ObjGrad(.fit, theta = .th)
      expect_gt(attr(.og, "nAnalyticGradDirect"), 0L)
      .obj <- function(t) nlmixr2ObjGrad(.fit, theta = t)$objective
      .fd <- vapply(
        names(.th),
        function(n) {
          .d <- function(h) {
            .tp <- .th
            .tm <- .th
            .tp[n] <- .th[[n]] + h
            .tm[n] <- .th[[n]] - h
            (.obj(.tp) - .obj(.tm)) / (2 * h)
          }
          .h <- 1e-3 * max(abs(.th[[n]]), 0.1)
          (4 * .d(.h / 2) - .d(.h)) / 3
        },
        numeric(1)
      )
      for (.p in names(.th)) {
        expect_equal(.og$gradient[[.p]], .fd[[.p]], tolerance = 1e-6, label = .p)
      }
    })
  }
})
