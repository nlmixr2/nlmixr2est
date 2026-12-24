nmTest({
  # The analytic (fast = TRUE) outer gradient of a 1-cmt linCmt() model with a fixed lag,
  # and with a fixed lag and steady-state doses, against central differences of the
  # objective.  Needs rxode2lincmt second-order reads that follow a modeled lag.
  .lagFit <- function(ss, estLag = FALSE, etaLag = FALSE, route = "oral", ncmt = 1L) {
    .dep <- if (route == "iv") "central" else "depot"
    .oral <- route != "iv"
    .txt <- paste0(
      "function() {
      ini({
        tcl <- 0.5; tv <- 2; ",
      if (.oral) "tka <- 0; " else "",
      "tlag <- fix(-1); add.sd <- 0.2",
      if (ncmt == 2L) "; tq <- 0.2; tvp <- 2.5" else "",
      "
        eta.cl ~ 0.1; eta.v ~ 0.1",
      if (etaLag) "; eta.lag ~ 0.05" else "",
      "
      })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)",
      if (.oral) "; ka <- exp(tka)" else "",
      if (ncmt == 2L) "; q <- exp(tq); vp <- exp(tvp)" else "",
      "
        alag(",
      .dep,
      ") <- exp(tlag",
      if (etaLag) " + eta.lag" else "",
      ")
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }"
    )
    .mod <- eval(parse(text = .txt))
    # the data are simulated with the fixed lag; the fit may estimate it
    .fitMod <- if (estLag) rxode2::ini(.mod, tlag = unfix) else .mod
    .ev <- rxode2::et(amt = 100, cmt = .dep, ii = if (ss) 24 else 0, ss = if (ss) 1L else 0L)
    # mixed route: an unlagged IV bolus / infusion into central in the same subject
    if (route == "bolus") {
      .ev <- .ev |> rxode2::et(amt = 60, cmt = "central", time = 0.5)
    } else if (route == "inf") {
      .ev <- .ev |> rxode2::et(amt = 60, rate = 30, cmt = "central", time = 0.5)
    }
    .ev <- .ev |>
      rxode2::et(c(1, 2, 4, 6, 9, 12, 18, 23)) |>
      rxode2::et(id = 1:20)
    .sim <- rxode2::rxWithSeed(11, as.data.frame(rxode2::rxSolve(.mod, .ev, addDosing = TRUE)))
    .d <- data.frame(
      ID = .sim$id,
      time = .sim$time,
      amt = ifelse(is.na(.sim$amt), 0, .sim$amt),
      evid = .sim$evid,
      cmt = ifelse(.sim$evid == 1, ifelse(.sim$amt == 100, .dep, "central"), "central"),
      rate = ifelse(.sim$evid == 1 & .sim$amt == 60 & route == "inf", 30, 0),
      ii = ifelse(.sim$evid == 1 & .sim$amt == 100 & ss, 24, 0),
      ss = ifelse(.sim$evid == 1 & .sim$amt == 100 & ss, 1L, 0L),
      DV = ifelse(.sim$evid == 1, NA_real_, .sim$sim)
    )
    suppressWarnings(suppressMessages(nlmixr2(
      .fitMod,
      .d,
      est = "focei",
      control = foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        etaPolish = "none",
        outerOpt = "nlminb",
        maxOuterIterations = 3L,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(method = "dop853", atol = 1e-12, rtol = 1e-12, cores = 1L)
      )
    )))
  }

  .cd <- function(fit, th, om) {
    .obj <- function(t, o) nlmixr2ObjGrad(fit, theta = t, omega = o)$objective
    .g <- vapply(
      names(th),
      function(.n) {
        .h <- 1e-4 * max(1, abs(th[[.n]]))
        .a <- th
        .b <- th
        .a[[.n]] <- .a[[.n]] + .h
        .b[[.n]] <- .b[[.n]] - .h
        (.obj(.a, om) - .obj(.b, om)) / (2 * .h)
      },
      numeric(1)
    )
    .go <- vapply(
      seq_len(nrow(om)),
      function(.i) {
        .h <- 1e-4 * om[.i, .i]
        .a <- om
        .b <- om
        .a[.i, .i] <- .a[.i, .i] + .h
        .b[.i, .i] <- .b[.i, .i] - .h
        (.obj(th, .a) - .obj(th, .b)) / (2 * .h)
      },
      numeric(1)
    )
    list(theta = .g, omega = .go)
  }

  for (.ss in c(FALSE, TRUE)) {
    test_that(
      paste0(
        "linCmt() with a fixed lag",
        if (.ss) " and ss doses" else "",
        ": analytic gradient matches central differences"
      ),
      {
        skip_on_cran()
        skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
        # an older rxode2lincmt answers these reads with NA and the gradient is finite differences
        skip_if_not(utils::packageVersion("rxode2lincmt") >= "0.1.1.9003", "rxode2lincmt without the lag reads")
        .f <- .lagFit(.ss)
        .th <- .f$theta
        .om <- .f$omega
        .r <- nlmixr2ObjGrad(.f, theta = .th, omega = .om, scale = "untransformed")
        .fd <- .cd(.f, .th, .om)
        .thn <- setdiff(names(.th), "tlag")
        expect_equal(unname(.r$gradient[.thn]), unname(.fd$theta[.thn]), tolerance = 1e-4)
        .on <- paste0("eta.", c("cl", "v"))
        expect_equal(unname(.r$gradient[.on]), unname(.fd$omega), tolerance = 1e-4)
      }
    )
  }

  for (.ss in c(FALSE, TRUE)) {
    test_that(
      paste0(
        "linCmt() with an estimated lag",
        if (.ss) " and ss doses" else "",
        ": analytic gradient (tlag column and omegas) matches central differences"
      ),
      {
        skip_on_cran()
        skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
        skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
        .f <- .lagFit(.ss, estLag = TRUE)
        expect_true(isTRUE(.f$control$fast))
        .th <- .f$theta
        .om <- .f$omega
        .r <- nlmixr2ObjGrad(.f, theta = .th, omega = .om, scale = "untransformed")
        .fd <- .cd(.f, .th, .om)
        expect_false(isTRUE(all.equal(unname(.r$gradient[["tlag"]]), 0)))
        .rel <- function(a, b) abs(a - b) / pmax(abs(b), 1)
        expect_lt(max(.rel(unname(.r$gradient[names(.th)]), unname(.fd$theta))), 1e-4)
        .on <- paste0("eta.", c("cl", "v"))
        expect_lt(max(.rel(unname(.r$gradient[.on]), unname(.fd$omega))), 1e-4)
      }
    )
  }

  for (.ss in c(FALSE, TRUE)) {
    test_that(
      paste0(
        "linCmt() with an estimated lag driven by an eta",
        if (.ss) " and ss doses" else "",
        ": analytic gradient (tlag column and omegas) matches central differences"
      ),
      {
        skip_on_cran()
        skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
        skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
        .f <- .lagFit(.ss, estLag = TRUE, etaLag = TRUE)
        expect_true(isTRUE(.f$control$fast))
        .th <- .f$theta
        .om <- .f$omega
        .r <- nlmixr2ObjGrad(.f, theta = .th, omega = .om, scale = "untransformed")
        .fd <- .cd(.f, .th, .om)
        expect_false(isTRUE(all.equal(unname(.r$gradient[["tlag"]]), 0)))
        .rel <- function(a, b) abs(a - b) / pmax(abs(b), 1)
        expect_lt(max(.rel(unname(.r$gradient[names(.th)]), unname(.fd$theta))), 1e-4)
        .on <- paste0("eta.", c("cl", "v", "lag"))
        expect_lt(max(.rel(unname(.r$gradient[.on]), unname(.fd$omega))), 1e-4)
      }
    )
  }

  for (.route in c("bolus", "inf")) {
    for (.ss in c(FALSE, TRUE)) {
      test_that(
        paste0(
          "linCmt() with an estimated lag on the depot and an unlagged IV ",
          .route,
          " into central",
          if (.ss) " and ss depot doses" else "",
          ": analytic gradient (tlag column and omegas) matches central differences"
        ),
        {
          skip_on_cran()
          skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
          skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
          .f <- .lagFit(.ss, estLag = TRUE, etaLag = TRUE, route = .route)
          # not the ODE form's gradient, and not the differences of `fast = FALSE`
          expect_true(.foceiUsesLinCmt(.f$ui) || !.rxFoceiLinCmtDoseDirs())
          expect_true(isTRUE(.f$control$fast))
          .th <- .f$theta
          .om <- .f$omega
          .r <- nlmixr2ObjGrad(.f, theta = .th, omega = .om, scale = "untransformed")
          .fd <- .cd(.f, .th, .om)
          expect_false(isTRUE(all.equal(unname(.r$gradient[["tlag"]]), 0)))
          .rel <- function(a, b) abs(a - b) / pmax(abs(b), 1)
          expect_lt(max(.rel(unname(.r$gradient[names(.th)]), unname(.fd$theta))), 1e-4)
          .on <- paste0("eta.", c("cl", "v", "lag"))
          expect_lt(max(.rel(unname(.r$gradient[.on]), unname(.fd$omega))), 1e-4)
        }
      )
    }
  }

  for (.ncmt in 1:2) {
    for (.route in c("oral", "iv")) {
      if (.ncmt == 1L && .route == "oral") {
        next
      }
      test_that(
        paste0(
          "linCmt() with an estimated lag driven by an eta, ",
          .ncmt,
          "-compartment, ",
          if (.route == "iv") "IV bolus into the lagged central" else "oral",
          ": analytic gradient matches central differences"
        ),
        {
          skip_on_cran()
          skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
          skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
          .f <- .lagFit(FALSE, estLag = TRUE, etaLag = TRUE, route = .route, ncmt = .ncmt)
          expect_true(isTRUE(.f$control$fast))
          .th <- .f$theta
          .om <- .f$omega
          .r <- nlmixr2ObjGrad(.f, theta = .th, omega = .om, scale = "untransformed")
          .fd <- .cd(.f, .th, .om)
          expect_false(isTRUE(all.equal(unname(.r$gradient[["tlag"]]), 0)))
          .rel <- function(a, b) abs(a - b) / pmax(abs(b), 1)
          expect_lt(max(.rel(unname(.r$gradient[names(.th)]), unname(.fd$theta))), 1e-4)
          .on <- paste0("eta.", c("cl", "v", "lag"))
          expect_lt(max(.rel(unname(.r$gradient[.on]), unname(.fd$omega))), 1e-4)
        }
      )
    }
  }

  test_that("linCmt() with an estimated lag: the fast fit reaches the default fit's objective", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .fit <- function(fast) {
      .mod <- rxode2::ini(function() {
        ini({
          tcl <- 0.5
          tv <- 2
          tka <- 0
          tlag <- -1
          add.sd <- 0.2
          eta.cl ~ 0.1
          eta.v ~ 0.1
        })
        model({
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          ka <- exp(tka)
          alag(depot) <- exp(tlag)
          cp <- linCmt()
          cp ~ add(add.sd)
        })
      }, tlag = -0.8)
      .ev <- rxode2::et(amt = 100, cmt = "depot") |>
        rxode2::et(c(1, 2, 4, 6, 9, 12, 18, 23)) |>
        rxode2::et(id = 1:20)
      .sim <- rxode2::rxWithSeed(11, as.data.frame(rxode2::rxSolve(.mod, .ev, addDosing = TRUE)))
      .d <- data.frame(
        ID = .sim$id,
        time = .sim$time,
        amt = ifelse(is.na(.sim$amt), 0, .sim$amt),
        evid = .sim$evid,
        cmt = ifelse(.sim$evid == 1, "depot", "central"),
        DV = ifelse(.sim$evid == 1, NA_real_, .sim$sim)
      )
      suppressWarnings(suppressMessages(nlmixr2(
        .mod,
        .d,
        est = "focei",
        control = foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = fast,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
    }
    .ff <- .fit(TRUE)
    .fd <- .fit(FALSE)
    expect_true(isTRUE(.ff$control$fast))
    expect_lt(.ff$objf, .fd$objf + 0.1)
  })

  test_that("an estimated rate theta on linCmt() is out of the analytic scope, a fixed one is not", {
    .m <- function(lagFix, rate) {
      .l <- if (lagFix) "tlag <- fix(-1)" else "tlag <- -1"
      .r <- if (rate) "rate(depot) <- exp(tlag)" else "alag(depot) <- exp(tlag)"
      rxode2::rxode2(eval(parse(text = sprintf("function() {
        ini({ tcl <- 0.5; tv <- 2; tka <- 0; %s; add.sd <- 0.2; eta.cl ~ 0.1 })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv); ka <- exp(tka); %s; cp <- linCmt(); cp ~ add(add.sd) })
      }", .l, .r))))
    }
    # the estimated lag is analytic once rxode2 carries it as a linCmtB() argument
    expect_equal(is.null(.foceiLinCmtTimingWhy(.m(FALSE, FALSE))), .foceiLinCmtHasLagChain())
    expect_match(.foceiLinCmtTimingWhy(.m(FALSE, TRUE)), 'rate')
    expect_null(.foceiLinCmtTimingWhy(.m(TRUE, FALSE)))
    expect_null(.foceiLinCmtTimingWhy(.m(TRUE, TRUE)))
  })

  # one lag per subject is what the lag argument of linCmtB() stands for
  .covMod <- function(lag, eta = "") {
    eval(parse(
      text = sprintf(
        "function() {
        ini({ tcl <- 0.5; tv <- 2; tka <- 0; tlag <- -1; add.sd <- 0.2; eta.cl ~ 0.1; eta.v ~ 0.1 %s })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); ka <- exp(tka); %s; cp <- linCmt(); cp ~ add(add.sd) })
      }",
        eta,
        lag
      )
    ))
  }
  .lagTv <- "alag(depot) <- exp(tlag) * (WT / 70)"

  .covData <- function(vary, cmt = "depot") {
    .ev <- rxode2::et(amt = 100, cmt = cmt, time = 0) |>
      rxode2::et(amt = 100, cmt = cmt, time = 8) |>
      rxode2::et(c(1, 2, 4, 7, 9, 10, 12, 15, 20)) |>
      rxode2::et(id = 1:12)
    .d <- as.data.frame(.ev)
    .d$WT <- if (vary) ifelse(.d$time < 8, 60, 110) else 60 + 4 * .d$id
    .mod <- .covMod(sub("depot", cmt, .lagTv, fixed = TRUE))
    .s <- rxode2::rxWithSeed(3, rxode2::rxSolve(.mod, .d, addDosing = TRUE, returnType = "data.frame"))
    data.frame(
      ID = .d$id,
      time = .d$time,
      amt = ifelse(is.na(.d$amt), 0, .d$amt),
      evid = .d$evid,
      cmt = ifelse(.d$evid == 1, cmt, "central"),
      DV = ifelse(.d$evid == 1, NA_real_, .s$sim),
      WT = .d$WT
    )
  }

  .covFit <- function(lag, data, ..., mod = .covMod(lag), est = "focei", control = foceiControl) {
    suppressWarnings(suppressMessages(nlmixr2(
      mod,
      data,
      est = est,
      control = control(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        etaPolish = "none",
        outerOpt = "nlminb",
        maxOuterIterations = 2L,
        maxInnerIterations = 1000L,
        rxControl = rxode2::rxControl(method = "dop853", atol = 1e-12, rtol = 1e-12, cores = 1L),
        ...
      )
    )))
  }

  test_that("which estimated linCmt() lags have a derivative", {
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .lag <- function(lag, const = NULL, eta = "") {
      .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.covMod(lag, eta)))
      if (!is.null(const)) {
        rxode2::rxAssignControlValue(.ui, "foceiConstCovs", const)
      }
      .foceiLinCmtLag(.ui)
    }
    expect_equal(.lag("alag(depot) <- 0.3 * (WT / 70); cl <- cl * exp(tlag)"), list(est = FALSE))
    expect_equal(.lag("alag(depot) <- exp(tlag)"), list(est = TRUE, why = NULL))
    expect_match(.lag(.lagTv)$why, "'WT'")
    expect_null(.lag(.lagTv, const = "WT")$why)
    # through another variable, a condition, time, an eta
    expect_match(.lag("w <- WT / 70; l <- exp(tlag) * w; alag(depot) <- l")$why, "'WT'")
    expect_match(.lag("if (WT > 70) { l <- exp(tlag) } else { l <- 0.2 }; alag(depot) <- l")$why, "'WT'")
    expect_match(.lag("alag(depot) <- exp(tlag) * (1 + (t > 5))")$why, "'t'")
    expect_match(.lag("cl <- cl * exp(tlag); alag(depot) <- exp(eta.lag) * WT", eta = "; eta.lag ~ 0.1")$why, "'WT'")
    expect_match(.lag("alag(depot) <- exp(tlag); alag(central) <- 0.1")$why, "both")
    expect_null(.lag("alag(central) <- exp(tlag)")$why)
    expect_match(.lag("alag(depot) <- exp(tlag) * (1 + (dosenum() > 1))")$why, "dosenum")
    # a variable that has the name of a function
    expect_null(.lag("lag <- exp(tlag); alag(depot) <- lag")$why)
  })

  test_that("a lag beside an estimated duration is not served", {
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .served <- function(lag) .foceiLinCmtLagServed(rxode2::rxode2(.covMod(lag, "; td <- 0.5; eta.d ~ 0.1")))
    expect_true(.served("cl <- cl * exp(td + eta.d); alag(depot) <- exp(tlag)"))
    expect_false(.served("alag(depot) <- exp(tlag); dur(depot) <- exp(td + eta.d)"))
    expect_false(.served("cl <- cl * exp(td); alag(depot) <- exp(tlag); dur(depot) <- exp(eta.d)"))
    expect_true(.served("cl <- cl * exp(td + eta.d); alag(depot) <- exp(tlag); dur(depot) <- 2"))
  })

  test_that("an eta with a fixed variance still moves the lag, rate or duration", {
    .fixed <- function(m) rxode2::ini(rxode2::rxode2(m), tlag = fix(-0.8), eta.lag = fix(0.05))
    .eta <- "; eta.lag ~ 0.05"
    for (.fn in c("rate", "dur")) {
      .m <- .fixed(.covMod(paste0(.fn, "(depot) <- exp(tlag + eta.lag)"), .eta))
      expect_match(.foceiLinCmtTimingWhy(.m), "rate or duration")
    }
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .lag <- "alag(depot) <- exp(tlag + eta.lag)"
    expect_true(.foceiLinCmtLagServed(.fixed(.covMod(.lag, .eta))))
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    .d <- .covData(FALSE)
    .obj <- function(m, est, control) {
      suppressWarnings(suppressMessages(nlmixr2(
        m,
        .d,
        est,
        control(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
    }
    # also with a constant covariate on the lag, which laplace has to know of before it decides on fast
    for (.l in c(.lag, paste(.lag, "* (WT / 70)"))) {
      .m <- .fixed(.covMod(.l, .eta))
      .lin <- .obj(.m, "laplace", laplaceControl)
      expect_true(.lin$control$fast)
      expect_equal(.lin$objf, .obj(rxode2::linToOde(.m), "laplace", laplaceControl)$objf, tolerance = 1e-4)
    }
    .f <- .covFit(NULL, .d, mod = .fixed(.covMod(.lag, .eta)))
    expect_true(isTRUE(.f$control$fast))
    .r <- nlmixr2ObjGrad(.f, theta = .f$theta, omega = .f$omega, scale = "untransformed")
    .fd <- .cd(.f, .f$theta, .f$omega)
    .n <- c("tcl", "tv", "tka", "add.sd")
    expect_lt(max(abs(unname(.r$gradient[.n]) - unname(.fd$theta[.n])) / pmax(abs(unname(.fd$theta[.n])), 1)), 1e-4)
  })

  test_that("an estimated linCmt() lag that changes within a subject declines the analytic gradient", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    .f <- .covFit(.lagTv, .covData(TRUE))
    # (or solved as ODEs, which have the derivative)
    expect_true(!isTRUE(.f$control$fast) || !.foceiUsesLinCmt(.f$ui))
  })

  test_that("a clearance that changes within a subject beside an estimated lag: a fit, without a wrong gradient", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    # the second-order lag reads are NA there
    .f <- .covFit("cl <- cl * WT / 70; alag(depot) <- exp(tlag)", .covData(TRUE))
    expect_true(is.finite(.f$objf))
    if (.foceiUsesLinCmt(.f$ui)) {
      expect_error(nlmixr2ObjGrad(.f, theta = .f$theta, omega = .f$omega), "no analytic gradient")
    } else {
      # solved as ODEs, which have the gradient
      .r <- nlmixr2ObjGrad(.f, theta = .f$theta, omega = .f$omega, scale = "untransformed")$gradient[["tlag"]]
      .fd <- .cd(.f, .f$theta, .f$omega)$theta[["tlag"]]
      expect_lt(abs(.r - .fd) / max(abs(.fd), 1), 1e-4)
    }
  })

  for (.cmt in c("depot", "central")) {
    test_that(paste0("a constant covariate on the lag of the ", .cmt, ": gradient matches central differences"), {
      skip_on_cran()
      skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
      skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
      .f <- .covFit(sub("depot", .cmt, .lagTv, fixed = TRUE), .covData(FALSE, .cmt))
      expect_true(isTRUE(.f$control$fast))
      .r <- nlmixr2ObjGrad(.f, theta = .f$theta, omega = .f$omega, scale = "untransformed")
      .fd <- .cd(.f, .f$theta, .f$omega)
      expect_gt(abs(.r$gradient[["tlag"]]), 1e-3)
      .rel <- abs(unname(.r$gradient[names(.f$theta)]) - unname(.fd$theta)) / pmax(abs(unname(.fd$theta)), 1)
      # doses into central do not identify ka
      expect_lt(max(.rel), 1e-4)
    })
  }

  # the lines of a model that hold the derivative of the prediction by the lag
  .lagReads <- function(txt) grepl("linCmtB\\([^)]*,-3,-3,", gsub(" ", "", paste(txt, collapse = "\n")))

  test_that("the theta sensitivity models of saem, impmap and nlm differentiate an estimated lag", {
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .ui <- rxode2::rxode2(.covMod("alag(depot) <- exp(tlag)"))
    .tv <- rxode2::rxode2(.covMod(.lagTv))
    expect_true(.lagReads(.saemModelText(list(.ui), sensPars = c("tka", "tlag"))))
    expect_null(.saemModelText(list(.tv), sensPars = c("tka", "tlag")))
    expect_true(.lagReads(rxUiGet.impmapThetaSens(list(.ui))$thetaSens))
    # a lag without a derivative does not cost the other thetas theirs
    .tvSens <- rxUiGet.impmapThetaSens(list(.tv))$thetaSens
    expect_false(.lagReads(.tvSens))
    expect_match(.tvSens, "rx__sens_rx_pred__BY_THETA_3___", fixed = TRUE)
    expect_warning(.impmapWarnLinCmtLag(.tv, 0:4, combSens = FALSE), "'tlag' is not moved")
    expect_silent(.impmapWarnLinCmtLag(.ui, 0:4, combSens = FALSE))
    .dur <- rxode2::rxode2(.covMod("alag(depot) <- 0.2; dur(depot) <- exp(tlag)"))
    expect_warning(.impmapWarnLinCmtLag(.dur, 0:4, combSens = FALSE), "'tlag' is not moved")
    .s <- suppressMessages(.nlmFamilyThetaS(list(.ui), "nlm"))
    expect_true(grepl("tlag|THETA_4_", paste(.s$rx_pred_)))
  })

  for (.est in c("impmap", "emvi", "optim")) {
    test_that(paste0(.est, ": a covariate that is constant within a subject on the lag, against the ODE model"), {
      skip_on_cran()
      skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
      .d <- .covData(FALSE)
      .ctl <- switch(
        .est,
        impmap = impmapControl(print = 0L, calcTables = FALSE, covMethod = "", nIter = 30L),
        emvi = emviControl(print = 0L, calcTables = FALSE, covMethod = "", iters = 60L),
        optim = optimControl(method = "BFGS", print = 0L, calcTables = FALSE, covMethod = "")
      )
      .fit <- function(ode) {
        .m <- rxode2::ini(.covMod(.lagTv), tlag = -0.4, tka = 0.3)
        if (.est == "optim") {
          .m <- rxode2::zeroRe(.m, "omega")
        }
        if (ode) {
          .m <- rxode2::linToOde(.m)
        }
        suppressWarnings(suppressMessages(nlmixr2(.m, .d, .est, .ctl)))$theta
      }
      .lin <- .fit(FALSE)
      expect_gt(abs(.lin[["tlag"]] + 0.4), 0.05)
      expect_equal(.lin, .fit(TRUE), tolerance = 0.02)
    })
  }

  test_that("the loaded model with the lag argument is not the one without it", {
    skip_if_not(.foceiLinCmtHasLagChain(), "rxode2 without the linCmt() lag derivative")
    .x <- list(rxode2::rxode2(.covMod("alag(depot) <- exp(tlag)")))
    .has <- function(s) grepl("THETA_4_", paste(s$rx_pred_), fixed = TRUE)
    # in either order
    expect_false(.has(.foceiLoadPruneSens(.x)))
    expect_true(.has(.foceiLoadPruneSens(.x, linCmtLag = TRUE)))
    expect_false(.has(.foceiLoadPruneSens(.x)))
  })
})
