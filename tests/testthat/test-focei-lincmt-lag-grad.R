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
    expect_equal(.foceiLinCmtTimingTheta(.m(FALSE, FALSE)), !.foceiLinCmtHasLagChain())
    expect_true(.foceiLinCmtTimingTheta(.m(FALSE, TRUE)))
    expect_false(.foceiLinCmtTimingTheta(.m(TRUE, FALSE)))
    expect_false(.foceiLinCmtTimingTheta(.m(TRUE, TRUE)))
  })

  test_that("an estimated lag on the central compartment of an oral linCmt() model is out of the analytic scope", {
    .m <- function(oral) {
      rxode2::rxode2(eval(parse(text = sprintf("function() {
        ini({ tcl <- 0.5; tv <- 2; %s tlag <- -1; add.sd <- 0.2; eta.cl ~ 0.1 })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv); %s alag(central) <- exp(tlag); cp <- linCmt(); cp ~ add(add.sd) })
      }", if (oral) "tka <- 0;" else "", if (oral) "ka <- exp(tka);" else ""))))
    }
    expect_true(.foceiLinCmtTimingTheta(.m(TRUE)))
    expect_equal(.foceiLinCmtTimingTheta(.m(FALSE)), !.foceiLinCmtHasLagChain())
  })
})
