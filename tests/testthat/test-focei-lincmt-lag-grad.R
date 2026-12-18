nmTest({
  # The analytic (fast = TRUE) outer gradient of a 1-cmt linCmt() model with a fixed lag,
  # and with a fixed lag and steady-state doses, against central differences of the
  # objective.  Needs rxode2lincmt second-order reads that follow a modeled lag.
  .lagFit <- function(ss, estLag = FALSE) {
    .mod <- function() {
      ini({
        tcl <- 0.5
        tv <- 2
        tka <- 0
        tlag <- fix(-1)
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
    }
    # the data are simulated with the fixed lag; the fit may estimate it
    .fitMod <- if (estLag) rxode2::ini(.mod, tlag = unfix) else .mod
    .ev <- rxode2::et(amt = 100, cmt = "depot", ii = if (ss) 24 else 0, ss = if (ss) 1L else 0L) |>
      rxode2::et(c(1, 2, 4, 6, 9, 12, 18, 23)) |>
      rxode2::et(id = 1:20)
    .sim <- rxode2::rxWithSeed(11, as.data.frame(rxode2::rxSolve(.mod, .ev, addDosing = TRUE)))
    .d <- data.frame(
      ID = .sim$id,
      time = .sim$time,
      amt = ifelse(is.na(.sim$amt), 0, .sim$amt),
      evid = .sim$evid,
      cmt = ifelse(.sim$evid == 1, "depot", "central"),
      ii = ifelse(.sim$evid == 1 & ss, 24, 0),
      ss = ifelse(.sim$evid == 1 & ss, 1L, 0L),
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

  test_that("linCmt() with an estimated lag: 'fast' is declined, not a silent 0 column", {
    skip_on_cran()
    skip_if_not(.foceiLinCmtHasSecondOrder(), "rxode2 / rxode2lincmt without second-order linCmt()")
    .f <- .lagFit(FALSE, estLag = TRUE)
    expect_false(isTRUE(.f$control$fast))
    expect_error(
      nlmixr2ObjGrad(.f, theta = .f$theta, omega = .f$omega, scale = "untransformed"),
      "no analytic gradient"
    )
  })

  test_that("an estimated lag or rate theta on linCmt() is out of the analytic scope, a fixed one is not", {
    .m <- function(lagFix, rate) {
      .l <- if (lagFix) "tlag <- fix(-1)" else "tlag <- -1"
      .r <- if (rate) "rate(depot) <- exp(tlag)" else "alag(depot) <- exp(tlag)"
      rxode2::rxode2(eval(parse(text = sprintf("function() {
        ini({ tcl <- 0.5; tv <- 2; tka <- 0; %s; add.sd <- 0.2; eta.cl ~ 0.1 })
        model({ cl <- exp(tcl + eta.cl); v <- exp(tv); ka <- exp(tka); %s; cp <- linCmt(); cp ~ add(add.sd) })
      }", .l, .r))))
    }
    expect_true(.foceiLinCmtTimingTheta(.m(FALSE, FALSE)))
    expect_true(.foceiLinCmtTimingTheta(.m(FALSE, TRUE)))
    expect_false(.foceiLinCmtTimingTheta(.m(TRUE, FALSE)))
    expect_false(.foceiLinCmtTimingTheta(.m(TRUE, TRUE)))
  })
})
