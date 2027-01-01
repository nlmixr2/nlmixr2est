nmTest({
  # The Laplace adjoint gradient (est = "laplace", adjointGrad = TRUE) with steady-state doses: SS = 1 (bolus, infusion,
  # ADDL, mixed with subjects without SS), SS = 2 after earlier doses, a lag and a modeled rate / duration (theta only),
  # a two-compartment and a nonlinear-elimination model.  The contracted second-order state sigma has its own steady
  # state and the gradient is the forward Laplace gradient (1e-7) and the Richardson difference of the objective.
  .skipSs <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  # pk: "1cmt", "2cmt" or "mm"; lik: "gauss" (add + prop) or "ll" (Poisson); dose: a dose line, theta only
  .ssMod <- function(pk = "1cmt", lik = "gauss", dose = NULL, th = NULL) {
    .ini <- c("tka <- 0.45", "tcl <- 1", "tv <- 3.45", th)
    .de <- switch(
      pk,
      "1cmt" = "d/dt(center) <- ka * depot - cl / v * center",
      "2cmt" = c(
        "d/dt(center) <- ka * depot - (cl + q) / v * center + q / vp * periph",
        "d/dt(periph) <- q / v * center - q / vp * periph"
      ),
      "mm" = "d/dt(center) <- ka * depot - 5 * cl * center / (10 * exp(tkm) + center)"
    )
    .ini <- c(.ini, switch(pk, "2cmt" = c("tq <- 0.5", "tvp <- 3"), "mm" = "tkm <- 0.7"))
    if (lik == "gauss") {
      .ini <- c(.ini, "eta.cl ~ 0.3", "eta.v ~ 0.1", "add.sd <- 0.5", "prop.sd <- 0.1")
      .v <- "v <- exp(tv + eta.v)"
      .mod <- c("cp <- center / v", "cp ~ add(add.sd) + prop(prop.sd)")
    } else {
      .ini <- c(.ini, "tb <- 0.2", "ts <- 0.1", "eta.cl ~ 0.2", "eta.b ~ 0.2")
      .v <- "v <- exp(tv)"
      .mod <- c(
        "cp <- center / v",
        "lam <- exp(tb + eta.b - ts * cp)",
        "ll(err) ~ DV * log(lam) - lam - lgamma(DV + 1)"
      )
    }
    .pre <- c("ka <- exp(tka)", "cl <- exp(tcl + eta.cl)", .v, if (pk == "2cmt") c("q <- exp(tq)", "vp <- exp(tvp)"))
    eval(parse(
      text = paste(
        c(
          "function() {",
          "ini({",
          .ini,
          "})",
          "model({",
          .pre,
          dose,
          "d/dt(depot) <- -ka * depot",
          .de,
          .mod,
          "})",
          "}"
        ),
        collapse = "\n"
      )
    ))
  }
  # n subjects, the dose records (NONMEM columns), observation times that sit on no dose or infusion stop
  .ssData <- function(dose, lik = "gauss", n = 5L, tobs = c(0.7, 1.2, 3.6, 5.5, 7.7, 10.3, 13.1, 15.7)) {
    set.seed(11)
    .cols <- c("ID", "TIME", "EVID", "CMT", "DV", "AMT", "RATE", "II", "SS", "ADDL")
    .one <- function(i) {
      .d <- dose[dose$g %in% c(0L, i %% 2L + 1L), ]
      for (.n in c("RATE", "II", "SS", "ADDL")) {
        if (is.null(.d[[.n]])) .d[[.n]] <- 0
      }
      .d <- cbind(.d, ID = i, EVID = 1L, CMT = 1L, DV = NA_real_)
      .t <- tobs * (1 + 0.003 * (i - 1))
      .y <- if (lik == "gauss") 3 + rnorm(length(.t), 0, 0.5) else rpois(length(.t), 2)
      .o <- data.frame(ID = i, TIME = .t, EVID = 0L, CMT = 2L, DV = .y, AMT = 0, RATE = 0, II = 0, SS = 0, ADDL = 0)
      rbind(.d[, .cols], .o[, .cols])
    }
    .r <- do.call(rbind, lapply(seq_len(n), .one))
    .r[order(.r$ID, .r$TIME, -.r$EVID), ]
  }
  .dose <- function(..., TIME = 0) data.frame(g = 0L, TIME = TIME, AMT = 100, ...)
  .tight <- list(innerOpt = "trust", trustPolish = TRUE, trustFterm = 1e-15, trustMterm = 1e-15)
  .ssCtl <- function(adj, cores = 1L, tight = FALSE) {
    do.call(
      laplaceControl,
      c(
        list(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = if (tight) 2000L else 300L,
          rxControl = rxode2::rxControl(
            method = "liblsoda",
            atol = 1e-11,
            rtol = 1e-11,
            ssAtol = 1e-12,
            ssRtol = 1e-12,
            ssAtolSens = 1e-12,
            ssRtolSens = 1e-12,
            cores = cores
          )
        ),
        if (tight) .tight
      )
    )
  }
  .ssFit <- function(mod, dat, adj, ...) {
    suppressMessages(suppressWarnings(nlmixr2(mod, dat, "laplace", .ssCtl(adj, ...))))
  }
  # the adjoint gradient is served and is the forward one; the objective does not change with the flag
  # (fwd = FALSE: the forward route has no analytic gradient for this model, only the differences judge it)
  .ssCheck <- function(mod, dat, tight = FALSE, fd = NULL, fwd = TRUE) {
    .f0 <- .ssFit(mod, dat, FALSE, tight = tight)
    .f1 <- .ssFit(mod, dat, TRUE, tight = tight)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    .ga <- nlmixr2ObjGrad(.f1, theta = .th, omega = .om)
    expect_gt(attr(.ga, "nAdjSeeded"), 0L)
    expect_true(all(is.finite(.ga$gradient)))
    if (fwd) {
      .gf <- nlmixr2ObjGrad(.f0, theta = .th, omega = .om)
      expect_equal(attr(.gf, "nAdjSeeded"), 0L)
      expect_equal(.ga$gradient, .gf$gradient[names(.ga$gradient)], tolerance = 1e-7)
    }
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-8)
    # Richardson differences (h, h / 2) of the objective, the modes re-converged
    .fo <- if (fwd) .f0 else .f1
    for (.n in fd) {
      .d <- function(h) {
        .up <- .dn <- .th
        .up[.n] <- .th[[.n]] + h
        .dn[.n] <- .th[[.n]] - h
        (nlmixr2ObjGrad(.fo, theta = .up, omega = .om)$objective -
          nlmixr2ObjGrad(.fo, theta = .dn, omega = .om)$objective) /
          (2 * h)
      }
      .h <- 0.02 * max(abs(.th[[.n]]), 0.5)
      expect_equal(.ga$gradient[[.n]], (4 * .d(.h / 2) - .d(.h)) / 3, tolerance = 1e-5, label = .n)
    }
    invisible(.f1)
  }
  .ss2 <- function() {
    data.frame(g = 0L, TIME = c(0, 12, 24), AMT = 100, II = c(0, 0, 12), SS = c(0, 0, 2))
  }
  .t2 <- c(14.3, 16.1, 18.7, 21.3, 25.7, 28.9, 31.3, 35.1)

  test_that("Laplace adjoint, SS = 1 bolus and infusion: the forward gradient", {
    .skipSs()
    .ssCheck(.ssMod(lik = "ll"), .ssData(.dose(II = 12, SS = 1), "ll"))
    .ssCheck(.ssMod(), .ssData(.dose(II = 12, SS = 1, RATE = 20)))
  })

  test_that("Laplace adjoint, SS = 2 after earlier doses and SS with ADDL", {
    .skipSs()
    .ssCheck(.ssMod(), .ssData(.ss2(), tobs = .t2))
    .ssCheck(.ssMod(lik = "ll"), .ssData(.ss2(), "ll", tobs = .t2), tight = TRUE, fd = "tcl")
    .ssCheck(
      .ssMod(lik = "ll"),
      .ssData(.dose(II = 12, SS = 1, ADDL = 2), "ll", tobs = c(0.7, 3.3, 7.7, 13.1, 19.3, 25.1))
    )
  })

  test_that("Laplace adjoint, subjects with and without steady state in one data set", {
    .skipSs()
    .d <- rbind(within(.dose(II = 12, SS = 1), g <- 1L), within(.dose(II = 0, SS = 0), g <- 2L))
    .ssCheck(.ssMod(), .ssData(.d))
  })

  # (a modeled lag together with a modeled rate and an SS infusion overflows rxode2's C stack, forward fit included)
  test_that("Laplace adjoint, a modeled lag (theta only) with steady state", {
    .skipSs()
    .ssCheck(.ssMod(dose = "alag(depot) <- exp(tlag)", th = "tlag <- -1"), .ssData(.dose(II = 12, SS = 1)))
  })

  test_that("Laplace adjoint, a modeled rate or duration (theta only) with steady state, bolus and infusion", {
    .skipSs()
    skip_if_not(.foceiAdjointTanJump(), "this rxode2 does not jump the adjoint's tangent states")
    .d <- rbind(within(.dose(II = 12, SS = 1, RATE = 0), g <- 1L), within(.dose(II = 12, SS = 1, RATE = -1), g <- 2L))
    .check <- function(dose, th, fd) {
      .ssCheck(.ssMod("1cmt", "ll", dose, th), .ssData(.d, "ll"), tight = TRUE, fd = fd, fwd = FALSE)
    }
    .check("rate(depot) <- exp(trate)", "trate <- 3.9", c("trate", "tcl"))
    .d$RATE[.d$RATE == -1] <- -2
    .check("dur(depot) <- exp(tdur)", "tdur <- 0.7", c("tdur", "tcl"))
  })

  test_that("Laplace adjoint, a nonlinear-elimination model with steady state", {
    .skipSs()
    .ssCheck(.ssMod("mm", "ll"), .ssData(.dose(II = 12, SS = 1), "ll"))
  })

  test_that("Laplace adjoint with steady state: 1 and 4 threads give the same gradient", {
    .skipSs()
    .m <- .ssMod(lik = "ll")
    .d <- .ssData(.dose(II = 12, SS = 1, RATE = 20), "ll")
    .g <- function(cores) {
      .f <- .ssFit(.m, .d, TRUE, cores = cores)
      nlmixr2ObjGrad(.f, theta = .f$theta * 1.02)$gradient
    }
    expect_identical(.g(4L), .g(1L))
  })
})
