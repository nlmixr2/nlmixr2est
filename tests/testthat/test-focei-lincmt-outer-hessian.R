nmTest({
  # the outer Hessian of a linCmt() fit at its first point, and Richardson differences of the exact gradient there
  .lcHess <- function(model, data, est = "focei", cores = 1L) {
    .r <- NULL
    .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.r)) {
        fn(par)
        gr(par)
        .h <- control$hessian(par)
        .d <- function(k, h) {
          .p <- replace(par, k, par[k] + h)
          .q <- replace(par, k, par[k] - h)
          fn(.p)
          .g <- gr(.p)
          fn(.q)
          (.g - gr(.q)) / (2 * h)
        }
        .fd <- vapply(seq_along(par), function(k) (4 * .d(k, 1e-3) - .d(k, 2e-3)) / 3, numeric(length(par)))
        .r <<- list(h = .h, fd = .fd)
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      model,
      data,
      est,
      foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        fast = TRUE,
        epsilon = 1e-10,
        outerOpt = .probe,
        rxControl = rxode2::rxControl(cores = cores)
      )
    )))
    c(
      .r,
      list(
        why = .f$env$declines$linCmtHessian,
        n = .f$env$nHessLinCmt,
        om = seq.int(to = nrow(.r$h), length.out = sum(!is.na(.f$iniDf$neta1)))
      )
    )
  }
  .lcThirdOk <- function() {
    tryCatch(isTRUE(.Call(`_nlmixr2est_lincmtThirdOk`, PACKAGE = "nlmixr2est")), error = function(e) FALSE)
  }
  .expectHess <- function(r, tol = 1e-5) {
    expect_gt(r$n, 0L)
    .rel <- function(i, j) max(abs(r$h[i, j] - r$fd[i, j])) / max(abs(r$fd[i, j]))
    .th <- setdiff(seq_len(nrow(r$h)), r$om)
    expect_lt(.rel(.th, .th), tol)
    expect_lt(.rel(.th, r$om), tol)
    # the omega block on its own: its entries are smaller than the thetas'
    expect_lt(.rel(r$om, r$om), tol)
  }
  .one <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      wcl <- 0.3
      add.sd <- 0.7
      prop.sd <- 0.1
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + wcl * log(WT / 70))
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }

  test_that("the outer Hessian of a linCmt() fit equals the differences of its exact gradient", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    r <- .lcHess(.one, nlmixr2data::theo_sd)
    .expectHess(r)
    # two threads: the same numbers
    expect_equal(.lcHess(.one, nlmixr2data::theo_sd, cores = 2L)$h, r$h, tolerance = 1e-10)
    .expectHess(.lcHess(.one, nlmixr2data::theo_sd, "foce"))
  })

  test_that("two compartments with thetas that have no eta and correlated etas", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    two <- function() {
      ini({
        tcl <- 1
        tv <- 3.2
        tka <- 0.5
        tq <- 0.5
        tv2 <- 2.5
        prop.sd <- 0.15
        eta.cl + eta.v ~ c(0.3, 0.02, 0.1)
        eta.v2 ~ 0.1
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ka <- exp(tka)
        q <- exp(tq)
        v2 <- exp(tv2 + eta.v2)
        cp <- linCmt()
        cp ~ prop(prop.sd)
      })
    }
    d <- nlmixr2data::theo_sd
    .expectHess(.lcHess(two, d[!(d$EVID == 0 & d$TIME == 0), ]))
  })

  # IV bolus models of 1 to 3 compartments, etas on cl and v
  .iv <- list(
    function() {
      ini({
        tcl <- 1.4
        tv <- 3.6
        add.sd <- 0.5
        prop.sd <- 0.1
        eta.cl ~ 0.09
        eta.v ~ 0.04
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        cp <- linCmt()
        cp ~ add(add.sd) + prop(prop.sd)
      })
    },
    function() {
      ini({
        tcl <- 1.4
        tv <- 3.6
        tq <- 1
        tv2 <- 4
        add.sd <- 0.5
        prop.sd <- 0.1
        eta.cl ~ 0.09
        eta.v ~ 0.04
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- exp(tq)
        v2 <- exp(tv2)
        cp <- linCmt()
        cp ~ add(add.sd) + prop(prop.sd)
      })
    },
    function() {
      ini({
        tcl <- 1.4
        tv <- 3.6
        tq <- 1
        tv2 <- 4
        tq2 <- 0.5
        tv3 <- 5
        add.sd <- 0.5
        prop.sd <- 0.1
        eta.cl ~ 0.09
        eta.v ~ 0.04
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- exp(tq)
        v2 <- exp(tv2)
        q2 <- exp(tq2)
        v3 <- exp(tv3)
        cp <- linCmt()
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
  )
  # bolus doses at 0 and 24, samples at `times` behind the dosing records of their time, and more records
  .ivData <- function(times, more = NULL) {
    set.seed(4)
    do.call(
      rbind,
      lapply(1:8, function(i) {
        .cl <- 4 * exp(rnorm(1, 0, 0.3))
        .v <- 40 * exp(rnorm(1, 0, 0.2))
        .f <- 1000 / .v * (exp(-.cl / .v * times) + ifelse(times >= 24, exp(-.cl / .v * (times - 24)), 0))
        .d <- rbind(
          data.frame(ID = i, TIME = c(0, 24), AMT = 1000, EVID = 1, CMT = 1, SS = 0, II = 0, DV = 0),
          if (!is.null(more)) cbind(ID = i, more, DV = 0),
          data.frame(
            ID = i,
            TIME = times,
            AMT = 0,
            EVID = 0,
            CMT = 1,
            SS = 0,
            II = 0,
            DV = .f * (1 + 0.1 * rnorm(length(times))) + 0.3 * rnorm(length(times))
          )
        )
        .d[order(.d$TIME, .d$EVID == 0), ]
      })
    )
  }

  test_that("a sample at the time of a bolus into the central compartment keeps that dose", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    d <- .ivData(c(0, 6, 24, 30))
    for (m in .iv) {
      for (est in c("focei", "foce")) {
        .expectHess(.lcHess(m, d, est), 1e-6)
      }
    }
  })

  # the times: during the regimen, and with a sample at the subject's last time
  .ev <- function(evid, amt, cmt, ss = 0, ii = 0) {
    data.frame(TIME = c(12, 40), AMT = amt, EVID = evid, CMT = cmt, SS = ss, II = ii)
  }
  .expectEv <- function(ev) {
    .expectHess(.lcHess(.iv[[2]], .ivData(c(0, 6, 12, 20, 30, 40), ev)))
  }

  test_that("a peripheral dose and a steady state are served, with a sample at their time and as the last record", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    .expectEv(.ev(1, 400, 2))
    .expectEv(.ev(1, 700, 1, 1, 12))
  })

  # The Hessian also reads the forward first- and second-order sensitivities, which follow these records with
  # rxode2#2927 and rxode2lincmt#66 only
  test_that("reset, replace and multiply records are served, with a sample at their time and as the last record", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    skip_if_not(.foceiLinCmtEventsOk(), "needs rxode2#2927 and rxode2lincmt#66")
    .expectEv(.ev(3, 0, 1))
    .expectEv(.ev(5, 300, 1))
    .expectEv(.ev(6, 0.5, 1))
  })

  test_that("without the repaired sensitivities a reset gets no outer Hessian, said once with the reason", {
    skip_on_cran()
    local_mocked_bindings(.foceiLinCmtEventsOk = function() FALSE, .package = "nlmixr2est")
    .run <- function(evid) {
      .m <- .err <- character(0)
      .probe <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
        fn(par)
        gr(par)
        .err <<- tryCatch(
          {
            control$hessian(par)
            "served"
          },
          error = conditionMessage
        )
        list(x = par, convergence = 0L, message = "probe")
      }
      .f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          .iv[[1]],
          .ivData(c(1, 6, 23, 30), .ev(evid, if (evid == 4) 500 else 0, 1)),
          "focei",
          foceiControl(print = 0L, calcTables = FALSE, covMethod = "", fast = TRUE, outerOpt = .probe)
        )),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
      list(err = .err, said = sum(grepl("linCmt() outer Hessian: not used", .m, fixed = TRUE)), fit = .f)
    }
    for (evid in 3:4) {
      r <- .run(evid)
      expect_match(r$err, "the data hold a reset", info = evid)
      expect_equal(r$said, 1L, info = evid)
      expect_match(r$fit$env$declines$linCmtHessian, "rxode2lincmt#66", fixed = TRUE)
      expect_equal(r$fit$env$nHessLinCmt, 0L)
    }
    # data without such a record do not ask
    r <- .run(2)
    expect_equal(r$err, "served")
    expect_equal(r$said, 0L)
  })

  test_that("a refused subject is said once, with the reason, and the Hessian comes from the differences", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    # two disposition rates that nearly coincide: refused at these values
    same <- function() {
      ini({
        tcl <- 1
        tv <- 3
        tq <- fix(-11)
        tv2 <- fix(-9)
        prop.sd <- 0.1
        eta.cl ~ 0.000001
        eta.v ~ 0.000001
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- exp(tq)
        v2 <- exp(tv2)
        cp <- linCmt()
        cp ~ prop(prop.sd)
      })
    }
    .m <- character(0)
    f <- withr::with_options(
      list(nlmixr2est.outerHessianSweep = TRUE),
      withCallingHandlers(
        suppressWarnings(nlmixr2(
          same,
          .ivData(c(1, 6, 23, 30)),
          "focei",
          foceiControl(print = 0L, calcTables = FALSE, fast = TRUE, maxOuterIterations = 0L, covMethod = "analytic")
        )),
        message = function(m) {
          .m <<- c(.m, conditionMessage(m))
          invokeRestart("muffleMessage")
        }
      )
    )
    expect_equal(sum(grepl("linCmt\\(\\) outer Hessian: subject no. [0-9]+ was refused", .m)), 1L)
    expect_match(f$env$declines$linCmtHessian, "nearly coincide")
    expect_true(isTRUE(f$env$covRSweep))
    expect_true(all(is.finite(f$cov)))
  })

  test_that("one refused subject leaves the others their exact third order", {
    skip_on_cran()
    skip_if_not(.lcThirdOk())
    # the disposition rates of subject 2 nearly coincide, by its covariate
    one <- function() {
      ini({
        tcl <- 1
        tv <- 3
        tq <- fix(-11)
        tv2 <- fix(-9)
        add.sd <- 5
        eta.cl ~ 0.000001
        eta.v ~ 0.000001
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        q <- exp(tq)
        v2 <- exp(tv2 + Z)
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }
    d <- .ivData(c(1, 6, 23, 30))
    d$Z <- ifelse(d$ID == 2, 0, 3)
    for (est in c("focei", "foce")) {
      r <- .lcHess(one, d, est)
      .expectHess(r)
      expect_match(r$why, "^subject no. 2 was refused \\(two of its disposition rates nearly coincide\\)$")
    }
  })

  # etas on cl, v and the dose parameter; no observation next to a start or a stop of a dose, where the likelihood has a
  # kink in alag(), rate() and dur()
  .dose <- function(lin, kind, oral) {
    .c <- if (oral) "depot" else "central"
    .th <- c(alag = -0.9, f = -0.35, rate = 3.7, dur = 0.5)[[kind]]
    .txt <- c(
      "function() {\nini({",
      "tcl <- 0",
      "tv <- 2.3",
      if (oral) "tka <- 0.2",
      paste("td <-", .th),
      "add.sd <- 0.2",
      "prop.sd <- 0.1",
      "eta.cl ~ 0.09",
      "eta.v ~ 0.09",
      "eta.d ~ 0.04",
      "})\nmodel({",
      "cl <- exp(tcl + eta.cl)",
      "v <- exp(tv + eta.v)",
      if (oral) "ka <- exp(tka)",
      if (lin) {
        "cp <- linCmt()"
      } else {
        c(
          if (oral) "d/dt(depot) <- -ka * depot",
          paste0("d/dt(central) <- ", if (oral) "ka * depot" else "0", " - cl / v * central"),
          "cp <- central / v"
        )
      },
      sprintf("%s(%s) <- exp(td + eta.d)", kind, .c),
      "cp ~ add(add.sd) + prop(prop.sd)",
      "})\n}"
    )
    eval(str2lang(paste(.txt, collapse = "\n")))
  }

  test_that("an estimated f(), alag(), rate() or dur(): Hessian and gradient from the solve's tape", {
    skip_on_cran()
    skip_if_not(.lcThirdOk() && .foceiLinCmtInnerDoses())
    skip_if_not(isTRUE(unname(.rxode2Optional()["linCmtAdjSetThread"])), "rxode2 without the tape of one thread")
    .obs <- c(0.15, 1.1, 4.6, 6, 8, 12, 13.6, 17, 19, 24)
    for (.x in list(list("alag", TRUE, 0), list("f", FALSE, 30), list("rate", FALSE, -1), list("dur", FALSE, -2))) {
      .c <- if (.x[[2]]) "depot" else "central"
      .d <- do.call(
        rbind,
        lapply(1:5, function(i) {
          .cp <- 8 * exp(-(0.09 + 0.01 * i) * .obs) * (.obs > 0.3) + 6 * (.obs > 13)
          .r <- rbind(
            data.frame(ID = i, TIME = c(0, 12.5), DV = NA, AMT = 80, RATE = .x[[3]], EVID = 1, CMT = .c),
            data.frame(ID = i, TIME = .obs, DV = .cp, AMT = 0, RATE = 0, EVID = 0, CMT = "central")
          )
          .r[order(.r$TIME, -.r$EVID), ]
        })
      )
      .r <- .lcHess(.dose(TRUE, .x[[1]], .x[[2]]), .d)
      .o <- .lcHess(.dose(FALSE, .x[[1]], .x[[2]]), .d)
      expect_gt(.r$n, 0L)
      expect_equal(.r$h, .o$h, tolerance = 1e-5, label = .x[[1]])
      .expectHess(.r)
      .expectHess(.lcHess(.dose(TRUE, .x[[1]], .x[[2]]), .d, "foce"))
    }
  })
})
