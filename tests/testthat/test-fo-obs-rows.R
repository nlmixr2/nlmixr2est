nmTest({
  # FO builds Ci = a omega a' + Vid from one row per observation.  Records that
  # are neither doses nor observations -- an mtime() record, or the hidden evid 9
  # record rxode2 adds at time 0 for a subject whose data start later -- must
  # not reach Ci, or its zero row makes Ci singular and the objective depends
  # on how the singular matrix is regularized.  The ODE tolerances are tight so
  # that the extra stops these records add leave no visible integration noise.
  .foRowsRx <- function(...) rxode2::rxControl(atol = 1e-11, rtol = 1e-11, ...)
  # kind: NA, no time dependence; TRUE, a switch at t = 5 through mtime();
  # FALSE, the same switch at a literal t = 5
  .foRowsMod <- function(kind = NA) {
    .switch <- if (isTRUE(kind)) {
      c("mtime(t5) <- 5", "kmult <- ifelse(t < t5, 1, 2)")
    } else if (isFALSE(kind)) {
      "kmult <- ifelse(t < 5, 1, 2)"
    } else {
      "kmult <- 1"
    }
    eval(parse(
      text = paste0(
        "function() {\n",
        " ini({tka <- 0.45; tcl <- 1; tv <- 3.45; eta.ka ~ 0.6; eta.cl ~ 0.3; add.sd <- 0.7})\n",
        " model({\n",
        paste(
          c(
            "ka <- exp(tka + eta.ka)",
            "cl <- exp(tcl + eta.cl)",
            "v <- exp(tv)",
            .switch,
            "d/dt(depot) <- -ka * depot",
            "d/dt(center) <- ka * depot - kmult * cl / v * center",
            "cp <- center / v",
            "cp ~ add(add.sd)"
          ),
          collapse = "\n"
        ),
        "\n })\n}"
      )
    ))
  }
  # the objective of one type at the initial estimates, set up as
  # setOfv(fit, type) sets it up: no outer steps, and for FO no inner ones.
  # FOI is FO with interaction; its objective row is also "FO".
  .foRowsOfv <- function(model, data, type, ...) {
    .fo <- type %in% c("FO", "FOI")
    .row <- if (.fo) "FO" else type
    .ctl <- foceiControl(
      print = 0L,
      maxOuterIterations = 0L,
      maxInnerIterations = if (.fo) 0L else 1000L,
      fo = .fo,
      interaction = type %in% c("FOCEi", "FOI"),
      covMethod = "",
      calcTables = FALSE,
      rxControl = .foRowsRx(...)
    )
    .fit <- .nlmixr(model, data, "focei", control = .ctl)
    expect_equal(rownames(.fit$objDf)[1], .row)
    .fit$objDf[.row, "OBJF"]
  }
  # sigdig = 6 so that two fits of the same problem end within the optimizer's
  # tolerance of each other (at the default 3 they differ by about 1e-3 in the
  # estimates)
  .foRowsFit <- function(model, data) {
    .nlmixr(model, data, "fo", control = foControl(print = 0L, sigdig = 6, rxControl = .foRowsRx()))
  }
  .foRowsExpectSameFit <- function(.a, .b) {
    expect_lt(abs(.a$objDf["FO", "OBJF"] - .b$objDf["FO", "OBJF"]), 1e-6)
    expect_lt(max(abs(.a$theta - .b$theta)), 1e-4)
    expect_lt(max(abs(.a$omega - .b$omega)), 1e-4)
    expect_equal(dimnames(.a$cov), dimnames(.b$cov))
    expect_lt(max(abs(.a$cov - .b$cov)) / max(abs(.b$cov)), 1e-2)
  }

  test_that("rxode2's hidden evid 9 start record leaves FO, FOI, FOCE and FOCEi unchanged", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .late <- .d
    .late$TIME <- .late$TIME + 1
    .m <- .foRowsMod()
    # with no record at time 0, every subject gets the hidden start record
    .et <- rxode2::etTrans(.late, rxode2::rxode2(.m)$foceiModel$inner)
    expect_equal(sum(.et$EVID == 9L), length(unique(.d$ID)))
    expect_equal(sum(rxode2::etTrans(.d, rxode2::rxode2(.m)$foceiModel$inner)$EVID == 9L), 0L)
    # FOCE and FOCEi only sum over these rows, where a zero row adds nothing;
    # they are compared too so that stays true
    for (.type in c("FO", "FOI", "FOCE", "FOCEi")) {
      expect_lt(abs(.foRowsOfv(.m, .late, .type) - .foRowsOfv(.m, .d, .type)), 1e-7)
    }
    .foRowsExpectSameFit(.foRowsFit(.m, .late), .foRowsFit(.m, .d))
  })

  test_that("an mtime() record leaves FO, FOI, FOCE and FOCEi unchanged", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .mt <- .foRowsMod(TRUE)
    .lit <- .foRowsMod(FALSE)
    for (.type in c("FO", "FOI", "FOCE", "FOCEi")) {
      expect_lt(abs(.foRowsOfv(.mt, .d, .type) - .foRowsOfv(.lit, .d, .type)), 1e-7)
    }
    .foRowsExpectSameFit(.foRowsFit(.mt, .d), .foRowsFit(.lit, .d))
  })

  test_that("evid 2 records leave the FO objective unchanged", {
    skip_on_cran()
    # rxode2 counts evid 2 records apart, so these never had a row
    .d <- nlmixr2data::theo_sd
    .ids <- unique(.d$ID)
    .e2 <- .d[match(.ids, .d$ID), ]
    .e2$TIME <- 5
    .e2$DV <- NA_real_
    .e2$AMT <- 0
    .e2$EVID <- 2L
    .d2 <- rbind(.d, .e2)
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    .m <- .foRowsMod()
    expect_lt(abs(.foRowsOfv(.m, .d2, "FO") - .foRowsOfv(.m, .d, "FO")), 1e-7)
  })

  test_that("a subject with no observations adds nothing to the FO objective", {
    skip_on_cran()
    .d <- nlmixr2data::theo_sd
    .m <- .foRowsMod()
    # among subjects with observations, the FOCEi data step drops it, hidden
    # start record and all
    .dose <- .d[.d$ID == 1 & .d$EVID != 0, ][1, ]
    .dose$ID <- 13L
    .dose$TIME <- 1
    .mdv <- .d[.d$ID == 1 & .d$EVID == 0, ][1:2, ]
    .mdv$ID <- 13L
    .mdv$TIME <- c(2, 4)
    .mdv$DV <- NA_real_
    .mdv$EVID <- 2L
    expect_lt(abs(.foRowsOfv(.m, rbind(.d, .dose, .mdv), "FO") - .foRowsOfv(.m, .d, "FO")), 1e-7)
    # when no subject has one, every subject reaches FO without observations,
    # with or without hidden start or mtime() records; FOCEi gives 0 there too
    .none <- .d
    .none$DV[.none$EVID == 0] <- NA_real_
    .late <- .none
    .late$TIME <- .late$TIME + 1
    expect_equal(.foRowsOfv(.m, .none, "FO"), 0)
    expect_equal(.foRowsOfv(.m, .late, "FO"), 0)
    expect_equal(.foRowsOfv(.foRowsMod(TRUE), .none, "FO"), 0)
    expect_equal(.foRowsOfv(.m, .none, "FOCEi"), 0)
  })

  test_that("a lagged dose's covariate knot (evid 8) leaves FO, FOI, FOCE and FOCEi unchanged", {
    skip_on_cran()
    # a second dose at t = 6, where no observation sits, so its knot adds a stop
    .d <- nlmixr2data::theo_sd
    .d2 <- .d[.d$EVID != 0, ]
    .d2$TIME <- 6
    .d <- rbind(.d, .d2)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlag <- log(0.2)
        wtcl <- 0.75
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl + wtcl * log(WT / 70))
        v <- exp(tv)
        alag(depot) <- exp(tlag)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .inner <- rxode2::rxode2(.m)$foceiModel$inner
    .n8 <- sum(rxode2::etTrans(.d, .inner)$EVID == 8L)
    skip_if(.n8 == 0L, "this rxode2 adds no lagged-dose covariate knots")
    expect_equal(.n8, 2L * length(unique(.d$ID)))
    expect_equal(sum(rxode2::etTrans(.d, .inner, addlKeepsCov = TRUE)$EVID == 8L), 0L)
    # WT is constant within a subject, so the knot changes nothing but where the
    # solver stops; addlKeepsCov = TRUE drops the knots
    for (.type in c("FO", "FOI", "FOCE", "FOCEi")) {
      expect_lt(
        abs(.foRowsOfv(.m, .d, .type) - .foRowsOfv(.m, .d, .type, addlKeepsCov = TRUE)),
        1e-7
      )
    }
  })
})
