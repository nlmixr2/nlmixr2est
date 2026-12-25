nmTest({
  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 6, ]
  .dat$EVID <- ifelse(.dat$EVID == 101, 1, 0)
  .dat$CMT <- ifelse(.dat$EVID == 1, 1, 2)
  .dat$TWT <- .dat$WT + 0.5 * .dat$TIME

  .mod <- function() {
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
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  # translations made while `expr` runs, by model; a table handed back as it is
  # does not count
  .countEtTrans <- function(expr) {
    .ns <- asNamespace("rxode2")
    .orig <- get("etTrans", .ns)
    .lib <- character(0)
    testthat::local_mocked_bindings(
      etTrans = function(inData, obj, ...) {
        .ret <- .orig(inData, obj, ...)
        if (!inherits(inData, "rxEtTran")) {
          .lib <<- c(.lib, rxode2::rxModelVars(obj)$trans[["lib.name"]])
        }
        .ret
      },
      .package = "rxode2"
    )
    force(expr)
    table(.lib)
  }

  test_that("saem translates its data once for the model it solves", {
    .fit <- NULL
    .n <- .countEtTrans({
      .fit <- .nlmixr(.mod, .dat, "saem", saemControl(print = 0, nBurn = 3, nEm = 3, calcTables = FALSE))
    })
    .cfg <- attr(.fit$saem, "saem.cfg")
    .et <- attr(.cfg$evt, "etTran")
    expect_s3_class(.et, "rxEtTran")
    expect_equal(nrow(.et), nrow(.cfg$evt))
    # shared by the uninformative-eta probe, the kernel and dopred()
    expect_equal(.n[[.nmLibName(.cfg$opt$.rx)]], 1L)
    expect_equal(max(.n), 1L)
    .n <- .countEtTrans(.p <- .fit$saemDopredIpred)
    expect_length(.n, 0L)
    # a fit saved without the table still predicts the same
    attr(.cfg$evt, "etTran") <- NULL
    .dopred <- attr(.fit$saem, "dopred")
    expect_equal(.dopred(.fit$saem$mpost_phi, .cfg$evt, .saemDopredOpt(.cfg, .fit$env)), .p)
  })

  test_that("nlme does not translate at every objective evaluation", {
    .n <- .countEtTrans(suppressWarnings(
      .nlmixr(.mod, .dat, "nlme", nlmeControl(returnObject = TRUE, maxIter = 3, calcTables = FALSE))
    ))
    # nlme may also ask for some of the subjects only
    expect_lte(max(.n), 5L)
  })

  test_that("the same data, model and options are translated once in a fit", {
    withr::defer(nlmixr2global$etTransMemo <- NULL)
    .m <- rxode2::rxode2({
      cl <- exp(tcl)
      d/dt(center) <- -cl * center
    })
    .d <- .dat[, c("ID", "TIME", "EVID", "AMT", "DV")]
    .once <- function(...) {
      .countEtTrans(
        for (.i in 1:2) {
          .nmEtTransOnce(.d, .m, ...)
        }
      )
    }
    nlmixr2global$etTransMemo <- NULL
    expect_equal(sum(.once()), 2L)
    nlmixr2global$etTransMemo <- list()
    expect_equal(sum(.once()), 1L)
    expect_equal(sum(.once(allTimeVar = TRUE)), 1L)
    .d$AMT <- 2 * .d$AMT
    expect_equal(sum(.once()), 1L)
  })

  test_that("the data preparation reports the time-varying covariates", {
    .ui <- rxode2::rxode2(function() {
      ini({
        tcl <- 1
        b1 <- 0.1
        b2 <- 0.1
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + b1 * WT + b2 * TWT)
        d/dt(center) <- -cl * center
        cp <- center
        cp ~ add(add.sd)
      })
    })
    .d <- .dat
    .d$CMT <- 1
    .ctl <- rxode2::rxControl()
    for (.v in c("TWT", "WT")) {
      .d2 <- .d
      .d2$TWT <- .d2[[.v]]
      .env <- new.env(parent = emptyenv())
      .tv <- .foceiPreProcessData(.d2, .env, .ui, .ctl)
      expect_identical(.tv, .nlmixrTimeVaryingCovariates(.env$dataSav, .ui, .ctl))
      expect_equal("TWT" %in% .tv, .v == "TWT")
    }
    # a dropped subject may have been the time-varying one
    .d2 <- .d
    .d2$DV[.d2$ID == 2] <- NA
    .tv <- suppressWarnings(.foceiPreProcessData(.d2, new.env(parent = emptyenv()), .ui, .ctl))
    expect_null(.tv)
  })
})
