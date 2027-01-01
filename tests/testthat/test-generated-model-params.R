nmTest({
  # Every model nlmixr2est generates must open with a param() statement that fixes
  # its parameter order, DV included whenever the model reads it.  Pool peers read
  # par_ptr BY INDEX, so an undeclared parameter whose position follows the
  # optimized line order mis-reads silently (the fast=TRUE dt() objective was
  # wrong once rxOptExpr(expensive = TRUE) moved `pi` ahead of DV).
  .declaredParams <- function(txt) {
    .l <- grep("^\\s*params?\\(", strsplit(txt, "\n")[[1]], value = TRUE)
    if (length(.l) == 0L) {
      return(NULL)
    }
    .in <- sub("^\\s*params?\\((.*)\\)\\s*;?\\s*$", "\\1", .l[1])
    trimws(strsplit(.in, ",")[[1]])
  }

  .captureModels <- function(model, ctl, est = "focei") {
    if (est == "focei") {
      .ui <- rxode2::.copyUi(rxode2::rxode2(model))
      assign("control", ctl, envir = .ui)
      # a model kept from an earlier fit is not built (and not captured): drop the bundles on disk (the fit's digest
      # need not be this ui's) and the session's models
      unlink(list.files(dirname(.ui$foceiModelCache), "^focei-.*[.]rds$", full.names = TRUE))
      for (.cache in list(.foceiAnalyticAugCache, .foceiLazySetCache)) {
        rm(list = ls(.cache, all.names = TRUE), envir = .cache)
      }
    }
    .caps <- list()
    .orig <- .nlmixr2estRxode2
    local_mocked_bindings(.nlmixr2estRxode2 = function(model, ...) {
      .m <- .orig(model, ...)
      # the compiled model's own text: .nlmixr2estRxode2() may add to the declaration
      .txt <- rxode2::rxNorm(.m)
      .caps[[length(.caps) + 1L]] <<- list(txt = .txt, params = rxode2::rxModelVars(.m)$params)
      .m
    })
    .fit <- suppressMessages(suppressWarnings(nlmixr2(model, nlmixr2data::theo_sd, est, ctl)))
    expect_s3_class(.fit, "nlmixr2FitCore")
    .caps
  }

  .checkModels <- function(caps, info) {
    expect_gt(length(caps), 0L)
    for (.i in seq_along(caps)) {
      .c <- caps[[.i]]
      .d <- .declaredParams(.c$txt)
      .lab <- paste0(info, " model ", .i, ": ", paste(.c$params, collapse = ","))
      expect_false(is.null(.d), info = .lab)
      # the declared parameters lead, in the declared order
      expect_equal(.c$params[seq_along(.d)], .d, info = .lab)
      if ("DV" %in% .c$params) {
        expect_true("DV" %in% .d, info = .lab)
      }
    }
  }

  .ctl <- function(fast) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = fast,
      maxOuterIterations = 0L
    )
  }

  test_that("generated models declare their parameters, DV included (ll endpoint)", {
    skip_on_cran()
    withr::local_options(list(rxode2.optExprExpensive = TRUE))
    .m <- function() {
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
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dt(5)
      })
    }
    for (.fast in c(FALSE, TRUE)) {
      .caps <- .captureModels(.m, .ctl(.fast))
      .checkModels(.caps, paste0("dt fast=", .fast))
      if (.fast) {
        # the augmented outer-gradient model is among them
        expect_true(any(vapply(.caps, function(.c) grepl("rx_predf_", .c$txt, fixed = TRUE), logical(1))))
      }
    }
  })

  test_that("generated models declare their parameters (normal endpoint)", {
    skip_on_cran()
    withr::local_options(list(rxode2.optExprExpensive = TRUE))
    .m <- function() {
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
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    for (.fast in c(FALSE, TRUE)) {
      .checkModels(.captureModels(.m, .ctl(.fast)), paste0("add fast=", .fast))
    }
  })

  test_that("saem and nlm models declare their parameters, DV included", {
    skip_on_cran()
    withr::local_options(list(rxode2.optExprExpensive = TRUE))
    .m <- function() {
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
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dt(5)
      })
    }
    .checkModels(
      .captureModels(.m, saemControl(nBurn = 1, nEm = 1, print = 0, calcTables = FALSE), "saem"),
      "saem dt"
    )
    .p <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) + dt(5)
      })
    }
    .checkModels(
      .captureModels(.p, nlmControl(print = 0, calcTables = FALSE, covMethod = ""), "nlm"),
      "nlm dt"
    )
    # saemControl(nonMuThetaOpt="newton") compiles saem's model with exact
    # d(rx_pred_)/d(phi0) outputs
    .n <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .caps <- .captureModels(
      .n,
      saemControl(nBurn = 1, nEm = 1, print = 0, calcTables = FALSE, nonMuThetaOpt = "newton"),
      "saem"
    )
    expect_true(any(vapply(.caps, function(.c) grepl("rx_dpred_1_", .c$txt, fixed = TRUE), logical(1))))
    .checkModels(.caps, "saem newton")
  })

  test_that("the costate sweep's outer model of a linCmt() model declares its parameters", {
    skip_on_cran()
    skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "rxode2 or rxode2lincmt without the costate sweep")
    withr::local_options(list(rxode2.optExprExpensive = TRUE))
    .m <- function() {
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
        cp <- linCmt()
        cp ~ add(add.sd)
      })
    }
    .ctl <- foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = TRUE,
      maxOuterIterations = 0L
    )
    .caps <- .captureModels(.m, .ctl)
    expect_true(any(vapply(.caps, function(.c) grepl("rx_lcSl1_", .c$txt, fixed = TRUE), logical(1))))
    .checkModels(.caps, "linCmt adjoint")
  })
})
