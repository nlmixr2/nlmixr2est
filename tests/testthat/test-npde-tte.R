nmTest({
  skip_on_cran()
  skip_if_not(.nlmixr2estRxode2HasTteSim(), "rxode2 without tte() simulation")
  .v <- .tteValidation()
  skip_if(is.null(.v), "tte validation scenarios not installed")

  # a scenario simulated afresh under its true model, as nlmixr2 data
  .npdeTteData <- function(name, seed) {
    .s <- .v$env$tteValidationScenarios(name)[[1]]
    .s$seed <- seed
    .d <- .v$env$tteValidationSimulate(.s)
    .ep <- .v$env$.tteEndpoints(.s)
    .doseCmt <- if (is.null(.s$doseCmt)) "central" else .s$doseCmt
    .out <- data.frame(
      id = .d$ID,
      time = .d$TIME,
      evid = .d$EVID,
      amt = .d$AMT,
      cmt = ifelse(.d$EVID == 1, .doseCmt, .ep[pmax(.d$DVID, 1L)]),
      dv = .d$DV
    )
    for (.c in .s$covariates) {
      .out[[.c]] <- .d[[.c]]
    }
    list(model = .s$model, data = .out)
  }

  # NPDE of a fit at the given model's values (no estimation)
  .npdeTteFit <- function(model, data, npdeTte = "empirical", nsim = 200) {
    .fit <- suppressMessages(suppressWarnings(
      nlmixr2(model, data, est = "focei", control = foceiControl(print = 0, maxOuterIterations = 0))
    ))
    suppressMessages(addNpde(.fit, table = tableControl(npdeTte = npdeTte, nsim = nsim)))
  }

  .expectStdNormal <- function(x, info) {
    expect_gt(length(x), 100)
    expect_lt(abs(mean(x)), 0.15, label = paste(info, "mean"))
    expect_lt(abs(stats::sd(x) - 1), 0.1, label = paste(info, "sd - 1"))
    expect_gt(suppressWarnings(stats::ks.test(x, "pnorm")$p.value), 0.01, label = paste(info, "KS p"))
  }

  test_that("single tte() event NPDE are N(0, 1) under the true model", {
    .s <- .npdeTteData("weibull", 7001L)
    for (.m in c("empirical", "smooth")) {
      .f <- .npdeTteFit(.s$model, .s$data, .m)
      .x <- .f$NPDE[!is.na(.f$NPDE)]
      expect_equal(length(.x), 400L)
      .expectStdNormal(.x, paste("weibull", .m))
      expect_true(all(is.finite(.f$EPRED) | is.na(.f$EPRED)))
    }
  })

  test_that("a misspecified tte() model is rejected", {
    .s <- .npdeTteData("weibull", 7001L)
    .mis <- .s$model |> ini(lsc = log(20))
    .f <- .npdeTteFit(.mis, .s$data)
    .x <- .f$NPDE[!is.na(.f$NPDE)]
    expect_lt(suppressWarnings(stats::ks.test(.x, "pnorm")$p.value), 1e-4)
  })

  test_that("repeated tte() events are scored given the earlier ones", {
    .s <- .npdeTteData("rtte", 7002L)
    .f <- .npdeTteFit(.s$model, .s$data)
    .x <- .f$NPDE[!is.na(.f$NPDE)]
    # more scores than subjects: every event past the first is scored too
    expect_gt(length(.x), length(unique(.s$data$id)))
    .expectStdNormal(.x, "rtte")
    expect_equal(.f$NPD, .f$NPDE)
  })

  test_that("interval-censored and late-entry tte() endpoints are calibrated", {
    for (.n in c("interval", "lateEntry")) {
      .s <- .npdeTteData(.n, 7003L)
      .f <- .npdeTteFit(.s$model, .s$data)
      .expectStdNormal(.f$NPDE[!is.na(.f$NPDE)], .n)
    }
  })

  test_that("a joint PK and tte() model scores both endpoints from one simulation", {
    .s <- .npdeTteData("pkJoint", 7004L)
    .n <- 0L
    trace("vpcSim", function() .n <<- .n + 1L, print = FALSE, where = asNamespace("nlmixr2est"))
    on.exit(untrace("vpcSim", where = asNamespace("nlmixr2est")), add = TRUE)
    .f <- .npdeTteFit(.s$model, .s$data)
    expect_equal(.n, 1L)
    .tte <- .s$data$cmt[.s$data$evid == 0] == "ev"
    expect_equal(length(.tte), nrow(.f))
    .expectStdNormal(.f$NPDE[.tte & !is.na(.f$NPDE)], "pkJoint tte")
    .expectStdNormal(.f$NPDE[!.tte], "pkJoint PK")
  })

  test_that("origin = TRUE, a factor cmt and unsorted subjects are handled", {
    .s <- .npdeTteData("pkJoint", 7007L)
    .d <- .s$data
    .obs <- .d[.d$evid == 0, ]
    .f <- .npdeTteFit(.s$model, .d)
    # a factor cmt is the same data
    .dF <- .d
    .dF$cmt <- factor(.dF$cmt)
    expect_equal(.npdeTteFit(.s$model, .dF)$NPDE, .f$NPDE)
    # subjects out of order keep each PK record's NPDE
    .dU <- do.call(rbind, lapply(rev(unique(.d$id)), function(.i) .d[.d$id == .i, ]))
    .fU <- .npdeTteFit(.s$model, .dU)
    .oU <- .dU[.dU$evid == 0, ]
    expect_equal(
      .fU$NPDE[.oU$cmt != "ev"][order(.oU$id[.oU$cmt != "ev"], .oU$time[.oU$cmt != "ev"])],
      .f$NPDE[.obs$cmt != "ev"]
    )
    # origin = TRUE: no start record, the window opens at the dose
    .mo <- .s$model |> model(ev ~ tte(haz, origin = TRUE))
    .dO <- .d[!(.d$cmt == "ev" & .d$time == 0 & .d$evid == 0), ]
    .fO <- .npdeTteFit(.mo, .dO)
    .oO <- .dO[.dO$evid == 0, ]
    .expectStdNormal(.fO$NPDE[.oO$cmt == "ev" & !is.na(.fO$NPDE)], "origin")
  })

  test_that("a dropout endpoint beside a PK endpoint keeps the PK NPDE", {
    .s <- .npdeTteData("pkJoint", 7008L)
    .md <- .s$model |> model(drop ~ tte(exp(log(0.001)), maxEventNumber = 1, dropout = TRUE), append = TRUE)
    .d <- .s$data
    .st <- .d[.d$cmt == "ev", ]
    .st$cmt <- "drop"
    .st$dv <- 0
    .d <- rbind(.d, .st)
    .d <- .d[order(.d$id, .d$time, .d$evid != 1), ]
    .f <- .npdeTteFit(.md, .d)
    .obs <- .d[.d$evid == 0, ]
    .expectStdNormal(.f$NPDE[!(.obs$cmt %in% c("ev", "drop"))], "PK beside dropout")
    expect_gt(sum(!is.na(.f$NPDE[.obs$cmt == "ev"])), 100)
  })

  test_that("an endpoint censored by another's dropout is calibrated", {
    .s <- .npdeTteData("dropout", 7005L)
    .f <- .npdeTteFit(.s$model, .s$data, "smooth")
    .x <- .f$NPDE[!is.na(.f$NPDE)]
    expect_equal(length(.x), 800L)
    .expectStdNormal(.x, "dropout")
  })

  test_that("a hazard using the event history falls back to empirical", {
    .s <- .npdeTteData("gapTime", 7006L)
    expect_warning(
      .f <- .npdeTteFit(.s$model, .s$data, "smooth"),
      "event history"
    )
    # only the first event is scored
    expect_equal(sum(!is.na(.f$NPDE)), length(unique(.s$data$id)))
  })
})
