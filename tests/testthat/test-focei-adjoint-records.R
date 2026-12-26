nmTest({
  # foceiControl(adjointGrad = TRUE) on data with records that carry no observation value: EVID = 2 records and
  # observation records with a missing DV or MDV = 1.  They carry no information (a zero seed in the adjoint sweep), so the
  # gradient is the forward gradient and the gradient of the same data without those records.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not(.foceiHessianSweepEvents(), "this rxode2 has no event pair rows")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }

  .adjMod <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd)
    })
  }

  # theophylline with the observation records of `na` set to a missing DV (MDV = 1) and an EVID = 2 record inserted after
  # every record of `ev2`; both are indices into the observation records of the data
  .base <- function() {
    .d <- as.data.frame(nlmixr2data::theo_sd)
    .d <- .d[.d$ID %in% 1:6, ]
    .d$MDV <- 0L
    .d
  }
  .make <- function(ev2 = integer(0), na = integer(0), first = FALSE, last = FALSE) {
    .d <- .base()
    .o <- which(.d$EVID == 0)
    .e <- .d[.o[ev2], , drop = FALSE]
    if (nrow(.e) > 0L) {
      .e$EVID <- 2L
      .e$AMT <- 0
      .e$TIME <- .e$TIME + 0.05
      .e$DV <- NA_real_
      .e$MDV <- 1L
    }
    .n <- .d[.o[na], , drop = FALSE]
    .d$DV[.o[na]] <- NA_real_
    .d$MDV[.o[na]] <- 1L
    .x <- .d[0, , drop = FALSE]
    if (first) {
      # an EVID = 2 record before the first dose of each subject (the dose is at time 0)
      .f <- .d[!duplicated(.d$ID), , drop = FALSE]
      .f$EVID <- 2L
      .f$AMT <- 0
      .f$DV <- NA_real_
      .f$MDV <- 1L
      .f$TIME <- -0.5
      .x <- rbind(.x, .f)
    }
    if (last) {
      .l <- .d[!duplicated(.d$ID, fromLast = TRUE), , drop = FALSE]
      .l$EVID <- 2L
      .l$AMT <- 0
      .l$DV <- NA_real_
      .l$MDV <- 1L
      .l$TIME <- .l$TIME + 3
      .x <- rbind(.x, .l)
    }
    .d <- rbind(.d, .e, .x)
    .d <- .d[order(.d$ID, .d$TIME, -.d$EVID), ]
    rownames(.d) <- NULL
    .d
  }
  # the same data without the records that carry no value
  .strip <- function(d) {
    d <- d[d$EVID != 2L & !(d$EVID == 0L & d$MDV == 1L), , drop = FALSE]
    rownames(d) <- NULL
    d
  }
  .ctl <- function(adj, iter = 0L, interaction = TRUE, cores = 1L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      interaction = interaction,
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = iter,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores),
      ...
    )
  }
  .fitMsg <- function(d, ctl) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(.adjMod, d, "focei", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  .rel <- function(a, b) max(abs(a - b)) / max(abs(b))

  .cases <- list(
    ev2 = list(ev2 = c(3L, 8L, 14L, 20L, 30L)),
    na = list(na = c(2L, 9L, 15L, 31L)),
    both = list(ev2 = c(4L, 11L, 25L), na = c(2L, 17L, 33L)),
    ends = list(first = TRUE, last = TRUE, na = c(5L))
  )

  for (.nm in names(.cases)) {
    for (.int in c(TRUE, FALSE)) {
      test_that(
        paste0(
          "the adjoint gradient of data with records without a value (",
          .nm,
          ", ",
          if (.int) "FOCEI" else "FOCE",
          ") is the forward gradient and that of the data without them"
        ),
        {
          .skipAdj()
          .d <- do.call(.make, .cases[[.nm]])
          expect_true(any(.d$EVID == 2L | .d$MDV == 1L))
          .r <- .fitMsg(.d, .ctl(TRUE, interaction = .int))
          expect_false(any(grepl("not covered|starts again|declined", .r$msg)), info = paste(.r$msg, collapse = "\n"))
          .g1 <- .foceiGradDirect(.r$fit)
          expect_false(is.null(.g1))
          expect_equal(.r$fit$env$nOuterFdInd, 0L)
          .f0 <- suppressMessages(suppressWarnings(nlmixr2(
            .adjMod,
            .d,
            "focei",
            .ctl(FALSE, interaction = .int, etaPolish = "none")
          )))
          .g0 <- .foceiGradDirect(.f0)
          expect_lt(.rel(.g1, .g0), 5e-9)
          .f2 <- suppressMessages(suppressWarnings(nlmixr2(
            .adjMod,
            .strip(.d),
            "focei",
            .ctl(TRUE, interaction = .int)
          )))
          .g2 <- .foceiGradDirect(.f2)
          expect_lt(.rel(.g1, .g2), 2e-6)
        }
      )
    }
  }

  test_that("a subject with only records without a value after its dose", {
    .skipAdj()
    .d <- .make()
    .o <- which(.d$ID == 6 & .d$EVID == 0)
    .d$DV[.o] <- NA_real_
    .d$MDV[.o] <- 1L
    .r <- .fitMsg(.d, .ctl(TRUE))
    expect_false(any(grepl("not covered|starts again|declined", .r$msg)), info = paste(.r$msg, collapse = "\n"))
    .g1 <- .foceiGradDirect(.r$fit)
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(.adjMod, .d, "focei", .ctl(FALSE, etaPolish = "none"))))
    expect_lt(.rel(.g1, .foceiGradDirect(.f0)), 5e-9)
  })

  test_that("the gradient is the same on 1 and 4 threads", {
    .skipAdj()
    .d <- do.call(.make, .cases$both)
    expect_identical(
      .foceiGradDirect(.fitMsg(.d, .ctl(TRUE, cores = 1L))$fit),
      .foceiGradDirect(.fitMsg(.d, .ctl(TRUE, cores = 4L))$fit)
    )
  })

  test_that("a fit takes the adjoint route and ends at the forward optimum", {
    .skipAdj()
    .d <- do.call(.make, .cases$both)
    .f1 <- .fitMsg(.d, .ctl(TRUE, iter = 40L))$fit
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(
      .adjMod,
      .d,
      "focei",
      .ctl(FALSE, iter = 40L, etaPolish = "none")
    )))
    expect_gt(.f1$env$nAdjSeeded, 0L)
    expect_equal(.f1$objf, .f0$objf, tolerance = 1e-5)
    expect_equal(.f1$theta, .f0$theta, tolerance = 1e-3)
  })

  test_that("a dose-like record (replace): the adjoint gradient is the forward one", {
    .skipAdj()
    skip_if_not(.foceiAdjointTanJump(), "this rxode2 does not move the tangent states at a dose")
    .d <- .make()
    # a classic EVID of the 40000s: the dose replaces the amount of the compartment, and its tangents with it
    .d$EVID[which(.d$EVID > 100)[1]] <- 40101L
    .r <- .fitMsg(.d, .ctl(TRUE))
    expect_false(any(grepl("not covered|starts again|declined", .r$msg)), info = paste(.r$msg, collapse = "\n"))
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    .g1 <- .foceiGradDirect(.r$fit)
    .f0 <- suppressMessages(suppressWarnings(nlmixr2(.adjMod, .d, "focei", .ctl(FALSE, etaPolish = "none"))))
    expect_lt(.rel(.g1, .foceiGradDirect(.f0)), 1e-6)
  })
})
