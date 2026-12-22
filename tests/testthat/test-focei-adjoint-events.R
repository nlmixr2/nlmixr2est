nmTest({
  # adjointGrad = TRUE with replace (EVID 5), multiply (EVID 6), compartment-off and EVID 7 records: with an rxode2 that
  # jumps the tangent states at them (`tanJump`) FOCEi serves them, and the adjoint gradient is the forward one.  The
  # Laplace adjoint model has no such jumps and declines them.
  .skip <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not(.foceiAdjointDoseCaps()[["tanJump"]], "this rxode2 does not jump the adjoint's tangent states")
  }
  .mk <- function(lag, mod = NULL) {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tka <- log(1.5); tcl <- log(2.7); tv <- log(31.5); eta.cl ~ 0.3; eta.v ~ 0.1\n",
        if (lag) {
          " tlag <- log(0.7); eta.lag ~ 0.05\n"
        } else if (!is.null(mod)) {
          " tlag <- log(0.7)\n"
        } else {
          ""
        },
        " add.sd <- 0.7; prop.sd <- 0.1 })\n model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
        " d/dt(depot) <- -ka * depot\n d/dt(center) <- ka * depot - cl / v * center\n",
        if (lag) {
          " alag(depot) <- exp(tlag + eta.lag)\n"
        } else if (!is.null(mod)) {
          paste0(" ", mod, "\n")
        } else {
          ""
        },
        " cp <- center / v; cp ~ add(add.sd) + prop(prop.sd) })\n}"
      )
    ))
  }
  .theo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d <- .d[.d$ID <= 4, c("ID", "TIME", "DV", "AMT", "EVID", "CMT")]
    .d$CMT <- ifelse(.d$EVID == 1, "depot", "center")
    .d$RATE <- 0
    .d
  }
  # one record per subject; at a tie it goes after the data's records (`first`: before them)
  .add <- function(d, time, evid, amt, cmt, rate = 0, first = FALSE) {
    .r <- d[!duplicated(d$ID), ]
    .r$TIME <- time
    .r$EVID <- evid
    .r$AMT <- amt
    .r$CMT <- cmt
    .r$RATE <- rate
    .r$DV <- NA_real_
    .o <- c(rep(1, nrow(d)), rep(if (first) 0 else 2, nrow(.r)))
    .x <- rbind(d, .r)
    .x[order(.x$ID, .x$TIME, .o), ]
  }
  # a constant-rate infusion into center, running from 2 to 7
  .inf <- function() .add(.theo(), 2, 1L, 200, "center", rate = 40)
  .data <- list(
    replaceFirst = function() .add(.theo(), 0, 5L, 2, "center", first = TRUE),
    replaceObs = function() .add(.theo(), .theo()$TIME[6], 5L, 3, "center"),
    multiplyObs = function() .add(.theo(), .theo()$TIME[6], 6L, 0.5, "center"),
    replaceUnderLag = function() .add(.theo(), 0.3, 5L, 50, "depot"),
    multiplyDose = function() .add(.theo(), 1, 6L, 0.5, "depot"),
    replaceInfusion = function() .add(.inf(), 4.5, 5L, 4, "center"),
    multiplyInfusion = function() .add(.inf(), 4.5, 6L, 0.3, "center"),
    offInfusion = function() .add(.add(.inf(), 4.5, 1L, 0, "-center"), 8, 1L, 100, "center"),
    offDose = function() .add(.add(.theo(), 1, 1L, 0, "-depot"), 6, 1L, 100, "depot"),
    evid7 = function() .add(.theo(), 3, 7L, 50, "depot")
  )
  .grad <- function(mod, dat, adj, method = "liblsoda", est = "focei", cores = 1L, th = NULL) {
    .msg <- character(0)
    .ui <- if (is.null(th)) mod else rxode2::ini(mod, th)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        .ui,
        dat,
        est,
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          outerOpt = "nlminb",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = 500L,
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, method = method, cores = cores, maxsteps = 500000L)
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  .check <- function(mod, dat, ...) {
    .a <- .grad(mod, dat, TRUE, ...)
    .f <- .grad(mod, dat, FALSE, ...)
    expect_false(any(grepl("adjointGrad:", .a$msg, fixed = TRUE)))
    expect_true(isTRUE(.a$fit$env$nAdjSeeded > 0L))
    .g1 <- .foceiGradDirect(.a$fit)
    .g0 <- .foceiGradDirect(.f$fit)
    expect_lt(max(abs(.g1 - .g0)) / max(abs(.g0)), 1e-5)
    expect_equal(.a$fit$objf, .f$fit$objf, tolerance = 1e-7)
    invisible(.g1)
  }

  test_that("replace, multiply, compartment-off and EVID 7 records are served with the forward gradient", {
    .skip()
    .m <- .mk(FALSE)
    for (.n in names(.data)) {
      .check(.m, .data[[.n]]())
    }
  })
  test_that("the same records with a lagged dose", {
    .skip()
    .m <- .mk(TRUE)
    for (.n in c("replaceObs", "multiplyObs")) {
      .check(.m, .data[[.n]]())
    }
  })
  test_that("a fixed lag or bioavailability with these records, and two threads", {
    .skip()
    .m <- .mk(FALSE)
    for (.fix in list(.mk(FALSE, "alag(depot) <- exp(tlag)"), .mk(FALSE, "f(depot) <- exp(tlag)"))) {
      .check(.fix, .data$replaceUnderLag())
      .check(.fix, .data$multiplyDose())
    }
    .check(.m, .data$offInfusion(), cores = 2L)
  })
  test_that("an eta in the lag of a replaced compartment is served", {
    .skip()
    .check(.mk(TRUE), .data$multiplyDose())
  })
  test_that("data without a CMT column keep the adjoint with an eta in a lag", {
    .skip()
    .d <- .theo()
    .d$CMT <- NULL
    .check(.mk(TRUE), .d)
  })
  test_that("the Laplace adjoint declines these records and keeps the forward gradient", {
    .skip()
    .a <- .grad(.mk(FALSE), .data$multiplyObs(), TRUE, est = "laplace")
    expect_true(any(grepl("replace, multiply, compartment-off", .a$msg, fixed = TRUE)))
    expect_equal(.a$fit$env$nAdjSeeded, 0L)
  })
  test_that("the adjoint gradient is the central difference of the objective at a replace record", {
    .skip()
    .m <- .mk(FALSE)
    .d <- .data$replaceInfusion()
    .g <- .check(.m, .d)
    .h <- 1e-4
    .fd <- vapply(
      c(tka = log(1.5), tcl = log(2.7), tv = log(31.5)),
      function(.v) .v,
      numeric(1)
    )
    for (.n in names(.fd)) {
      .up <- eval(str2lang(sprintf("rxode2::ini(.m, %s <- %.17g)", .n, .fd[[.n]] + .h)))
      .dn <- eval(str2lang(sprintf("rxode2::ini(.m, %s <- %.17g)", .n, .fd[[.n]] - .h)))
      .d1 <- (.grad(.up, .d, TRUE)$fit$objf - .grad(.dn, .d, TRUE)$fit$objf) / (2 * .h)
      expect_equal(unname(.g[seq_along(.fd)][match(.n, names(.fd))]), .d1, tolerance = 1e-4)
    }
  })
})
