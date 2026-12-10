# A model reading tad(), tlast() or dosenum() fits exactly as the model reading
# the same values from data columns: each estimator's walk over the records
# replays the doses before calc_lhs, as rxode2's output does (#1626).

# a one-compartment model with an offset read from the dose-tracking
# functions, or from the data's `tadc`/`tlastc`/`dnum` columns
.tadMod <- function(data, eta = TRUE) {
  .off <- if (data) {
    "0.05 * tadc + 0.02 * tlastc + 0.1 * dnum"
  } else {
    "0.05 * tad() + 0.02 * tlast() + 0.1 * dosenum()"
  }
  eval(parse(
    text = sprintf(
      "function() {
        ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %s add.sd <- 0.7 })
        model({
          ka <- exp(tka)
          cl <- exp(tcl%s)
          v <- exp(tv)
          d/dt(depot) <- -ka * depot
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v + %s
          cp ~ add(add.sd)
        })
      }",
      if (eta) "eta.cl ~ 0.1;" else "",
      if (eta) " + eta.cl" else "",
      .off
    )
  ))
}

# two doses per subject, every observation after the first one
.tadData <- function() {
  set.seed(1626)
  .d <- do.call(
    rbind,
    lapply(1:12, function(id) {
      .obs <- c(1, 4, 12, 25, 28, 36)
      rbind(
        data.frame(id = id, time = c(0, 24), amt = 320, evid = 1L, dv = NA_real_),
        data.frame(id = id, time = .obs, amt = 0, evid = 0L, dv = 5 + stats::rnorm(length(.obs)))
      )
    })
  )
  .d <- .d[order(.d$id, .d$time, -.d$evid), ]
  .last <- ifelse(.d$time >= 24, 24, 0)
  .d$tadc <- .d$time - .last
  .d$tlastc <- .last
  .d$dnum <- ifelse(.d$time >= 24, 2, 1)
  .d
}

# the columns hold what rxSolve() gives tad(), tlast() and dosenum()
.tadRefCols <- function(d) {
  .r <- rxode2::rxSolve(
    rxode2::rxode2({
      d / dt(depot) <- -depot
      a <- tad()
      b <- dosenum()
      c <- tlast()
    }),
    d,
    returnType = "data.frame"
  )
  .obs <- d$evid == 0
  d$tadc <- d$dnum <- d$tlastc <- 0
  d$tadc[.obs] <- .r$a
  d$dnum[.obs] <- .r$b
  d$tlastc[.obs] <- .r$c
  d
}

# a dose, an EVID 3 reset that restarts time, an observation and a second dose
.tadResetData <- function() {
  set.seed(1626)
  .tadRefCols(do.call(
    rbind,
    lapply(1:10, function(id) {
      data.frame(
        id = id,
        time = c(0, 1, 4, 0, 0.25, 0.5, 1, 4),
        evid = c(1, 0, 0, 3, 0, 1, 0, 0),
        amt = c(320, 0, 0, 0, 0, 320, 0, 0),
        dv = c(NA, 5, 6, NA, 0.5, NA, 5, 6) + stats::rnorm(8) / 3
      )
    })
  ))
}

# two 2-hour infusions, the second at 24
.tadInfData <- function() {
  set.seed(1626)
  .tadRefCols(do.call(
    rbind,
    lapply(1:10, function(id) {
      .obs <- c(1, 4, 12, 25, 28, 36)
      rbind(
        data.frame(id = id, time = c(0, 24), amt = 320, rate = 160, evid = 1L, dv = NA_real_),
        data.frame(id = id, time = .obs, amt = 0, rate = 0, evid = 0L, dv = 5 + stats::rnorm(length(.obs)))
      )
    })
  ))
}

# The two routes (tad() in the model, tad as a data column) solve the same ODE but not in the same
# order of operations, so their answers differ by the solver's own error.  At rxode2's default
# tolerances that error is 1e-8 to 3e-7 here; at 1e-12 it is 1e-14 (focei, nlm).  The saem fits keep
# a difference of 1e-7 to 2e-6 that the tolerance does not reduce: a seeded Monte Carlo path
# amplifies the rounding, so their comparisons use 1e-5.
.tadRx <- rxode2::rxControl(atol = 1e-12, rtol = 1e-12, maxsteps = 100000L)

.tadFit <- function(data, est, control, eta = TRUE, d = .tadData()) {
  suppressWarnings(suppressMessages(nlmixr2(.tadMod(data, eta), d, est, control = control)))
}

nmTest({
  test_that("a model reading tad()/tlast()/dosenum() fits as one reading data columns", {
    .ests <- list(
      list("focei", foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L, rxControl = .tadRx), "focei"),
      list("foce", foceControl(print = 0, covMethod = "", maxOuterIterations = 2L, rxControl = .tadRx), "foce"),
      # the second iteration walks the observations alone for its inner Hessian
      list("foceif", foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L, rxControl = .tadRx), "foceif"),
      list(
        "focei",
        foceiControl(
          print = 0,
          covMethod = "",
          maxOuterIterations = 2L,
          fast = TRUE,
          innerHessian = "conditional",
          rxControl = .tadRx
        ),
        "focei conditional"
      ),
      list(
        "saem",
        saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, seed = 42, covMethod = "", rxControl = .tadRx),
        "saem"
      )
    )
    for (.e in .ests) {
      .col <- .tadFit(TRUE, .e[[1]], .e[[2]])
      .fn <- .tadFit(FALSE, .e[[1]], .e[[2]])
      expect_true(is.finite(.fn$objf), label = .e[[3]])
      .tol <- if (.e[[1]] == "saem") 1e-5 else 1e-8
      expect_equal(.fn$objf, .col$objf, tolerance = .tol, label = .e[[3]])
      expect_equal(.fn$theta, .col$theta, tolerance = .tol, label = .e[[3]])
      expect_equal(.fn$IPRED, .col$IPRED, tolerance = .tol, label = .e[[3]])
    }
    # nlm fits a model without etas
    .col <- .tadFit(TRUE, "nlm", list(print = 0, covMethod = "", rxControl = .tadRx), eta = FALSE)
    .fn <- .tadFit(FALSE, "nlm", list(print = 0, covMethod = "", rxControl = .tadRx), eta = FALSE)
    expect_equal(.fn$objf, .col$objf, tolerance = 1e-8)
    expect_equal(.fn$theta, .col$theta, tolerance = 1e-8)
    # bobyqa's objective walks the pred model's records (nlmSolveFid); its
    # search is compared at the initial estimates, where it stays
    .ctl <- bobyqaControl(print = 0, covMethod = "", maxfun = 20, rhobeg = 1e-9, rhoend = 1e-10)
    .col <- .tadFit(TRUE, "bobyqa", .ctl, eta = FALSE)
    .fn <- .tadFit(FALSE, "bobyqa", .ctl, eta = FALSE)
    expect_equal(.fn$objf, .col$objf, tolerance = 1e-6)
  })

  test_that("tad()/tlast()/dosenum() after a reset or with infusions match rxSolve()", {
    .focei <- foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L, rxControl = .tadRx)
    .saem <- saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, seed = 42, covMethod = "", rxControl = .tadRx)
    # saem moves each reset episode to later times itself (.saemMonotonicResetTime)
    .cases <- list(
      list(.tadResetData(), "focei", .focei),
      list(.tadInfData(), "focei", .focei),
      list(.tadInfData(), "saem", .saem)
    )
    for (.c in .cases) {
      .col <- .tadFit(TRUE, .c[[2]], .c[[3]], d = .c[[1]])
      .fn <- .tadFit(FALSE, .c[[2]], .c[[3]], d = .c[[1]])
      expect_true(is.finite(.fn$objf), label = .c[[2]])
      .tol <- if (.c[[2]] == "saem") 1e-5 else 1e-8
      expect_equal(.fn$objf, .col$objf, tolerance = .tol, label = .c[[2]])
      expect_equal(.fn$IPRED, .col$IPRED, tolerance = .tol, label = .c[[2]])
    }
  })
})
