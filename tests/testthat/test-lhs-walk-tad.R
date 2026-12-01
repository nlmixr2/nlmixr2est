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

# a dose, an EVID 3 reset and a second dose; the columns hold what rxSolve()
# gives tad(), tlast() and dosenum()
.tadResetData <- function() {
  set.seed(1626)
  .d <- do.call(
    rbind,
    lapply(1:10, function(id) {
      data.frame(
        id = id,
        time = c(0, 1, 4, 10, 10, 11, 14),
        evid = c(1, 0, 0, 3, 1, 0, 0),
        amt = c(320, 0, 0, 0, 320, 0, 0),
        dv = c(NA, 5, 6, NA, NA, 5, 6) + stats::rnorm(7) / 3
      )
    })
  )
  .r <- rxode2::rxSolve(
    rxode2::rxode2({
      d / dt(depot) <- -depot
      a <- tad()
      b <- dosenum()
      c <- tlast()
    }),
    .d,
    addDosing = NA,
    returnType = "data.frame"
  )
  .d$tadc <- .r$a
  .d$dnum <- .r$b
  .d$tlastc <- .r$c
  .d
}

.tadFit <- function(data, est, control, eta = TRUE, d = .tadData()) {
  suppressWarnings(suppressMessages(nlmixr2(.tadMod(data, eta), d, est, control = control)))
}

nmTest({
  test_that("a model reading tad()/tlast()/dosenum() fits as one reading data columns", {
    .ests <- list(
      list("focei", foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L), "focei"),
      list("foce", foceControl(print = 0, covMethod = "", maxOuterIterations = 2L), "foce"),
      # the second iteration walks the observations alone for its inner Hessian
      list("foceif", foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L), "foceif"),
      list(
        "focei",
        foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L, fast = TRUE, innerHessian = "conditional"),
        "focei conditional"
      ),
      list("saem", saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, seed = 42, covMethod = ""), "saem")
    )
    for (.e in .ests) {
      .col <- .tadFit(TRUE, .e[[1]], .e[[2]])
      .fn <- .tadFit(FALSE, .e[[1]], .e[[2]])
      expect_true(is.finite(.fn$objf), label = .e[[3]])
      expect_equal(.fn$objf, .col$objf, tolerance = 1e-8, label = .e[[3]])
      expect_equal(.fn$theta, .col$theta, tolerance = 1e-8, label = .e[[3]])
      expect_equal(.fn$IPRED, .col$IPRED, tolerance = 1e-8, label = .e[[3]])
    }
    # nlm fits a model without etas
    .col <- .tadFit(TRUE, "nlm", list(print = 0, covMethod = ""), eta = FALSE)
    .fn <- .tadFit(FALSE, "nlm", list(print = 0, covMethod = ""), eta = FALSE)
    expect_equal(.fn$objf, .col$objf, tolerance = 1e-8)
    expect_equal(.fn$theta, .col$theta, tolerance = 1e-8)
  })

  test_that("tad()/tlast()/dosenum() after an EVID 3 reset match rxSolve()", {
    .d <- .tadResetData()
    .ests <- list(
      list("focei", foceiControl(print = 0, covMethod = "", maxOuterIterations = 2L)),
      list("saem", saemControl(print = 0, nBurn = 5, nEm = 5, nmc = 1, seed = 42, covMethod = ""))
    )
    for (.e in .ests) {
      .col <- .tadFit(TRUE, .e[[1]], .e[[2]], d = .d)
      .fn <- .tadFit(FALSE, .e[[1]], .e[[2]], d = .d)
      expect_equal(.fn$objf, .col$objf, tolerance = 1e-8, label = .e[[1]])
      expect_equal(.fn$IPRED, .col$IPRED, tolerance = 1e-8, label = .e[[1]])
    }
  })
})
