nmTest({
  # A censored (M2/M3/M4) row of a fast = TRUE Laplace / ll() fit takes its derivatives from the
  # censored normal log-density in the prediction and variance the outer model carries (#1902).
  .m <- function(err) {
    f <- function() {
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
        .err
      })
    }
    body(f) <- eval(substitute(substitute(b, list(.err = err)), list(b = body(f))))
    f
  }
  .d3 <- function() {
    d <- nlmixr2data::theo_sd
    d$CENS <- ifelse(d$EVID == 0 & d$DV < 3, 1L, 0L)
    d$DV[d$CENS == 1] <- 3
    d
  }
  .fit <- function(m, d, est = "laplace") {
    ctl <- if (est == "laplace") laplaceControl else foceiControl
    suppressMessages(suppressWarnings(nlmixr2(
      m,
      d,
      est,
      ctl(print = 0L, covMethod = "", maxOuterIterations = 0L, calcTables = FALSE, fast = TRUE)
    )))
  }
  # the analytic gradient against central differences of the objective (etas re-optimized)
  .cmp <- function(m, d, omega = TRUE) {
    f <- .fit(m, d)
    expect_length(f$env$.foceiGradPooledSetup$cols$lap$cens, 2L)
    th <- f$theta * 1.02
    om <- f$omega * 1.1
    g <- nlmixr2ObjGrad(f, theta = th, omega = om)
    expect_gt(attr(g, "nAnalyticGradDirect"), 0L)
    .ob <- function(tp, op) nlmixr2ObjGrad(f, theta = tp, omega = op)$objective
    fd <- vapply(
      names(th),
      function(nm) {
        h <- 1e-4 * max(1, abs(th[[nm]]))
        tp <- th
        tp[[nm]] <- tp[[nm]] + h
        tm <- th
        tm[[nm]] <- tm[[nm]] - h
        (.ob(tp, om) - .ob(tm, om)) / (2 * h)
      },
      numeric(1)
    )
    if (omega) {
      fd <- c(
        fd,
        vapply(
          rownames(om),
          function(nm) {
            h <- 1e-4 * om[nm, nm]
            op <- om
            op[nm, nm] <- op[nm, nm] + h
            omm <- om
            omm[nm, nm] <- omm[nm, nm] - h
            (.ob(th, op) - .ob(th, omm)) / (2 * h)
          },
          numeric(1)
        )
      )
    }
    expect_equal(unname(g$gradient[names(fd)]), unname(fd), tolerance = 1e-3)
  }
  test_that("M3 censoring: the fast Laplace gradient is analytic and matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(.m(quote(cp ~ add(add.sd))), .d3())
  })
  test_that("M2 and M4 censoring with a proportional error", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    m <- .m(quote(cp ~ add(add.sd))) |>
      rxode2::model(cp ~ add(add.sd) + prop(prop.sd)) |>
      rxode2::ini(prop.sd = 0.1)
    d2 <- nlmixr2data::theo_sd
    d2$LIMIT <- ifelse(d2$EVID == 0, 0.5, NA)
    .cmp(m, d2, omega = FALSE)
    d4 <- .d3()
    d4$LIMIT <- ifelse(d4$CENS == 1, 0, NA)
    .cmp(m, d4, omega = FALSE)
  })
  test_that("an uncensored fit builds no censoring arguments", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    f <- .fit(.m(quote(cp ~ add(add.sd))), nlmixr2data::theo_sd)
    expect_null(f$env$.foceiGradPooledSetup$cols$lap$cens)
  })
  test_that("a censored t() endpoint still falls back to fast = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    f <- .fit(.m(quote(cp ~ add(add.sd) + dt(5))), .d3(), est = "focei")
    expect_false(isTRUE(f$control$fast))
  })
})
