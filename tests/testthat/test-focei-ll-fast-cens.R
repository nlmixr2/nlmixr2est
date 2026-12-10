nmTest({
  # A censored (M2/M3/M4) row of a fast = TRUE Laplace / ll() fit takes its derivatives from the
  # censored normal log-density in the prediction and variance the outer model carries (#1902).
  .m <- function(err, extra = NULL) {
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
    # extra ini() lines, e.g. a fixed t df
    body(f)[[2]][[2]] <- as.call(c(as.list(body(f)[[2]][[2]]), extra))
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
    # a fixed parameter (a t df) has no gradient
    fd <- fd[!is.na(g$gradient[names(fd)])]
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
  test_that("censored t() and cauchy() endpoints: the fast Laplace gradient is analytic (#1911)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(.m(quote(cp ~ add(add.sd) + dt(nu)), list(quote(nu <- fix(5)))), .d3())
    .cmp(.m(quote(cp ~ add(add.sd) + dcauchy())), .d3())
  })
  test_that("censored transformed endpoints (lnorm, boxCox) are analytic too (#1911)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(.m(quote(cp ~ lnorm(add.sd))), .d3())
    .cmp(.m(quote(cp ~ add(add.sd) + boxCox(lam)), list(quote(lam <- fix(0.5)))), .d3(), omega = FALSE)
  })
  # two endpoints, `cp` and `cnt`, observed at every sampling time and censored below 3
  .m2 <- function(e1, e2, extra = NULL) {
    f <- .m(quote(cp ~ add(add.sd)), c(list(quote(sd2 <- 0.3)), extra))
    .b <- as.list(body(f)[[3]][[2]])
    body(f)[[3]][[2]] <- as.call(c(.b[-length(.b)], list(quote(cnt <- 2 * cp), e1, e2)))
    f
  }
  .dMulti <- function() {
    d <- nlmixr2data::theo_sd
    d$CMT <- ifelse(d$EVID == 0, "cp", "depot")
    o <- d[d$EVID == 0, ]
    o$CMT <- "cnt"
    o$DV <- round(2 * o$DV)
    o$TIME <- o$TIME + 0.01
    d <- rbind(d, o)
    d <- d[order(d$ID, d$TIME), ]
    d$CENS <- ifelse(d$EVID == 0 & d$DV < 3, 1L, 0L)
    d$DV[d$CENS == 1] <- 3
    d
  }
  test_that("censored multi-endpoint models: Gaussian with t, t with lnorm (#1911)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(
      .m2(quote(cp ~ add(add.sd)), quote(cnt ~ add(sd2) + dt(nu)), list(quote(nu <- fix(4)))),
      .dMulti(),
      omega = FALSE
    )
    .cmp(
      .m2(quote(cp ~ add(add.sd) + dt(nu)), quote(cnt ~ lnorm(sd2)), list(quote(nu <- fix(5)))),
      .dMulti(),
      omega = FALSE
    )
  })
  test_that("a t df modeled from an estimated theta builds no censoring arguments", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    m <- .m(quote(cp ~ add(add.sd) + dt(nu)), list(quote(tnu <- 1.6)))
    .b <- as.list(body(m)[[3]][[2]])
    body(m)[[3]][[2]] <- as.call(c(.b[-length(.b)], list(quote(nu <- exp(tnu)), .b[[length(.b)]])))
    # the censored rows' partials in (f, R) alone would miss d/d(tnu): no analytic gradient
    f <- .fit(m, .d3())
    expect_length(f$env$.foceiGradPooledSetup$cols$lap$cens, 0L)
  })
  test_that("a censored Gaussian endpoint beside a Poisson one: the Poisson rows stay uncensored (#1911)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .cmp(.m2(quote(cp ~ add(add.sd)), quote(cnt ~ pois(cnt * exp(sd2)))), .dMulti())
  })
  test_that("an estimated t df still falls back to fast = FALSE", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    f <- .fit(.m(quote(cp ~ add(add.sd) + dt(nu)), list(quote(nu <- 5))), .d3(), est = "focei")
    expect_false(isTRUE(f$control$fast))
  })
})
