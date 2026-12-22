nmTest({
  # The Laplace sweep Hessian (options(nlmixr2est.outerHessianSweep = TRUE)) of censored (M3 / M4) observations
  # of transformed Gaussian, t and Cauchy endpoints (#1871): the censored density of the transformed prediction,
  # observation and limit, to the fourth order.  Reference: Richardson central differences of the forward exact
  # gradient (helper-laplace-sweep-probe.R); every test asserts that the sweep ran.
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  .m <- function(err, extra = NULL, two = NULL) {
    f <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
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
    # extra ini() lines (a fixed t df or lambda, a second endpoint's parameter)
    body(f)[[2]][[2]] <- as.call(c(as.list(body(f)[[2]][[2]]), extra))
    if (!is.null(two)) {
      .b <- as.list(body(f)[[3]][[2]])
      body(f)[[3]][[2]] <- as.call(c(.b[-length(.b)], list(quote(cnt <- 2 * cp), .b[[length(.b)]], two)))
    }
    f
  }
  # censored below 1.5: M4 (a limit) for the subjects with an even number, M3 for the others
  .cens <- function(d) {
    d$CENS <- as.integer(d$EVID == 0 & d$DV < 1.5)
    d$DV[d$CENS == 1L] <- 1.5
    d$LIMIT <- ifelse(d$CENS == 1L & as.integer(d$ID) %% 2L == 0L, 0.01, NA_real_)
    d
  }
  # two endpoints, `cp` and `cnt`, observed at every sampling time
  .dMulti <- function() {
    d <- nlmixr2data::theo_sd
    d$CMT <- ifelse(d$EVID == 0, "cp", "depot")
    o <- d[d$EVID == 0, ]
    o$CMT <- "cnt"
    o$DV <- round(2 * o$DV)
    o$TIME <- o$TIME + 0.01
    d <- rbind(d, o)
    .cens(d[order(d$ID, d$TIME), ])
  }
  .ok <- function(r, tol) {
    expect_true(is.matrix(r$h) && all(is.finite(r$h)))
    expect_gte(r$n, 1L)
    expect_lt(.lapSweepRel(r$h, r$fd), tol)
  }
  .on <- function() withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep())

  test_that("Laplace sweep Hessian: censored lnorm and Box-Cox endpoints", {
    skip_if_not(.on())
    .d <- .cens(nlmixr2data::theo_sd)
    .ok(.lapSweepProbe(.m(quote(cp ~ lnorm(add.sd))), .d), 1e-5)
    .ok(.lapSweepProbe(.m(quote(cp ~ add(add.sd) + boxCox(lam)), list(quote(lam <- fix(0.5)))), .d), 2e-5)
  })

  test_that("Laplace sweep Hessian: censored t and Cauchy endpoints", {
    skip_if_not(.on())
    .d <- .cens(nlmixr2data::theo_sd)
    # (a censored heavy-tailed row's inner Hessian is differenced in the objective: the gradient's differences are
    # noisy below a step of 3e-3)
    .ok(.lapSweepProbe(.m(quote(cp ~ add(add.sd) + dt(nu)), list(quote(nu <- fix(5)))), .d, step = 3e-3), 2e-5)
    .ok(.lapSweepProbe(.m(quote(cp ~ add(add.sd) + dcauchy())), .d, step = 3e-3), 1e-3)
  })

  test_that("Laplace sweep Hessian: censored t beside lnorm, and a Poisson endpoint's rows stay uncensored", {
    skip_if_not(.on())
    .ok(
      .lapSweepProbe(
        .m(quote(cp ~ add(add.sd) + dt(nu)), list(quote(nu <- fix(5)), quote(sd2 <- 0.3)), quote(cnt ~ lnorm(sd2))),
        .dMulti(),
        step = 3e-3
      ),
      2e-5
    )
    .ok(
      .lapSweepProbe(
        .m(quote(cp ~ add(add.sd)), list(quote(sd2 <- 0.3)), quote(cnt ~ pois(cnt * exp(sd2)))),
        .dMulti()
      ),
      2e-5
    )
  })

  test_that("Laplace sweep Hessian: M4 rows far in either tail (#2338)", {
    skip_if_not(.on())
    # one row far above its interval (both cdfs near 0), one far below it (both near 1)
    .d <- .cens(nlmixr2data::theo_sd)
    .far <- function(id, dv, lim) {
      i <- which(.d$ID == id & .d$EVID == 0 & .d$TIME > 3 & .d$TIME < 6)[1]
      .d$CENS[i] <<- 1L
      .d$DV[i] <<- dv
      .d$LIMIT[i] <<- lim
    }
    .far(1, 1, 0.5)
    # (narrow enough that the interval, not only its near bound, has curvature)
    .far(2, 310, 300)
    .ok(.lapSweepProbe(.m(quote(cp ~ lnorm(add.sd))), .d), 1e-4)
    .far(2, 12.02, 12)
    .ok(.lapSweepProbe(.m(quote(cp ~ add(add.sd))), .d), 1e-4)
  })
})
