nmTest({
  # The Laplace sweep Hessian of a Yeo-Johnson endpoint with predictions at and on both sides of 0, where the
  # transform's third and fourth derivatives jump (#2336).  A prediction of exactly 0 before absorption has zero
  # sensitivities, so the subject stays in the sweep and its Hessian is exact.
  # Reference: helper-laplace-sweep-probe.R; every test asserts that the sweep ran.
  skip_on_cran()
  skip_if_not_installed("nlmixr2data")
  skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
  # predictions center / v - shift
  .m <- function(shift) {
    f <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.3
        lam <- fix(0.5)
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v - .shift
        cp ~ add(add.sd) + yeoJohnson(lam)
      })
    }
    body(f) <- eval(substitute(substitute(b, list(.shift = shift)), list(b = body(f))))
    f
  }
  # censored below 1.5 (before the shift): M4 for the subjects with an even number, M3 for the others
  .d <- function(shift, cens) {
    d <- nlmixr2data::theo_sd
    .obs <- d$EVID == 0
    if (cens) {
      d$CENS <- as.integer(.obs & d$DV < 1.5)
      d$DV[d$CENS == 1L] <- 1.5
      d$LIMIT <- ifelse(d$CENS == 1L & as.integer(d$ID) %% 2L == 0L, 0.01 - shift, NA_real_)
    }
    d$DV[.obs] <- d$DV[.obs] - shift
    d
  }
  .ok <- function(shift, cens, tol) {
    r <- .lapSweepProbe(.m(shift), .d(shift, cens))
    expect_true(is.matrix(r$h) && all(is.finite(r$h)))
    expect_gte(r$n, 1L)
    expect_lt(.lapSweepRel(r$h, r$fd), tol)
  }

  test_that("Laplace sweep Hessian: Yeo-Johnson predictions of exactly 0", {
    .ok(0, FALSE, 1e-6)
    .ok(0, TRUE, 2e-5)
  })

  test_that("Laplace sweep Hessian: Yeo-Johnson predictions on both sides of 0", {
    .ok(3, FALSE, 1e-6)
    .ok(3, TRUE, 2e-5)
  })
})
