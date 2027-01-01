nmTest({
  test_that("covMethod='analytic' of a Gaussian Laplace fit is not the FOCEi information", {
    mod <- function() {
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
    ctl <- function(covMethod) {
      laplaceControl(print = 0L, fast = TRUE, calcTables = FALSE, covMethod = covMethod)
    }
    fa <- .nlmixr(mod, nlmixr2data::theo_sd, "laplace", control = ctl("analytic"))
    fr <- .nlmixr(mod, nlmixr2data::theo_sd, "laplace", control = ctl("r"))
    expect_match(paste(fa$runInfo, collapse = "\n"), "\"analytic\" not usable (the exact Laplace Hessian", fixed = TRUE)
    # the fallback is the finite-difference "r,s": the theta SEs are near those of "r"
    expect_equal(sqrt(diag(fa$cov))[1:3], sqrt(diag(fr$cov))[1:3], tolerance = 0.3)
    expect_error(setCov(fr, "analytic"), "the exact Laplace Hessian", fixed = TRUE)
  })

  test_that("setCov() names a non-normal endpoint beside a normal one", {
    mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
        cnt ~ pois(cp)
      })
    }
    d <- nlmixr2data::theo_sd
    obs <- d[d$EVID == 0, ]
    obs$DV <- round(obs$DV)
    d$dvid <- "cp"
    obs$dvid <- "cnt"
    d <- rbind(d, obs)
    d$CMT <- NULL
    d <- d[order(d$ID, d$TIME, -d$EVID), ]
    f <- .nlmixr(mod, d, "focei", control = foceiControl(print = 0L, calcTables = FALSE, covMethod = "r"))
    expect_error(setCov(f, "analytic"), "a non-normal likelihood endpoint", fixed = TRUE)
  })

  test_that("setCov(\"analytic\") declines a Laplace fit of a model with a fix()ed parameter", {
    mod <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- fix(0.7)
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(center) <- -cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    f <- .nlmixr(
      mod,
      nlmixr2data::theo_sd,
      "laplace",
      control = laplaceControl(print = 0L, calcTables = FALSE, covMethod = "", maxOuterIterations = 0L)
    )
    expect_error(setCov(f, "analytic"), "the exact Laplace Hessian", fixed = TRUE)
  })
})
