nmTest({
  # the covariate steps from 1 to 5 at a record without a DV
  .d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        id = i,
        time = c(0, 1, 2, 3, 4, 6, 8),
        evid = c(1, 0, 0, 0, 0, 0, 0),
        amt = c(10, 0, 0, 0, 0, 0, 0),
        wt = c(1, 1, 1, 5, 5, 5, 1) + i / 10
      )
    })
  )
  .d$dv <- ifelse(.d$evid == 1, 0, 3 * exp(-0.05 * .d$wt * .d$time) + 0.1 * sin(.d$time * .d$id))
  .d$dv[.d$time == 3] <- NA

  test_that("the nlm family and nlme keep the covariates of a record without a DV", {
    .pop <- function() {
      ini({
        tv <- log(3)
        sd <- 0.3
      })
      model({
        v <- exp(tv)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .mix <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .fit <- function(mod, est, ctl) suppressWarnings(suppressMessages(nlmixr2(mod, .d, est, control = ctl)))
    .ref <- .fit(.pop, "focei", foceiControl(print = 0, covMethod = ""))
    for (.est in c("nlm", "nlminb", "bobyqa", "nls")) {
      .ctl <- switch(
        .est,
        nlm = nlmControl(print = 0),
        nlminb = nlminbControl(print = 0),
        bobyqa = bobyqaControl(print = 0),
        nls = nlsControl(print = 0)
      )
      .f <- .fit(.pop, .est, .ctl)
      expect_equal(.f$objf, .ref$objf, tolerance = 1e-3, info = .est)
      expect_equal(.f$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3, info = .est)
    }
    # no between-subject variability in the data
    .f <- .fit(.mix, "nlme", nlmeControl(verbose = FALSE, returnObject = TRUE))
    expect_equal(.f$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
  })

  test_that("nlm and nlme with mtime() and a subject without observations", {
    .pop <- function() {
      ini({
        tv <- log(3)
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .mix <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .d2 <- .d
    .d2$dv[.d2$id == 2 & .d2$evid == 0] <- NA
    .fit <- function(mod, est, ctl) suppressWarnings(suppressMessages(nlmixr2(mod, .d2, est, control = ctl)))
    .ref <- .fit(.pop, "focei", foceiControl(print = 0, covMethod = ""))
    .nlm <- .fit(.pop, "nlm", nlmControl(print = 0))
    .nlme <- .fit(.mix, "nlme", nlmeControl(verbose = FALSE, returnObject = TRUE))
    expect_equal(nrow(.nlm), 18L)
    expect_equal(nrow(.nlme), 18L)
    expect_equal(.nlm$objf, .ref$objf, tolerance = 1e-3)
    expect_equal(.nlm$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
    expect_equal(.nlme$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
  })

  test_that("augPred() of a model with mtime()", {
    .mod <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .f <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      .d,
      "focei",
      control = foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
    )))
    .a <- as.data.frame(augPred(.f))
    # the mtime() records of the solve are not predictions of an endpoint
    expect_equal(levels(.a$Endpoint), "central")
    expect_false(2.5 %in% .a$time)
    .a <- .a[.a$ind == "Individual" & .a$id == 1, ]
    .t <- as.data.frame(.f)
    .t <- .t[.t$ID == 1 & .t$TIME %in% c(1, 4, 6), ]
    expect_equal(.a$values[match(.t$TIME, .a$time)], .t$IPRED, tolerance = 1e-5)
  })
})
