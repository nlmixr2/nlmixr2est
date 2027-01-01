# theta derivatives of an ar() residual in the nlm family (#2450): the previous
# residual depends on the structural thetas
nmTest({
  .arMod <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      rho <- 0.5
    })
    model({
      d/dt(center) <- -exp(tcl) / exp(tv) * center
      cp <- center / exp(tv)
      cp ~ add(add.sd) + ar(rho)
    })
  }

  # a second dose and an evid = 2 record sit between observations
  .arDat <- data.frame(
    id = rep(1:2, each = 9),
    time = rep(c(0, 1, 2, 2.5, 3, 4, 4.5, 5, 7), 2),
    amt = rep(c(320, 0, 0, 100, 0, 0, 0, 0, 0), 2),
    evid = rep(c(1, 0, 0, 1, 0, 0, 2, 0, 0), 2),
    DV = c(0, 9, 8, 0, 9.5, 9, 0, 8, 6, 0, 10, 8.5, 0, 11, 10, 0, 8.8, 7)
  )

  # the thetas' gradient at the initial estimates, the central difference of the
  # same model's objective, and the objective of the objective-only model
  .arGrad <- function(mod, dat = .arDat) {
    .ctl <- nlmControl(
      print = 0L,
      rxControl = rxode2::rxControl(atol = 1e-11, rtol = 1e-11, cores = 1L)
    )
    .setup <- function(gradient) {
      suppressMessages(nlmObjectiveSetup(mod, dat, control = .ctl, gradient = gradient, scale = "natural"))
    }
    on.exit(.nlmFreeEnv())
    .x <- .setup(TRUE)
    .r <- nlmLikEvalC_(.x)
    .ret <- list(grad = .r$grad, objf = .r$value)
    .ret$fd <- vapply(
      seq_along(.x),
      function(i) {
        .e <- replace(numeric(length(.x)), i, 1e-5)
        (nlmLikEvalC_(.x + .e)$value - nlmLikEvalC_(.x - .e)$value) / 2e-5
      },
      numeric(1)
    )
    .nlmFreeEnv()
    .ret$objfOnly <- nlmSolveR(.setup(FALSE))
    .ret
  }

  .expectArGrad <- function(mod, dat = .arDat, eventTheta = 0L, tolerance = 1e-5) {
    .s <- suppressMessages(rxode2::rxode2(mod)$nlmEnv)
    expect_true(all(.s$.eventTheta == eventTheta))
    # analytic unless flagged for finite differences
    expect_equal(any(grepl("rx_lsens_", .s$..nlmS, fixed = TRUE)), eventTheta == 0L)
    .r <- .arGrad(mod, dat)
    expect_true(all(is.finite(.r$fd)) && all(abs(.r$fd) > 1e-4))
    expect_equal(.r$grad, .r$fd, tolerance = tolerance)
    expect_equal(.r$objfOnly, .r$objf, tolerance = 1e-7)
    invisible(.r)
  }

  test_that("the nlm family differentiates the previous ar() residual (issue 2450)", {
    skip_on_cran()
    .r <- .expectArGrad(.arMod)
    # the objective is the AR(1) likelihood of the residuals
    .ll <- vapply(
      split(.arDat, .arDat$id),
      function(d) {
        .k <- exp(1 - 3.45)
        .cp <- (320 * exp(-.k * d$time) + 100 * (d$time >= 2.5) * exp(-.k * (d$time - 2.5))) / exp(3.45)
        .o <- d$evid == 0
        .e <- d$DV[.o] - .cp[.o]
        .phi <- c(0, 0.5^diff(d$time[.o]))
        .prev <- c(0, .e[-length(.e)])
        sum(stats::dnorm(.e, .phi * .prev, 0.7 * sqrt(1 - .phi^2), log = TRUE))
      },
      numeric(1)
    )
    expect_equal(.r$objf, -sum(.ll), tolerance = 1e-6)
  })

  test_that("ar() with other residual models, transforms and correlations (issue 2450)", {
    skip_on_cran()
    .expectArGrad(
      .arMod |>
        rxode2::model(cp ~ prop(prop.sd) + boxCox(lam) + ar(rho)) |>
        rxode2::ini(prop.sd = 0.1, lam = 0.6)
    )
    .expectArGrad(
      .arMod |>
        rxode2::model(cp ~ add(add.sd) + ar(rho) + dt(nu)) |>
        rxode2::ini(nu = 6)
    )
    # the correlation is modeled, and the prediction reads a lagged variable
    .expectArGrad(function() {
      ini({
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        tcor <- 0.3
      })
      model({
        corv <- expit(tcor)
        d/dt(center) <- -exp(tcl) / exp(tv) * center
        c0 <- center / exp(tv)
        cp <- 0.7 * c0 + 0.3 * lag0(c0)
        cp ~ add(add.sd) + ar(corv)
      })
    })
  })

  test_that("ar() with matExp() (issue 2450)", {
    skip_on_cran()
    .expectArGrad(function() {
      ini({
        tk <- -2
        tv <- 3.45
        add.sd <- 0.7
        rho <- 0.5
      })
      model({
        matExp()
        k_center_output <- exp(tk)
        cp <- center / exp(tv)
        cp ~ add(add.sd) + ar(rho)
      })
    })
  })

  test_that("ar() on both of two endpoints (issue 2450)", {
    skip_on_cran()
    .two <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tke <- -0.5
        add.sd <- 0.7
        rho <- 0.5
        eff.sd <- 0.6
        rho2 <- 0.3
      })
      model({
        d/dt(center) <- -exp(tcl) / exp(tv) * center
        cp <- center / exp(tv)
        d/dt(eff) <- exp(tke) * (cp - eff)
        cp ~ add(add.sd) + ar(rho)
        eff ~ add(eff.sd) + ar(rho2)
      })
    }
    # one endpoint's observations follow the other's
    .obs <- .arDat[.arDat$evid == 0, ]
    .d <- rbind(
      cbind(.arDat, cmt = ifelse(.arDat$evid == 0, "cp", "center")),
      cbind(transform(.obs, DV = DV * 0.6 + 0.5 * time, time = time + 7), cmt = "eff")
    )
    .d <- .d[order(.d$id, .d$time), ]
    .expectArGrad(.two, .d)
  })

  test_that("ar() with linCmt() (issue 2450)", {
    skip_on_cran()
    .lin <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        rho <- 0.5
      })
      model({
        cl <- exp(tcl)
        v <- exp(tv)
        cp <- linCmt(cl, v)
        cp ~ add(add.sd) + ar(rho)
      })
    }
    .expectArGrad(.lin)
    # a time-varying covariate needs the sensitivity carry, which the previous
    # residual cannot use: the thetas are finite-differenced
    .expectArGrad(
      .lin |> rxode2::model(cl <- exp(tcl) * wt / 70),
      transform(.arDat, wt = 60 + 5 * time),
      eventTheta = 1L,
      tolerance = 5e-3
    )
    # so does lag0() of the linCmt() concentration, with or without ar()
    .lagLin <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
        rho <- 0.5
      })
      model({
        cl <- exp(tcl) * wt / 70
        v <- exp(tv)
        c0 <- linCmt(cl, v)
        cp <- 0.7 * c0 + 0.3 * lag0(c0)
        cp ~ add(add.sd) + ar(rho)
      })
    }
    .wtDat <- transform(.arDat, wt = 60 + 5 * time)
    .expectArGrad(.lagLin, .wtDat, eventTheta = 1L, tolerance = 5e-3)
    .expectArGrad(.lagLin |> rxode2::model(cp ~ add(add.sd)), .wtDat, eventTheta = 1L, tolerance = 5e-3)
  })

  test_that("gradient and derivative-free methods agree on an ar() fit (issue 2450)", {
    skip_on_cran()
    .fit <- function(est, control) suppressMessages(.nlmixr(.arMod, .arDat, est = est, control = control))
    .nlm <- .fit("nlminb", nlminbControl(print = 0L))
    .bob <- .fit("bobyqa", bobyqaControl(print = 0L))
    expect_equal(.nlm$objf, .bob$objf, tolerance = 5e-3)
    expect_equal(.nlm$theta, .bob$theta, tolerance = 2e-2)
  })
})
