nmTest({
  .dat <- function(rate, classic = FALSE) {
    d <- nlmixr2data::theo_sd
    i <- d$EVID != 0
    amt <- d$AMT[i][1]
    d$AMT[i] <- amt
    d$RATE <- 0
    d$RATE[i] <- if (classic) amt / 2 else rate
    if (!classic) {
      d$EVID[i] <- 1
    }
    d
  }

  .mod <- function(dose) {
    eval(parse(
      text = sprintf(
        'function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; tx <- 0.1; eta.cl ~ 0.1; eta.x ~ 0.05; add.sd <- 0.7 })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        %s
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }',
        dose
      )
    ))
  }

  .same <- function(dose, data, served = TRUE) {
    .grad <- function(adjointGrad) {
      fit <- suppressMessages(suppressWarnings(nlmixr2(
        .mod(dose),
        data,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adjointGrad,
          etaPolish = "none",
          outerOpt = "nlminb",
          maxOuterIterations = 0L,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
        )
      )))
      list(grad = nlmixr2est:::.foceiGradDirect(fit), n = fit$env$nAdjSeeded)
    }
    fwd <- .grad(FALSE)
    adj <- .grad(TRUE)
    if (served) {
      expect_gt(adj$n, 0)
    } else {
      expect_equal(sum(adj$n), 0)
    }
    expect_equal(adj$grad, fwd$grad, tolerance = 1e-5)
  }

  test_that("adjointGrad: the same eta in f() and dur() of a modeled-duration dose", {
    skip_on_cran()
    # the rate F * amt / dur does not move, the stop does
    .same("f(depot) <- exp(tx + eta.x)\n dur(depot) <- 2 * exp(tx + eta.x)", .dat(-2))
    # both move
    .same("f(depot) <- exp(tx + eta.x)\n dur(depot) <- 2 * exp(0.4 * (tx + eta.x))", .dat(-2))
    # the modeled-rate twin
    .same("f(depot) <- exp(tx + eta.x)\n rate(depot) <- 150 * exp(tx + eta.x)", .dat(-1))
  })

  test_that("adjointGrad: a RATE column beside a classic EVID is not read", {
    skip_on_cran()
    .same("f(depot) <- exp(tx + eta.x)", .dat(0, classic = TRUE))
  })

  test_that("adjointGrad: a combination of modifiers that is not on the checked list takes the forward gradient", {
    skip_on_cran()
    # the same eta in f() and dur() beside a constant lag
    .same(
      "f(depot) <- exp(tx + eta.x)\n dur(depot) <- 2 * exp(0.4 * (tx + eta.x))\n alag(depot) <- 0.3",
      .dat(-2),
      served = FALSE
    )
    # a number as f() beside an eta in another modifier
    .same("f(depot) <- 0.8\n alag(depot) <- exp(tx + eta.x)", .dat(0), served = FALSE)
    # a dur() that fixed-rate doses do not use
    .same("f(depot) <- exp(tx + eta.x)\n dur(depot) <- 2", .dat(150), served = FALSE)
  })
})
