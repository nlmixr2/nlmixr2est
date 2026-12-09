nmTest({
  test_that(".saemResidVarDeriv is the derivative of .saemResidSd()^2 (#1625)", {
    .f <- c(0, 2, -3, 4)
    .w <- c(1, 2, 1, 0.5)
    .h <- 1e-6
    for (.ap in 1:2) {
      for (.c in c(1, 0.6)) {
        .v <- function(a, b) as.vector(.saemResidSd(.f, a, b, .w, cres = .c, addProp = .ap))^2
        .g <- .saemResidSd(.f, 0.4, 0.2, .w, cres = .c, addProp = .ap)
        .fac <- .saemPropFactor(.f)^.c
        expect_equal(
          .saemResidVarDeriv(1L, .g, .fac, 0.4, 0.2, .w, .ap),
          (.v(0.4 + .h, 0.2) - .v(0.4 - .h, 0.2)) / (2 * .h),
          tolerance = 1e-6
        )
        expect_equal(
          .saemResidVarDeriv(2L, .g, .fac, 0.4, 0.2, .w, .ap),
          (.v(0.4, 0.2 + .h) - .v(0.4, 0.2 - .h)) / (2 * .h),
          tolerance = 1e-6
        )
      }
    }
  })

  test_that("saem linearized FIM gives finite combined2 residual SEs (#1625)", {
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + prop(prop.sd)
      })
    }
    .f <- suppressMessages(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(nBurn = 100, nEm = 100, seed = 1, print = 0L, calcTables = FALSE, covMethod = "linFim")
    ))
    expect_equal(.f$covMethod, "linFim")
    .se <- .f$parFixedDf[c("add.sd", "prop.sd"), "SE"]
    expect_length(.se, 2L)
    expect_true(all(is.finite(.se) & .se > 0))
  })
})
