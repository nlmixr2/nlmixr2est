nmTest({
  test_that(".saemResParType classifies by error role, not name (#1632)", {
    expect_equal(
      .saemResParType(c("add", "lnorm", "prop", "propT", "pow", "pow2", "powT2", "boxCox", "yeoJohnson", "ar")),
      c(1L, 1L, 2L, 2L, 2L, 3L, 3L, NA, NA, NA)
    )
  })

  test_that(".saemResidVarDeriv type 3 is d(.saemResidSd()^2)/d(cres) (#1632)", {
    .f <- c(0, 2, -3, 0.4)
    .w <- c(1, 2, 1, 0.5)
    .h <- 1e-6
    for (.pz in 0:1) {
      for (.ap in 1:2) {
        .v <- function(c) as.vector(.saemResidSd(.f, 0.4, 0.2, .w, cres = c, addProp = .ap, propZero = .pz))^2
        .base <- .saemPropFactor(.f, .pz)
        .g <- .saemResidSd(.f, 0.4, 0.2, .w, cres = 0.7, addProp = .ap, propZero = .pz)
        .dv <- .saemResidVarDeriv(3L, .g, .base^0.7, 0.4, 0.2, .w, .ap, ifelse(.base > 0, log(.base), 0))
        expect_true(all(is.finite(.dv)))
        expect_equal(.dv, (.v(0.7 + .h) - .v(0.7 - .h)) / (2 * .h), tolerance = 1e-6)
      }
    }
  })

  .ctl <- saemControl(nBurn = 100, nEm = 100, seed = 1, print = 0L, calcTables = FALSE, covMethod = "linFim")

  test_that("saem linFim gives the pow() exponent its own SE (#1632)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        pw.sd <- 0.1
        pw <- 1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ pow(pw.sd, pw)
      })
    }
    .f <- suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, est = "saem", control = .ctl))
    expect_equal(.f$covMethod, "linFim")
    # with pw sharing pw.sd's derivative the block was singular and both SEs NA
    .se <- .f$parFixedDf[c("pw.sd", "pw"), "SE"]
    expect_true(all(is.finite(.se) & .se > 0))
  })

  test_that("saem linFim leaves a boxCox() lambda out of the residual block (#1632)", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        lambda <- 0.5
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd) + boxCox(lambda)
      })
    }
    .f <- suppressMessages(nlmixr2(.mod, nlmixr2data::theo_sd, est = "saem", control = .ctl))
    .vc <- .saemLinFimVarBlock(.f$env)
    expect_true("add.sd" %in% colnames(.vc))
    expect_false("lambda" %in% colnames(.vc))
    .se <- .f$parFixedDf["add.sd", "SE"]
    expect_true(is.finite(.se) && .se > 0)
  })
})
