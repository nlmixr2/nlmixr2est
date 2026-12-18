# SAEM reads its predictions from rxode2's per-record lhs store when rxode2 has
# it (rxLhsStoreSet(), slot 147), and from its own calc_lhs() read otherwise
nmTest({
  .lhsStoreFit <- function(model, data, store, ...) {
    withr::local_options(nlmixr2est.saemLhsStore = store)
    saemLhsStoreN_(TRUE)
    .ctl <- saemControl(print = 0, nBurn = 20, nEm = 10, seed = 42, calcTables = FALSE, covMethod = "", ...)
    .f <- suppressMessages(suppressWarnings(nlmixr2(model, data, "saem", .ctl)))
    list(
      n = saemLhsStoreN_(TRUE),
      objf = .f$objective,
      theta = .f$theta,
      omega = .f$omega,
      eta = as.matrix(.f$eta[, -1])
    )
  }

  .lhsStoreLinCmt <- function() {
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
      linCmt() ~ add(add.sd)
    })
  }

  .lhsStoreOde <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      prop.sd <- 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ prop(prop.sd)
    })
  }

  .lhsStoreCens <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd) + dnorm()
    })
  }

  .lhsStoreGenLik <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      cp <- linCmt()
      cp ~ add(add.sd) + dnorm()
    })
  }

  .lhsStoreGenLikOde <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + dnorm()
    })
  }

  test_that("options(nlmixr2est.saemLhsStore = FALSE) reads with calc_lhs()", {
    .off <- .lhsStoreFit(.lhsStoreLinCmt, nlmixr2data::theo_sd, FALSE)
    expect_equal(.off$n, 0)
  })

  test_that("saem fits from rxode2's lhs store are identical to the calc_lhs() read", {
    # the skip goes with test-dependency-workarounds.R's slot-147 block
    .has <- .rxode2Optional()
    skip_if_not(.has[["lhsStoreSet"]] && .has[["lhsStoreGet"]], "the installed rxode2 has no lhs store")
    for (.m in list(.lhsStoreLinCmt, .lhsStoreOde)) {
      .on <- .lhsStoreFit(.m, nlmixr2data::theo_md, TRUE)
      .off <- .lhsStoreFit(.m, nlmixr2data::theo_md, FALSE)
      expect_gt(.on$n, 0)
      expect_equal(.off$n, 0)
      expect_identical(.on[-1], .off[-1])
    }
    # a censored dnorm() endpoint keeps saem's own model and reads the
    # censoring columns of the stored row too
    .cens <- nlmixr2data::theo_sd
    .cens$CENS <- 0
    .w <- .cens$EVID == 0 & .cens$DV < 1
    .cens$CENS[.w] <- 1
    .cens$DV[.w] <- 1
    .on <- .lhsStoreFit(.lhsStoreCens, .cens, TRUE)
    .off <- .lhsStoreFit(.lhsStoreCens, .cens, FALSE)
    expect_gt(.on$n, 0)
    expect_identical(.on[-1], .off[-1])
  })

  test_that("the pooled general-likelihood route reads rxode2's lhs store (#2028)", {
    # the skip goes with test-dependency-workarounds.R's slot-147 block
    .has <- .rxode2Optional()
    skip_if_not(.has[["lhsStoreSet"]] && .has[["lhsStoreGet"]], "the installed rxode2 has no lhs store")
    .pooledFit <- function(model, data, store) {
      saemLhsStorePooledN_(TRUE)
      .f <- .lhsStoreFit(model, data, store)
      .f$pooled <- saemLhsStorePooledN_(TRUE)
      .f
    }
    for (.m in list(.lhsStoreGenLik, .lhsStoreGenLikOde)) {
      .on <- .pooledFit(.m, nlmixr2data::theo_sd, TRUE)
      .off <- .pooledFit(.m, nlmixr2data::theo_sd, FALSE)
      expect_gt(.on$pooled, 0)
      expect_equal(.off$pooled, 0)
      expect_identical(.on[c("objf", "theta", "omega", "eta")], .off[c("objf", "theta", "omega", "eta")])
    }
    # a transform's rx_lambda_/rx_yj_ can change by record, which no stored row holds
    .bc <- .lhsStoreGenLik |>
      model(cp ~ add(add.sd) + boxCox(lambda) + dnorm()) |>
      ini(lambda = 0.5)
    expect_true(isTRUE(.bc$saemPhi1Inner$ok))
    .d <- nlmixr2data::theo_sd
    .d <- .d[.d$EVID != 0 | .d$DV > 0, ]
    .bc <- .pooledFit(.bc, .d, TRUE)
    expect_equal(.bc$pooled, 0)
    # the native route would have read the store
    expect_equal(.bc$n, 0)
  })
})
