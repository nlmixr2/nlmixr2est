# SAEM reads its predictions from rxode2's per-record lhs store when rxode2 has
# it (rxLhsStoreSet(), slot 147), and from its own calc_lhs() read otherwise
nmTest({
  .lhsStoreFit <- function(model, data, store) {
    withr::local_options(nlmixr2est.saemLhsStore = store)
    saemLhsStoreN_(TRUE)
    saemLhsStoreFrozenN_(TRUE)
    .ctl <- saemControl(print = 0, nBurn = 20, nEm = 10, seed = 42, calcTables = FALSE, covMethod = "")
    .f <- suppressMessages(suppressWarnings(nlmixr2(model, data, "saem", .ctl)))
    list(
      n = saemLhsStoreN_(TRUE),
      frozen = saemLhsStoreFrozenN_(TRUE),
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

  # lsd is a phi0 the solve never sees, so its phi0 step freezes the ODE
  .lhsStoreLl <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      lsd <- log(0.7)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      sd <- exp(lsd)
      cp <- linCmt()
      ll(err) ~ -lsd - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / sd)^2
    })
  }

  .lhsStoreCensData <- function() {
    .cens <- nlmixr2data::theo_sd
    .cens$CENS <- 0
    .w <- .cens$EVID == 0 & .cens$DV < 1
    .cens$CENS[.w] <- 1
    .cens$DV[.w] <- 1
    .cens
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
      expect_identical(.on[-(1:2)], .off[-(1:2)])
    }
    # a censored dnorm() endpoint keeps saem's own model and reads the
    # censoring columns of the stored row too
    .cens <- .lhsStoreCensData()
    .on <- .lhsStoreFit(.lhsStoreCens, .cens, TRUE)
    .off <- .lhsStoreFit(.lhsStoreCens, .cens, FALSE)
    expect_gt(.on$n, 0)
    expect_identical(.on[-(1:2)], .off[-(1:2)])
  })

  test_that("the frozen-ODE phi0 step skips the lhs store", {
    .has <- .rxode2Optional()
    skip_if_not(.has[["lhsStoreSet"]] && .has[["lhsStoreGet"]], "the installed rxode2 has no lhs store")
    # censoring keeps saem's own model (and the store) for a general likelihood
    .cens <- .lhsStoreCensData()
    .on <- .lhsStoreFit(.lhsStoreLl, .cens, TRUE)
    .off <- .lhsStoreFit(.lhsStoreLl, .cens, FALSE)
    expect_gt(.on$n, 0)
    expect_gt(.on$frozen, 0)
    expect_equal(.off$frozen, 0)
    expect_identical(.on[-(1:2)], .off[-(1:2)])
  })
})
