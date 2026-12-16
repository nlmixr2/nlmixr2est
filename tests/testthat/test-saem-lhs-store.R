# SAEM reads its predictions from rxode2's per-record lhs store when rxode2 has
# it (rxLhsStoreSet(), slot 147), and from its own calc_lhs() read otherwise
nmTest({
  .lhsStoreFit <- function(model, data, store) {
    withr::local_options(nlmixr2est.saemLhsStore = store)
    saemLhsStoreN_(TRUE)
    .ctl <- saemControl(print = 0, nBurn = 20, nEm = 10, seed = 42, calcTables = FALSE, covMethod = "")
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

  test_that("options(nlmixr2est.saemLhsStore = FALSE) reads with calc_lhs()", {
    .off <- .lhsStoreFit(.lhsStoreLinCmt, nlmixr2data::theo_sd, FALSE)
    expect_equal(.off$n, 0)
  })

  test_that("saem fits from rxode2's lhs store are identical to the calc_lhs() read", {
    # the skip goes with test-dependency-workarounds.R's slot-147 block
    skip_if_not(.rxode2Optional()[["lhsStoreSet"]], "the installed rxode2 has no rxLhsStoreSet()")
    for (.m in list(.lhsStoreLinCmt, .lhsStoreOde)) {
      .on <- .lhsStoreFit(.m, nlmixr2data::theo_md, TRUE)
      .off <- .lhsStoreFit(.m, nlmixr2data::theo_md, FALSE)
      expect_gt(.on$n, 0)
      expect_equal(.off$n, 0)
      expect_identical(.on[-1], .off[-1])
    }
  })
})
