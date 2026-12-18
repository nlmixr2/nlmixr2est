test_that("refined non-mu thetas are not sampled, so add.sd is unbiased from the burn-in (#2039)", {
  skip_on_cran()
  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1; tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- function(start) {
    suppressWarnings(nlmixr2(
      .mod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(
        nBurn = 20,
        nEm = 200,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        nonMuThetaStart = start
      )
    ))
  }
  # FOCEi gives add.sd = 1.173; the sampled phi0 used to hold it near 0.93
  .all <- .fit("all")
  .h <- .all$parHistData
  expect_equal(.h$add.sd[.h$iter == 50], 1.173, tolerance = 0.02)
  expect_equal(fixef(.all)[["add.sd"]], 1.173, tolerance = 0.02)
  expect_equal(fixef(.all)[["tka"]], 0.392, tolerance = 0.05)
  # "half" still samples phi0 until the refinement takes over at niter/2
  .half <- .fit("half")
  .h <- .half$parHistData
  expect_lt(.h$add.sd[.h$iter == 50], 1.1)
  expect_gt(fixef(.half)[["add.sd"]], .h$add.sd[.h$iter == 100] + 0.05)
})
