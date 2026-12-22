test_that("autoStop opens after the burn-in when phi0 is refined from the first iteration (#2039)", {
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
        nEm = 400,
        print = 0,
        calcTables = FALSE,
        covMethod = "",
        seed = 1042,
        autoStop = TRUE,
        nonMuThetaStart = start
      )
    ))
  }
  # niter/2 = 210
  .all <- .fit("all")
  .iter <- .all$saemAutoStop$iter
  expect_false(is.na(.iter))
  expect_gt(.iter, 20L)
  expect_lt(.iter, 210L)
  # the early stop is unbiased: FOCEi gives add.sd = 1.173, tka = 0.392
  expect_equal(fixef(.all)[["add.sd"]], 1.173, tolerance = 0.02)
  expect_equal(fixef(.all)[["tka"]], 0.392, tolerance = 0.05)
  # "half" samples phi0 until niter/2, so its window still waits for it
  .half <- .fit("half")$saemAutoStop$iter
  expect_true(is.na(.half) || .half > 210L)
})
