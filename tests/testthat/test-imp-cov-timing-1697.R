nmTest({
  test_that("imp/impmap covMethod='imp' reports its covariance as covariance (#1697)", {
    skip_on_cran()
    one.cmt <- function() {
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
        linCmt() ~ add(add.sd)
      })
    }
    .fit <- function(est, ...) {
      .ctl <- if (est == "imp") impControl else impmapControl
      .nlmixr(
        one.cmt,
        nlmixr2data::theo_sd,
        est = est,
        control = .ctl(print = 0L, nIter = 5L, isample = 100L, calcTables = FALSE, ...)
      )
    }
    for (.est in c("imp", "impmap")) {
      .f <- .fit(.est)
      expect_equal(.f$covMethod, "imp")
      # the kernel timed its covariance, and it was booked as covariance
      expect_gt(.f$env$impCovTime, 0)
      expect_gte(.f$time$covariance, .f$env$impCovTime)
      # five iterations take far less than the covariance, so optimize stays
      # below it only when the covariance was taken out of it (no double count)
      expect_gt(.f$time$optimize, 0)
      expect_lt(.f$time$optimize, .f$env$impCovTime)
      .f0 <- .fit(.est, covMethod = "")
      expect_false(exists("impCovTime", envir = .f0$env, inherits = FALSE))
      expect_lt(.f0$time$covariance, .f$env$impCovTime)
    }
  })
})
