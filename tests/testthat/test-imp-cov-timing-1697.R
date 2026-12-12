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
      .ctl <- switch(est, imp = impControl, impmap = impmapControl, qrpem = qrpemControl)
      .nlmixr(
        one.cmt,
        nlmixr2data::theo_sd,
        est = est,
        control = .ctl(print = 0L, nIter = 5L, isample = 100L, calcTables = FALSE, ...)
      )
    }
    for (.est in c("imp", "impmap", "qrpem")) {
      .f0 <- .fit(.est, covMethod = "")
      expect_false(exists("impCovTime", envir = .f0$env, inherits = FALSE))
      .f <- .fit(.est)
      expect_equal(.f$covMethod, "imp")
      .cov <- .f$env$impCovTime
      # the kernel timed its covariance, and it was booked as covariance once
      expect_gt(.cov, 0)
      expect_gte(.f$time$covariance, .cov)
      expect_lt(.f$time$covariance, 1.5 * .cov)
      expect_lt(.f0$time$covariance, .cov)
      # and taken out of optimize, which matches the fit without a covariance.  The optimize time
      # of one fit varies with the load of the machine, so compare the fastest of three fits of
      # each kind, with a margin relative to that time; with the covariance left in, the fit's
      # optimize time would be longer by the whole covariance time
      .o0 <- min(.f0$time$optimize, replicate(2, .fit(.est, covMethod = "")$time$optimize))
      .o1 <- min(.f$time$optimize, replicate(2, .fit(.est)$time$optimize))
      expect_gt(.o1, 0.25 * .o0)
      expect_lt(.o1, 1.25 * .o0 + 0.5 * .cov)
    }
  })
})
