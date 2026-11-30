nmTest({
  .newTimingEnv <- function() {
    .e <- new.env(parent = emptyenv())
    assign("time", data.frame(setup = 0, row.names = "elapsed"), envir = .e)
    .e
  }

  test_that(".nlmixrSplitTiming books time under its own stage, out of the enclosing one", {
    .e <- .newTimingEnv()
    nlmixrWithTiming("outer", .nlmixrSplitTiming("inner", 5, envir = .e), envir = .e)
    expect_equal(.e$time$inner, 5, tolerance = 0.01)
    # the outer stage ran for far less than 5 s, so it nets out negative
    expect_lt(.e$time$outer, 0)
    nlmixrWithTiming("outer2", .nlmixrSplitTiming("inner2", NA_real_, envir = .e), envir = .e)
    expect_false("inner2" %in% names(.e$time))
  })

  test_that("a stage nested two deep is excluded from its parent only, not its grandparent", {
    skip_on_cran()
    .e <- .newTimingEnv()
    nlmixrWithTiming(
      "a",
      nlmixrWithTiming("b", nlmixrWithTiming("c", Sys.sleep(0.3), envir = .e), envir = .e),
      envir = .e
    )
    expect_gt(.e$time$c, 0.25)
    # "a" excludes b's elapsed time (which holds c), not c a second time
    expect_gt(.e$time$a, -0.1)
    expect_gt(.e$time$b, -0.1)
  })

  test_that("saem covMethod='sa' reports its covariance phase as covariance (#1606)", {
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
    .fit <- function(cov, saCovAutoStop = FALSE) {
      .wall <- proc.time()[["elapsed"]]
      .f <- .nlmixr(
        one.cmt,
        theo_sd,
        est = "saem",
        control = saemControl(
          nBurn = 20,
          nEm = 20,
          print = 0,
          seed = 1L,
          covMethod = cov,
          nSaCov = 200,
          saCovAutoStop = saCovAutoStop,
          calcTables = FALSE
        )
      )
      # the stages may not add up to more than the fit took (no double count)
      expect_lte(sum(unlist(.f$time)), proc.time()[["elapsed"]] - .wall + 0.05)
      .f
    }
    for (.sa in list(.fit("sa"), .fit("sa", saCovAutoStop = TRUE))) {
      expect_equal(.sa$covMethod, "sa")
      # the kernel timed its covariance phase and it was booked as covariance
      expect_gt(.sa$saem$saCovTime, 0)
      expect_gte(.sa$time$covariance, .sa$saem$saCovTime)
      expect_gt(.sa$time$saem, 0)
    }
    expect_equal(.fit("")$saem$saCovTime, 0)
  })
})
