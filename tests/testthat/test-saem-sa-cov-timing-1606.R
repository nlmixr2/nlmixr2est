nmTest({
  test_that(".nlmixrSplitTiming books time under its own stage, out of the enclosing one", {
    .e <- new.env(parent = emptyenv())
    assign("time", data.frame(setup = 0, row.names = "elapsed"), envir = .e)
    nlmixrWithTiming("outer", .nlmixrSplitTiming("inner", 5), envir = .e)
    expect_equal(.e$time$inner, 5)
    # the outer stage ran for far less than 5 s, so it nets out negative
    expect_lt(.e$time$outer, 0)
    nlmixrWithTiming("outer2", .nlmixrSplitTiming("inner2", NA_real_), envir = .e)
    expect_false("inner2" %in% names(.e$time))
  })

  test_that("saem covMethod='sa' reports its covariance phase as covariance (#1606)", {
    skip_on_cran()
    one.cmt <- function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        linCmt() ~ add(add.sd)
      })
    }
    ctl <- function(cov) {
      saemControl(
        nBurn = 20,
        nEm = 20,
        print = 0,
        seed = 1L,
        covMethod = cov,
        nSaCov = 200,
        saCovAutoStop = FALSE,
        calcTables = FALSE
      )
    }
    .sa <- .nlmixr(one.cmt, theo_sd, est = "saem", control = ctl("sa"))
    expect_equal(.sa$covMethod, "sa")
    expect_true(all(c("saem", "covariance") %in% names(.sa$time)))
    expect_gt(.sa$time$covariance, 0)
    expect_gt(.sa$time$saem, 0)
  })
})
