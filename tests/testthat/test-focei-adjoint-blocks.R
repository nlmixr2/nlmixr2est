nmTest({
  # The adjoint gradient declares the blocks of its base states (the copies of the model states that carry the eta
  # tangents) to rxode2's one-pass sweep, so that the sweep runs on adjoints of the model states alone.  The
  # declaration changes how the sweep is done, not what it computes.
  .blkMod <- function() {
    ini({
      tka <- 0.4
      tcl <- -1
      tv <- 2.5
      eta.ka ~ 0.2
      eta.cl ~ 0.1
      add.sd <- 0.2
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .blkData <- function() {
    set.seed(3)
    .tt <- c(0.5, 1, 2, 4, 8, 13, 16, 25)
    .d <- do.call(
      rbind,
      lapply(seq_len(6L), function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, DV = NA, AMT = 100 * (1 + i / 10), EVID = 1, CMT = "depot"),
          data.frame(
            ID = i,
            TIME = .tt,
            DV = 8 * exp(-0.1 * .tt) * exp(rnorm(length(.tt), 0, 0.1)) + rnorm(length(.tt), 0, 0.2),
            AMT = 0,
            EVID = 0,
            CMT = "center"
          )
        )
      })
    )
    .d[order(.d$ID, .d$TIME, -.d$EVID), ]
  }

  # one fit with the adjoint gradient evaluated at fixed parameters; the options are set around the fit
  .blkGrad <- function(blocks) {
    .g <- NULL
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .g <<- gr(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.adjointBlocks = blocks))
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      .blkMod,
      .blkData(),
      est = "focei",
      control = foceiControl(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L),
        outerOpt = .hook,
        fast = TRUE,
        adjointGrad = TRUE,
        etaPolish = "none",
        sigdig = 3L,
        maxInnerIterations = 1000L
      )
    )))
    list(g = .g, nBlock = .fit$env$nAdjBlock, nSeeded = .fit$env$nAdjSeeded)
  }

  test_that("the adjoint gradient declares its blocks to the sweep and keeps its value", {
    skip_if_not(.rxode2Optional()[["adjXComb"]], "this rxode2 has no rxode2AdjXComb slot")
    .on <- .blkGrad(TRUE)
    .off <- .blkGrad(FALSE)
    expect_gt(.on$nSeeded, 0L)
    expect_gt(.off$nSeeded, 0L)
    expect_gt(.on$nBlock, 0L)
    expect_equal(.off$nBlock, 0L)
    expect_equal(.on$g, .off$g, tolerance = 1e-12)
  })
})
