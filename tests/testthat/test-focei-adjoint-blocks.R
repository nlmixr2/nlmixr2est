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

  # one fit with the adjoint gradient evaluated at fixed parameters; the options are set around the fit.  The block
  # map handed to rxode2 is read from the fitted setup (.foceiAdjointSetup(), also reached on a model cache hit).
  .blkGrad <- function(blocks, mod = .blkMod, adjoint = TRUE, prune = TRUE, est = "focei") {
    .g <- NULL
    .map <- NULL
    .orig <- nlmixr2est:::.foceiAdjointSetup
    testthat::local_mocked_bindings(
      .foceiAdjointSetup = function(...) {
        .r <- .orig(...)
        if (is.list(.r)) {
          .map <<- list(blk = .r$adjBlk, nBase = .r$adjNbase)
        }
        .r
      },
      .package = "nlmixr2est"
    )
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      fn(par)
      .g <<- gr(par)
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.adjointBlocks = blocks))
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      mod,
      .blkData(),
      est = est,
      control = (if (est == "laplace") laplaceControl else foceiControl)(
        print = 0L,
        calcTables = FALSE,
        covMethod = "",
        rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L),
        outerOpt = .hook,
        fast = TRUE,
        adjointGrad = adjoint,
        sensPrune = prune,
        etaPolish = "none",
        sigdig = 3L,
        maxInnerIterations = 1000L
      )
    )))
    list(
      g = .g,
      nBlock = .fit$env$nAdjBlock,
      nSeeded = .fit$env$nAdjSeeded,
      declined = .fit$env$declines$adjointGrad,
      map = .map,
      nFd = .fit$env$nOuterFdInd,
      check = .fit$env$nAdjCheck
    )
  }

  test_that("the adjoint gradient declares its blocks to the sweep and keeps its value", {
    skip_if_not(.rxode2Optional()[["adjXComb"]], "this rxode2 has no rxode2AdjXComb slot")
    .on <- .blkGrad(TRUE)
    .off <- .blkGrad(FALSE)
    .fwd <- .blkGrad(TRUE, adjoint = FALSE)
    expect_gt(.on$nSeeded, 0L)
    expect_gt(.off$nSeeded, 0L)
    # the declaration took effect: the base states are depot, center and the three tangents that survive pruning
    # (eta.ka: depot and center; eta.cl: center only, its depot tangent is pruned); two blocks, and every copy
    # names a tangent state (an all -1 map would pass the counts)
    expect_equal(.on$map$nBase, 5L)
    expect_equal(length(.on$map$blk), 2L * .on$map$nBase)
    expect_true(all(.on$map$blk[.on$map$blk >= 0L] >= 2L))
    expect_equal(sum(.on$map$blk >= 0L), 3L)
    expect_equal(sum(.on$map$blk[1:5] >= 0L), 2L)
    expect_gt(.on$nBlock, 0L)
    expect_equal(.off$nBlock, 0L)
    expect_equal(.on$g, .off$g, tolerance = 1e-12)
    expect_equal(.on$g, .fwd$g, tolerance = 1e-5)
  })

  test_that("an eta direction without tangent states gets no block, and a physical state named like a tangent is no tangent", {
    skip_if_not(.rxode2Optional()[["adjXComb"]], "this rxode2 has no rxode2AdjXComb slot")
    # eta.v enters the prediction only: its tangents are pruned
    .pruned <- function() {
      ini({
        tka <- 0.4
        tcl <- -1
        eta.ka ~ 0.2
        eta.cl ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.2
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl * center
        cp <- exp(eta.v) * center
        cp ~ add(add.sd)
      })
    }
    .on <- .blkGrad(TRUE, .pruned)
    .fwd <- .blkGrad(TRUE, .pruned, adjoint = FALSE)
    expect_gt(.on$nSeeded, 0L)
    expect_equal(length(.on$map$blk) / .on$map$nBase, 2L)
    expect_equal(.on$g, .fwd$g, tolerance = 1e-5)
    # a physical state named like the (pruned) eta.1 tangent of center: the gradient stays the forward one
    .named <- function() {
      ini({
        th <- 0.5
        eta1 ~ 0.1
        eta2 ~ 0.1
        add.sd <- 0.2
      })
      model({
        d/dt(depot) <- -th * exp(eta2) * depot
        d/dt(center) <- th * depot - center
        d/dt(rx_as_center_ETA_1_) <- th - 2 * rx_as_center_ETA_1_
        cp <- center + rx_as_center_ETA_1_ + eta1
        cp ~ add(add.sd)
      })
    }
    .on <- .blkGrad(TRUE, .named)
    .fwd <- .blkGrad(TRUE, .named, adjoint = FALSE)
    expect_gt(.on$nSeeded, 0L)
    expect_equal(.on$g, .fwd$g, tolerance = 1e-5)
    # the same name for a tangent that survives (center gets eta1): the adjoint is declined visibly
    .kept <- function() {
      ini({
        th <- 0.5
        eta1 ~ 0.1
        eta2 ~ 0.1
        add.sd <- 0.2
      })
      model({
        d/dt(depot) <- -th * exp(eta2) * depot
        d/dt(center) <- th * depot - center + eta1
        d/dt(rx_as_center_ETA_1_) <- th - 2 * rx_as_center_ETA_1_
        cp <- center + rx_as_center_ETA_1_
        cp ~ add(add.sd)
      })
    }
    .on <- .blkGrad(TRUE, .kept)
    .fwd <- .blkGrad(TRUE, .kept, adjoint = FALSE)
    expect_equal(.on$declined, "a model state is named like an eta-sensitivity state")
    expect_equal(sum(.on$nSeeded), 0L)
    expect_equal(.on$g, .fwd$g, tolerance = 1e-5)
  })

  test_that("the Laplace adjoint declares its contracted states as a block and serves every subject", {
    skip_if_not(.rxode2Optional()[["adjXComb"]], "this rxode2 has no rxode2AdjXComb slot")
    # a turnover response on top of the kinetics: a state that reads another one nonlinearly
    .turnover <- function() {
      ini({
        tcl <- -1
        tv <- 2.5
        tkin <- 1
        tic <- 1
        eta.cl ~ 0.1
        eta.v ~ 0.1
        eta.ic ~ 0.1
        add.sd <- 0.5
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        kin <- exp(tkin)
        ic <- exp(tic + eta.ic)
        d/dt(depot) <- -depot
        d/dt(center) <- depot - cl / v * center
        cp <- center / v
        d/dt(eff) <- kin * (1 - cp / (ic + cp)) - 0.5 * eff
        eff(0) <- 2 * kin
        eff ~ add(add.sd)
      })
    }
    # eta.v is in the output alone: no tangent state, so no block of its own
    .outEta <- function() {
      ini({
        tk <- -2
        tv <- 2.5
        eta.k ~ 0.1
        eta.v ~ 0.1
        add.sd <- 0.2
      })
      model({
        k <- exp(tk + eta.k)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -depot
        d/dt(center) <- depot - k * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    for (.m in list(.blkMod, .turnover, .outEta)) {
      .on <- .blkGrad(TRUE, .m, est = "laplace")
      .off <- .blkGrad(FALSE, .m, est = "laplace")
      .fwd <- .blkGrad(TRUE, .m, adjoint = FALSE, est = "laplace")
      # the last block holds the contracted state of each model state (rxode2 refused every subject without it)
      .nSt <- sum(tail(.on$map$blk, .on$map$nBase) >= 0L)
      expect_equal(.nSt, if (identical(.m, .turnover)) 3L else 2L)
      expect_gt(.on$nSeeded, 0L)
      expect_gt(.on$nBlock, 0L)
      expect_equal(.off$nBlock, 0L)
      # no subject refused, none on finite differences
      expect_equal(.on$check[["failed"]], 0L)
      expect_equal(.on$nFd, 0L)
      expect_equal(.on$g, .off$g, tolerance = 1e-10)
      expect_equal(.on$g, .fwd$g, tolerance = 1e-5)
    }
  })
  # the one-sweep outer Hessian at the start: its value, the differences of the exact gradient and the block map
  # handed to the engine
  .blkHess <- function(blocks, est, ctl, ...) {
    .fit <- NULL
    .h <- NULL
    .fd <- NULL
    .map <- NULL
    .msg <- character(0)
    .orig <- nlmixr2est:::.foceiHessianSweepSetup
    testthat::local_mocked_bindings(
      .foceiHessianSweepSetup = function(...) {
        .r <- .orig(...)
        if (is.list(.r)) {
          .map <<- .r$hsBlk
        }
        .r
      },
      .package = "nlmixr2est"
    )
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      if (is.null(.h)) {
        fn(par)
        gr(par)
        .h <<- control$hessian(par)
        .d <- function(j) {
          .e <- replace(numeric(length(par)), j, 1e-4)
          fn(par + .e)
          .up <- gr(par + .e)
          fn(par - .e)
          (.up - gr(par - .e)) / 2e-4
        }
        .fd <<- vapply(seq_along(par), .d, numeric(length(par)))
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    withr::local_options(list(nlmixr2est.adjointBlocks = blocks, nlmixr2est.outerHessianSweep = TRUE))
    withCallingHandlers(
      .fit <- suppressWarnings(nlmixr2(
        .blkMod,
        .blkData(),
        est = est,
        control = ctl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          rxControl = rxode2::rxControl(
            method = "liblsoda",
            cores = 1L,
            atol = 1e-11,
            rtol = 1e-11,
            atolSens = 1e-11,
            rtolSens = 1e-11
          ),
          outerOpt = .hook,
          fast = TRUE,
          sigdig = 8L,
          ...
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    # (nBlock: the sweeps that registered the blocks with rxode2)
    list(h = .h, fd = .fd, map = .map, msg = .msg, nBlock = .fit$env$nAdjBlock)
  }

  test_that("the sweep Hessian's block declaration keeps its value, and the option switches it off", {
    skip_if_not(.rxode2Optional()[["adjXComb"]], "this rxode2 has no rxode2AdjXComb slot")
    skip_if_not(withr::with_options(list(nlmixr2est.outerHessianSweep = TRUE), .foceiHessianSweep()))
    # the sweep still calls a removed function on main (#1824, fixed by #2419): it does not run there
    skip_if(
      any(grepl(".foceiHessianSweepScaleCurv", deparse(nlmixr2est:::.foceiAnalyticAugModelDirs), fixed = TRUE)) &&
        !exists(".foceiHessianSweepScaleCurv", asNamespace("nlmixr2est")),
      "the outer Hessian sweep needs #2419"
    )
    # FOCEi sweeps the whole data set, AGQ one subject at a time
    for (.case in list(list("focei", foceiControl), list("agq", agqControl, nAGQ = 3L))) {
      .on <- do.call(.blkHess, c(list(TRUE), .case))
      .off <- do.call(.blkHess, c(list(FALSE), .case))
      expect_gt(sum(.on$map >= 0L), 0L)
      expect_equal(length(.off$map), 0L)
      expect_gt(.on$nBlock, 0L)
      expect_equal(.off$nBlock, 0L)
      expect_false(any(grepl("sweep|Hessian", c(.on$msg, .off$msg))))
      expect_true(is.matrix(.on$h) && all(is.finite(.on$h)))
      expect_equal(.on$h, .off$h, tolerance = 1e-8)
      expect_lt(max(abs(.on$h - .on$fd)) / max(abs(.on$fd)), 1e-3)
    }
  })
})
