test_that("every saem mixProbMethod runs through the SA covariance phase (#1297)", {
  skip_on_cran()

  .testSeed(1001)
  nSub <- 40L
  grp <- sample.int(2L, nSub, TRUE, prob = c(0.45, 0.55))
  sim <- rxode2::rxode2({
    cl <- CLI
    d/dt(depot) <- -1.1 * depot
    d/dt(center) <- 1.1 * depot - cl / 20 * center
    cp <- center / 20
  })
  ev <- rxode2::et(rxode2::et(amt = 320, cmt = "depot"), c(0.5, 1, 2, 4, 8, 12, 24))
  obs <- do.call(
    rbind,
    lapply(seq_len(nSub), function(i) {
      s <- rxode2::rxSolve(sim, params = c(CLI = c(1, 8)[grp[i]]), ev, returnType = "data.frame")
      data.frame(ID = i, TIME = s$time, DV = s$cp + rnorm(nrow(s), 0, 0.05), AMT = 0, EVID = 0)
    })
  )
  dat <- rbind(data.frame(ID = seq_len(nSub), TIME = 0, DV = NA_real_, AMT = 320, EVID = 1), obs)
  dat <- dat[order(dat$ID, dat$TIME, -dat$EVID), ]

  mixmod <- function() {
    ini({
      tka <- fix(log(1.1)); tcl1 <- fix(log(1.0)); tcl2 <- fix(log(8.0))
      tv <- fix(log(20)); p1 <- 0.45; eta.cl ~ 0.01; add.sd <- fix(0.05)
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }

  for (.m in c("regress", "regularized", "annealed")) {
    fit <- suppressWarnings(nlmixr2(
      mixmod,
      dat,
      est = "saem",
      saemControl(
        print = 0,
        nBurn = 50L,
        nEm = 50L,
        covMethod = "sa",
        nSaCov = 20L,
        calcTables = FALSE,
        mixProbMethod = .m
      )
    ))
    .p <- unname(fit$env$mixProbabilities)
    expect_true(all(is.finite(.p)), info = .m)
    expect_equal(sum(.p), 1, tolerance = 1e-8, info = .m)
  }
})

test_that("regularized mix() draws settle at the reported proportion (#2342)", {
  skip_on_cran()

  # 32 of 40 subjects in component 1, started at 0.5: 20 full-weight
  # pseudo-subjects would hold the draws at (32 + 10) / 60 = 0.7
  tt <- c(0.5, 1, 2, 4, 8, 12, 24)
  dat <- rxode2::rxWithSeed(101, {
    cl <- rep(c(1.2, 6), c(32, 8)) * exp(rxode2::rxnorm(0, 0.2, n = 40))
    do.call(
      rbind,
      lapply(seq_along(cl), function(i) {
        k <- cl[i] / 24
        cp <- 100 * 1.5 / (24 * (1.5 - k)) * (exp(-k * tt) - exp(-1.5 * tt)) + rxode2::rxnorm(0, 0.1, n = length(tt))
        data.frame(ID = i, TIME = c(0, tt), DV = c(0, cp), AMT = c(100, 0 * tt), EVID = c(1, 0 * tt))
      })
    )
  })
  shared <- function() {
    ini({
      tcl1 <- log(1); tcl2 <- log(5); tv <- log(24); p1 <- 0.5
      eta.cl ~ 0.1; eta.v ~ 0.01; add.sd <- 0.2
    })
    model({
      ka <- 1.5
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  split <- function() {
    ini({
      tcl1 <- log(1); tcl2 <- log(5); tv <- log(24); p1 <- 0.5
      eta.cl1 ~ 0.1; eta.cl2 ~ 0.1; eta.v ~ 0.01; add.sd <- 0.2
    })
    model({
      ka <- 1.5
      cl <- mix(exp(tcl1 + eta.cl1), p1, exp(tcl2 + eta.cl2))
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }

  nBurn <- 100L
  nEm <- 150L
  for (m in c("parallel", "msaem")) {
    fit <- suppressMessages(suppressWarnings(nlmixr2(
      if (m == "parallel") shared else split,
      dat,
      est = "saem",
      saemControl(
        print = 0,
        seed = 1,
        nBurn = nBurn,
        nEm = nEm,
        covMethod = "",
        calcTables = FALSE,
        mixProbMethod = "regularized",
        mixSampleMethod = m
      )
    )))
    p1 <- unname(fit$env$mixProbabilities[1])
    # the last par_hist column is the proportion the draws used
    hist <- fit$env$saem$par_hist
    pDraw <- hist[, ncol(hist)]
    expect_length(pDraw, nBurn + nEm)
    expect_lt(abs(max(p1, 1 - p1) - 0.8), 0.01)
    # the prior is in full force through the burn-in ...
    expect_lt(abs(abs(pDraw[nBurn] - 0.5) - 0.2), 0.01)
    # ... and gone at the end
    expect_lt(abs(pDraw[nBurn + nEm] - p1), 0.02)
  }
})
