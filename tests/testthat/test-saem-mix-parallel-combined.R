test_that("parallel weights each component's residual rows by membership (#2358)", {
  skip_on_cran()

  # overlapping components and a small fixed eta variance: memberships stay soft
  # and the etas cannot absorb the difference between the components
  nSub <- 40L
  tm <- c(0.5, 1, 2, 4, 8, 12, 24)
  dat <- rxode2::rxWithSeed(42, {
    grp <- ifelse(rxode2::rxunif(0, 1, nSub) < 0.5, 1L, 2L)
    eta <- rxode2::rxnorm(0, 0.05, nSub)
    obs <- do.call(
      rbind,
      lapply(seq_len(nSub), function(i) {
        k <- c(2, 3.5)[grp[i]] * exp(eta[i]) / 20
        f <- 16 * 1.1 / (1.1 - k) * (exp(-k * tm) - exp(-1.1 * tm))
        data.frame(
          ID = i,
          TIME = tm,
          AMT = 0,
          EVID = 0,
          DV = f + rxode2::rxnorm(0, 2, length(tm))
        )
      })
    )
    d <- rbind(data.frame(ID = seq_len(nSub), TIME = 0, AMT = 320, EVID = 1, DV = NA_real_), obs)
    d[order(d$ID, d$TIME, -d$EVID), ]
  })

  mixmod <- function() {
    ini({
      tka <- fix(log(1.1))
      tcl1 <- fix(log(2))
      tcl2 <- fix(log(3.5))
      tv <- fix(log(20))
      p1 <- 0.5
      eta.cl ~ fix(0.0025)
      add.sd <- 1
      prop.sd <- fix(1e-6)
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      linCmt() ~ add(add.sd) + prop(prop.sd)
    })
  }

  # a negligible prop() sends add() through the optimizer, which has to agree
  # with the closed-form, membership-weighted add-only estimate
  for (method in c("parallel", "msaem")) {
    ctl <- saemControl(
      print = 0,
      nBurn = 150L,
      nEm = 100L,
      calcTables = FALSE,
      covMethod = "",
      mixSampleMethod = method,
      mixProbMethod = "regularized"
    )
    addOnly <- suppressWarnings(nlmixr2(mixmod |> model(linCmt() ~ add(add.sd)), dat, est = "saem", ctl))
    fixProp <- suppressWarnings(nlmixr2(mixmod, dat, est = "saem", ctl))
    expect_equal(fixProp$theta[["add.sd"]] / addOnly$theta[["add.sd"]], 1, tolerance = 0.005, info = method)
  }
})
