test_that("msaem fits a combined residual model in a mixture (#2341)", {
  skip_on_cran()

  nSub <- 40L
  tm <- c(0.5, 1, 2, 4, 8, 12, 24)
  dat <- rxode2::rxWithSeed(42, {
    grp <- ifelse(rxode2::rxunif(0, 1, nSub) < 0.5, 1L, 2L)
    eta <- rxode2::rxnorm(0, 0.2, nSub)
    obs <- do.call(
      rbind,
      lapply(seq_len(nSub), function(i) {
        k <- c(1.2, 6)[grp[i]] * exp(eta[i]) / 20
        f <- 16 * 1.1 / (1.1 - k) * (exp(-k * tm) - exp(-1.1 * tm))
        data.frame(
          ID = i,
          TIME = tm,
          AMT = 0,
          EVID = 0,
          DV = f + rxode2::rxnorm(0, 1, length(tm)) * sqrt(0.2^2 + (0.1 * f)^2)
        )
      })
    )
    d <- rbind(
      data.frame(
        ID = seq_len(nSub),
        TIME = 0,
        AMT = 320,
        EVID = 1,
        DV = NA_real_
      ),
      obs
    )
    d[order(d$ID, d$TIME, -d$EVID), ]
  })

  # clearances fixed apart, so a row weighted to the wrong component would
  # inflate the residual error
  mixmod <- function() {
    ini({
      tka <- fix(log(1.1))
      tcl1 <- fix(log(1.2))
      tcl2 <- fix(log(6))
      tv <- fix(log(20))
      p1 <- 0.5
      eta.cl ~ 0.04
      add.sd <- 0.5
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      linCmt() ~ add(add.sd) + prop(prop.sd)
    })
  }

  ctl <- saemControl(
    print = 0,
    nBurn = 150L,
    nEm = 100L,
    calcTables = FALSE,
    covMethod = "",
    mixSampleMethod = "msaem"
  )
  fit <- suppressWarnings(nlmixr2(mixmod, dat, est = "saem", ctl))
  th <- fit$theta
  expect_true(th[["add.sd"]] > 0.14 && th[["add.sd"]] < 0.27)
  expect_true(th[["prop.sd"]] > 0.08 && th[["prop.sd"]] < 0.125)

  # a negligible prop() sends add() through the optimizer; it has to agree with
  # the closed-form add-only estimate
  addOnly <- suppressWarnings(
    nlmixr2(mixmod |> model(linCmt() ~ add(add.sd)), dat, est = "saem", ctl)
  )
  fixProp <- suppressWarnings(
    nlmixr2(mixmod |> ini(prop.sd <- fix(1e-6)), dat, est = "saem", ctl)
  )
  expect_equal(
    fixProp$theta[["add.sd"]] / addOnly$theta[["add.sd"]],
    1,
    tolerance = 0.05
  )
})

test_that("msaem weights combined residual rows by soft memberships (#2341)", {
  skip_on_cran()

  nSub <- 40L
  tm <- c(0.5, 1, 2, 4, 8, 12, 24)
  dat <- rxode2::rxWithSeed(42, {
    grp <- ifelse(rxode2::rxunif(0, 1, nSub) < 0.5, 1L, 2L)
    eta <- rxode2::rxnorm(0, 0.2, nSub)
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
          DV = f + rxode2::rxnorm(0, 1, length(tm)) * sqrt(0.2^2 + (0.1 * f)^2)
        )
      })
    )
    d <- rbind(
      data.frame(
        ID = seq_len(nSub),
        TIME = 0,
        AMT = 320,
        EVID = 1,
        DV = NA_real_
      ),
      obs
    )
    d[order(d$ID, d$TIME, -d$EVID), ]
  })

  mixmod <- function() {
    ini({
      tka <- fix(log(1.1))
      tcl1 <- fix(log(2))
      tcl2 <- fix(log(3.5))
      tv <- fix(log(20))
      p1 <- 0.5
      eta.cl ~ 0.04
      add.sd <- 0.5
      prop.sd <- 0.2
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      linCmt() ~ add(add.sd) + prop(prop.sd)
    })
  }

  ctl <- saemControl(
    print = 0,
    nBurn = 150L,
    nEm = 100L,
    calcTables = FALSE,
    covMethod = "",
    mixSampleMethod = "msaem",
    mixProbMethod = "regularized"
  )
  addOnly <- suppressWarnings(
    nlmixr2(mixmod |> model(linCmt() ~ add(add.sd)), dat, est = "saem", ctl)
  )
  fixProp <- suppressWarnings(
    nlmixr2(mixmod |> ini(prop.sd <- fix(1e-6)), dat, est = "saem", ctl)
  )
  expect_equal(
    fixProp$theta[["add.sd"]] / addOnly$theta[["add.sd"]],
    1,
    tolerance = 0.05
  )

  # the other optimized residual forms run too
  powMod <- mixmod |> model(linCmt() ~ pow(prop.sd, pw)) |> ini(pw <- 1)
  boxMod <- mixmod |> model(linCmt() ~ add(add.sd) + boxCox(lambda))
  boxMod <- boxMod |> ini(lambda <- 0.5)
  for (mod in list(powMod, boxMod)) {
    fit <- suppressWarnings(nlmixr2(mod, dat, est = "saem", ctl))
    expect_true(all(is.finite(fit$theta)))
  }
})
