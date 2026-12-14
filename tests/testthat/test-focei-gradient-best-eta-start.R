nmTest({
  # The analytic outer gradient solves the inner problems at the point the outer search holds.  When the
  # last objective call was a rejected trial, the subjects used to restart from that trial's ETAs: a
  # subject with a second inner mode stayed in it, the objective seen after the gradient call was far
  # above the value the optimizer had compared, and the line search ended in "false convergence".  The
  # gradient solve now starts from the ETAs of the lowest evaluation when theta is that evaluation's.
  bi <- function() {
    ini({
      la <- 0
      cc <- 0.2
      addSd <- 0.1
      eta.x ~ 1
    })
    model({
      f <- exp(la) * (eta.x - cc)^2
      f ~ add(addSd)
    })
  }
  n <- 20
  d <- data.frame(ID = rep(1:n, each = 4), TIME = rep(1:4, n))
  d$DV <- rxode2::rxWithSeed(1, {
    rep(rxode2::rxunif(0.8, 1.2, n), each = 4) + rxode2::rxnorm(0, 0.1, nrow(d))
  })

  test_that("the gradient call at the lowest evaluation starts from its ETAs", {
    skip_on_cran()
    seen <- numeric(0)
    opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      par2 <- par
      par2[2] <- par2[2] + 0.5
      seen <<- c(seen, fn(par)) # the lowest evaluation (primary mode)
      fn(par2) # a rejected trial that carries the ETAs into the other mode
      gr(par) # the gradient at the held point
      seen <<- c(seen, fn(par)) # the objective right after it
      list(x = par, convergence = 0L, message = "probe")
    }
    fit <- suppressMessages(nlmixr2(
      bi,
      d,
      "focei",
      control = foceiControl(
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        outerOpt = opt,
        resetEtaP = 1e-10,
        scaleLinear = "inverse"
      )
    ))
    expect_gt(fit$env$nAnalyticGradDirect, 0)
    expect_equal(length(seen), 2L)
    expect_equal(seen[2], seen[1], tolerance = 1e-6)
  })

  test_that("a warfarin FOCE fit whose line search rejects a trial is not stalled by a second inner mode", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    w <- nlmixr2data::warfarin
    w <- w[w$dvid == "cp" & w$id <= 8, ]
    w <- data.frame(ID = w$id, TIME = w$time, AMT = w$amt, DV = w$dv, EVID = w$evid, WT = w$wt)
    warf <- function() {
      ini({
        tka <- 0.93075351; tcl <- -2.50337057; tv <- 2.02864363; tq <- -2.53821697; tvp <- 6.2223453
        wtcl <- 1.83016634; wtv <- 0.68674562; wtq <- 0.68833058; wtvp <- -15.14970339
        eta.ka ~ 1.49999247; eta.cl ~ 0.49999781; eta.v ~ 0.02018999
        add.sd <- 0.20224399; prop.sd <- 0.09270357
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v) * (WT / 70)^wtv
        q <- exp(tq) * (WT / 70)^wtq
        vp <- exp(tvp) * (WT / 70)^wtvp
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    # a gradient-only quasi-Newton outer search, tight ODE solves and a tight inner tolerance
    gradOnly <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      control$hessian <- NULL
      .nlminb(par, fn, gr, lower, upper, control)
    }
    fit <- function(...) {
      suppressMessages(nlmixr2(
        warf,
        w,
        "focei",
        control = foceiControl(
          print = 0,
          covMethod = "",
          calcTables = FALSE,
          interaction = FALSE,
          foce = "nonmem",
          sigdig = 3,
          fast = TRUE,
          outerOpt = gradOnly,
          trustFterm = 1e-7,
          trustMterm = 1e-7,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10),
          ...
        )
      ))
    }
    f <- fit()
    cold <- fit(mceta = 0L)
    # it used to stop at 69.56 with "false convergence" (the cold-start fit reaches 67.74)
    expect_gt(f$env$nAnalyticGradDirect, 0)
    expect_lt(f$objf, 68)
    expect_equal(f$objf, cold$objf, tolerance = 1e-3)
  })
})
