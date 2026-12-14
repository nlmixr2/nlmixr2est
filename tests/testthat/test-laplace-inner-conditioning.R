nmTest({
  # A subject whose inner Hessian is nearly singular (here warfarin subject 6 at this start: smallest
  # eigenvalue ~4e-4 at the mode) has an objective error of about |H^-1 g| / lambda_min: log det H moves
  # with the mode like 1/lambda, however small n1qn1's own step test was.  The objective at one theta
  # then depended on where the inner solve started (spread 0.9 over warm starts at the default sigdig).
  test_that("the Laplace objective of an ill-conditioned subject does not depend on the inner start", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    w <- nlmixr2data::warfarin
    w <- w[w$dvid == "cp" & w$id <= 8, ]
    w <- data.frame(ID = w$id, TIME = w$time, AMT = w$amt, DV = w$dv, EVID = w$evid, WT = w$wt)
    warfll <- function() {
      ini({
        tka <- -0.06643339; tcl <- -2.276631; tv <- 2.05028984; tq <- -2.65305812; tvp <- 2.32506385
        wtcl <- 0.78075218; wtv <- 0.81147571; wtq <- 0.8906723; wtvp <- 0.96452617
        lsd <- -0.22204098
        eta.ka ~ 0.5576258; eta.cl ~ 0.23691031; eta.v ~ 0.04345068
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
        ll(err) ~ -0.5 * log(2 * pi) - lsd - 0.5 * ((DV - cp) / exp(lsd))^2
      })
    }
    v <- numeric(0)
    opt <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      z <- rxode2::rxWithSeed(11, rxode2::rxnorm(n = 12L * length(par)))
      z <- matrix(z, nrow = 12L)
      fn(par)
      fn(par)
      for (k in 1:12) {
        fn(par + 0.02 * z[k, ] * pmax(abs(par), 0.3))
        v <<- c(v, fn(par))
      }
      list(x = par, convergence = 0L, message = "probe")
    }
    suppressMessages(nlmixr2(
      warfll,
      w,
      "laplace",
      control = laplaceControl(
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        outerOpt = opt,
        rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
      )
    ))
    expect_length(v, 12L)
    # 0.89 before; 6e-6 at sigdig 8
    expect_lt(diff(range(v)), 0.05)
  })
})
