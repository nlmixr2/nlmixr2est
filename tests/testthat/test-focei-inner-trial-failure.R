# A failed ODE solve at a line-search TRIAL of the n1qn1 inner optimisation (an explicit RK
# method on a stiff trial point, here ka = exp(10)) is a barrier the search backtracks from; it
# used to stop the subject at a non-mode eta (the search stopped at eta.ka = -1 instead of the mode -1.646).
test_that("explicit RK inner optimisation reaches the mode when a trial solve fails", {
  skip_on_cran()
  d <- data.frame(
    ID = 1L,
    TIME = c(0, 0.5, 1, 2, 3, 6, 9, 12, 24, 36, 48, 72),
    AMT = c(100, rep(0, 11)),
    DV = c(0, 0, 1.9, 3.3, 6.6, 9.1, 10.8, 8.6, 5.6, 4.0, 2.7, 0.8),
    EVID = c(1L, rep(0L, 11)),
    WT = 66.7
  )
  mod <- function() {
    ini({ tka <- -0.0273; tcl <- -2.2157; tv <- 1.9681; tq <- -2.7314; tvp <- 2.4059
      eta.ka ~ 0.9036; eta.cl ~ 0.2019; eta.v ~ 0.0457; add.sd <- 0.5706; prop.sd <- 0.0802 })
    model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^0.7721
      v <- exp(tv + eta.v) * (WT / 70)^0.8726; q <- exp(tq) * (WT / 70)^0.8243; vp <- exp(tvp) * (WT / 70)^1.0008
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
      d/dt(periph) <- q / v * center - q / vp * periph
      cp <- center / v; llsd <- sqrt(add.sd^2 + (prop.sd * cp)^2)
      ll(err) ~ -0.5 * log(2 * pi) - log(llsd) - 0.5 * ((DV - cp) / llsd)^2 })
  }
  eta <- function(m) {
    ctl <- laplaceControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      maxInnerIterations = 1000L,
      rxControl = rxode2::rxControl(method = m, atol = 1e-10, rtol = 1e-10)
    )
    f <- suppressMessages(suppressWarnings(nlmixr2(mod, d, "laplace", ctl)))
    unlist(f$eta[1, -1])
  }
  # the mode (verified on a grid of the subject objective): eta.ka = -1.646
  for (m in c("dop853", "liblsoda")) {
    expect_equal(eta(m)[["eta.ka"]], -1.646, tolerance = 1e-3)
  }
})
