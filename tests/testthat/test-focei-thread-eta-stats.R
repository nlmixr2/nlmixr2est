nmTest({
  # Regression: the eta mean/variance (Welford) that the Eq-48 warm start's etaInBound()
  # bound uses were accumulated across the serial inner solves outside the main loop
  # (the analytic gradient's) when cores == 1, but recomputed from scratch when
  # cores > 1.  The warm start of the next objective, hence the objective and the gradient
  # (to the inner tolerance), then depended on the thread count.
  test_that("objective and gradient after a gradient call do not depend on cores", {
    skip_on_cran()
    mod <- function() {
      ini({
        tka <- 0.3; tktr <- 1.2; tcl <- -1.0; tv <- 2.5; tq1 <- -0.8; tvp1 <- 3.0; tq2 <- -1.6; tvp2 <- 3.5
        eta.cl ~ 0.15; eta.v ~ 0.08; eta.ka ~ 0.2; eta.q1 ~ 0.1
        add.sd <- 0.2; prop.sd <- 0.1
      })
      model({
        ka <- exp(tka + eta.ka); ktr <- exp(tktr); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        q1 <- exp(tq1 + eta.q1); vp1 <- exp(tvp1); q2 <- exp(tq2); vp2 <- exp(tvp2)
        d/dt(depot) <- -ktr * depot
        d/dt(tr) <- ktr * depot - ka * tr
        d/dt(center) <- ka * tr - cl / v * center - q1 / v * center + q1 / vp1 * p1 -
          q2 / v * center + q2 / vp2 * p2
        d/dt(p1) <- q1 / v * center - q1 / vp1 * p1
        d/dt(p2) <- q2 / v * center - q2 / vp2 * p2
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    dat <- read.csv(test_path("data-eta-sd-threads.csv"), stringsAsFactors = FALSE)
    run <- function(cores) {
      st <- new.env()
      hook <- function(par, fn, gr, ...) {
        p1 <- par * (1 + 0.0015 * ifelse(seq_along(par) %% 2 == 1, 1, -1))
        fn(par)
        gr(par) # the gradient call leaves the warm-start state
        st$f <- fn(p1)
        st$g <- gr(p1)
        list(x = par, convergence = 0L, message = "probe")
      }
      suppressMessages(nlmixr2(
        mod,
        dat,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          sigdig = 3L,
          fast = TRUE,
          maxInnerIterations = 1000L,
          outerOpt = hook,
          # liblsoda is thread-safe, so cores = 2 takes innerOpt()'s parallel path
          rxControl = rxode2::rxControl(cores = cores, method = "liblsoda")
        )
      ))
      st
    }
    one <- run(1L)
    two <- run(2L)
    expect_identical(as.numeric(one$f), as.numeric(two$f))
    expect_identical(as.numeric(one$g), as.numeric(two$g))
  })
})
