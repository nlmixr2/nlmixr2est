# An M4 row whose two cdfs are both near 0 or both near 1 (#2338)
nmTest({
  .part <- c(
    "ll",
    "f",
    "r",
    "ff",
    "fr",
    "rr",
    "fff",
    "ffr",
    "frr",
    "rrr",
    "dv",
    "L",
    "fL",
    "rL",
    "ffL",
    "frL",
    "rrL"
  )

  test_that("the M4 log-likelihood and its partials match 110-digit arithmetic in both tails", {
    # mpmath: cens, dv, lim, f, r, then the log-likelihood and its partials
    # fmt: skip
    ref <- rbind(
      c(1, 2, 0, -20, 0.3, -1.436931899e-61, -9.573041131e-61, -6.705688386e-59, -6.377631953e-60, -4.435491588e-58, -3.084619588e-56, 0, 0, 0, 0, 1.054402403e-59, -9.586719913e-60, -6.338944821e-59, -4.441874902e-57, 0, 0, 0),
      c(1, 2, 0, -9, 0.3, -9.128681705e-30, -6.067677308e-29, -2.028632077e-27, -4.032721213e-28, -1.328111876e-26, -4.372911837e-25, -2.679992002e-27, -8.692102555e-26, -2.817794844e-24, -9.130202637e-23, 3.355441443e-28, -2.748673713e-28, -1.796677347e-27, -6.0169834e-26, -1.173962377e-26, -3.871944908e-25, -1.276731864e-23),
      c(1, 0, 2, -9, 0.3, 66.8661315, -6.646827553, -222.2261815, 0.00393549007, 22.22104273, 1481.481874, 0.001167660183, -0.000467607731, -148.1479531, -14814.8149, -30.1103029, 36.75713046, -3.325189336, -122.2236886, 0.001459263073, 11.11071761, 814.8149325),
      c(1, 2, 0, 0.5, 0.3, -0.003772248228, -0.01877051309, -0.05430915083, -0.08697011867, -0.206315783, -0.4428056389, -0.3635213965, -0.6469052368, -0.7966951027, 0.07966604007, 0.02098537352, -0.002214860429, -0.006052402426, -0.03241400529, -0.008400642305, -0.06330327766, -0.2641901388),
      c(1, 2, 0, 9, 0.3, -85.1395332, -23.47449246, 273.8690787, -3.313638867, 77.78327421, -1820.368461, -0.005432759356, 11.10884508, -518.5195637, 18185.18465, 23.47449246, -1.61519084e-22, 1.053994001e-21, -2.81793066e-20, -6.874664765e-21, 1.802958525e-19, -4.726646045e-18),
      c(1, 2, 0, 40, 0.3, -2411.825385, -126.6929715, 8023.888197, -3.332641674, 422.2222586, -53487.03703, -3.635782844e-05, 11.11110824, -2814.814815, 534851.8519, 126.6929715, 0, 0, 0, 0, 0, 0),
      c(-1, 0, 0.1, -40, 0.3, -2671.87666, 133.3583234, 8890.55486, -3.332709212, -444.4444974, -59264.81749, 3.112104324e-05, 11.1111021, 2962.962217, 592629.5478, -133.3585359, 0.0002124171049, 6.549737602e-05, 0.008744651805, 2.006309834e-05, 0.002460346425, 0.299337928),
      c(-1, 0, 0.1, 20, 0.3, -0.001288391308, 0.0004294180777, -0.02857777859, -0.0001431841671, 0.008098586272, -0.4437731862, 4.778894957e-05, -0.002226615503, 0.09423829181, -3.315764728, -0.08601247411, 0.08558305604, -0.02424886498, 1.614477435, 0.006665586444, -0.3630642385, 18.79785745),
      c(1, 0.002, 0, -9, 0.3, -2.83959289, -0.1070029055, -3.222202979, -0.01207578423, -0.008243026867, 10.45367387, -0.002626923108, 0.0008364262399, 0.07153936106, -67.54013074, 485.1478186, -485.0408157, -1.621256024, -48.99895241, -0.001075443888, 5.332513512, 323.3098616),
      c(1, 1e-06, 0, -20, 0.3, -9.615090214, -0.04992361305, -3.330731547, -0.00248881977, 0.0002425850299, 11.11033948, -0.0002477708777, 3.703664097e-05, 3.088839695e-05, -74.0666657, 999966.667, -999966.6171, -1.66414081, -111.1088883, 0.0002459190258, 5.555271605, 740.7160432),
      c(1, 1e-06, 0, 37, 0.3, -2295.799068, -123.3333317, 7603.888683, -3.333333333, 411.1111056, -50698.14678, 0, 11.11111111, -2740.740704, 506999.9863, 1000061.668, -999938.3346, 1.666598148, -205.5471031, -1.851851849e-06, -5.555098765, 1370.285852)
    )
    for (i in seq_len(nrow(ref))) {
      x <- ref[i, 1:5]
      p <- censRowPartials_(x[1], x[2], x[3], x[4], x[5], 0)
      expect_equal(p$dll, -p$rho[1:2], tolerance = 1e-12)
      got <- setNames(c(p$ll, -p$rho, -p$dv, -p$lim), .part)
      want <- setNames(ref[i, -(1:5)], .part)
      # relative where the value has a size, absolute where the exact value is negligible
      err <- abs(got - want) / pmax(abs(want), 1)
      expect_lt(max(err), 1e-7)
      # the log-likelihood and its first two orders keep their digits however small they are
      expect_lt(max(abs(got[1:6] / want[1:6] - 1)), 1e-6)
      .l <- want[12:17] != 0
      .tol <- 1e-5 * pmax(abs(want[12:17]), 1e-3 * max(abs(want[12:17])))
      expect_true(all(abs(got[12:17] - want[12:17])[.l] < .tol[.l]))
    }
  })

  test_that("the Student-t M4 log-likelihood and score match 110-digit arithmetic in both tails", {
    # fmt: skip
    ref <- rbind(
      c(-1, 0, 1e-08, -100000, 0.3, 1, -43.19324622, 2.000001743e-05, 1.666669572),
      c(-1, 0, 1e-08, 100000, 0.3, 1, -29.93360621, -1e-05, -6.666666666e-11),
      c(1, 0.001, 0, -1000, 1, 5, -12.20607993, 0.0009999884287, -4.285676157e-06),
      c(1, 0.001, 0, 0, 1, 5, -7.183227887, -0.7586133798, -0.4999998),
      c(1, 0.001, 0, 1000, 1, 5, -44.4946048, -0.005999973, 2.499985)
    )
    for (i in seq_len(nrow(ref))) {
      p <- do.call(censRowPartials_, as.list(ref[i, 1:6]))
      expect_equal(p$ll, ref[i, 7], tolerance = 1e-9)
      expect_lt(max(abs(p$dll - ref[i, 8:9])), 1e-7)
    }
    # wide intervals: 1 - F(z1) / F(z2) with a ratio of about 1e-20 and 1e-9
    # fmt: skip
    wide <- rbind(
      c(1, 100000.0, 0, -10, 1, 5, -1.109746486e-20, 5.321346302e-21, -1.134156545e-21),
      c(1, 500, 0, -10, 1, 5, -3.217897052e-9, 1.511627475e-9, -3.287352652e-10),
      c(-1, -300, 2, 15, 0.3, 4, -2.935251046e-6, -8.605747836e-7, -1.148094926e-7),
      c(1, 3, 0, 20, 1, 5, -12.5471948, -0.3243324045, 2.455422671)
    )
    for (i in seq_len(nrow(wide))) {
      p <- do.call(censRowPartials_, as.list(wide[i, 1:6]))
      expect_lt(max(abs(c(p$ll, p$dll) / wide[i, 7:9] - 1)), 1e-6)
    }
  })

  test_that("a t with many degrees of freedom takes the normal M4 form", {
    # width 0.009 is narrow against the t's scale, not against the density's slope there
    a <- censRowPartials_(1, 0.009, 0, -100, 1, 1e12)
    b <- censRowPartials_(1, 0.009, 0, -100, 1, 0)
    expect_equal(a$ll, b$ll, tolerance = 1e-4)
    expect_equal(a$dll, b$dll, tolerance = 1e-4)
    # reversed bounds, in either tail
    for (f in c(-10, 10)) {
      a <- censRowPartials_(1, 0, 2, f, 1, 1e8)
      b <- censRowPartials_(1, 0, 2, f, 1, 0)
      expect_equal(a$ll, b$ll, tolerance = 1e-4)
      expect_equal(a$dll, b$dll, tolerance = 1e-4)
    }
    # bounds that round to the same z: the width times the hazard, about z / (1 + z^2 / nu)
    expect_equal(
      censRowPartials_(1, 2e-11, 0, -5e5, 1, 1e12)$ll,
      log(2e-11 * 5e5 / 1.25),
      tolerance = 1e-3
    )
  })

  test_that("a failed solve's NaN reaches the M4 partials", {
    for (nu in c(0, 5)) {
      expect_true(all(is.nan(censRowPartials_(1, 2, 0, NaN, 1, nu)$dll)))
      expect_true(all(is.nan(censRowPartials_(1, 2, 0, 1, NaN, nu)$dll)))
    }
  })

  test_that("the score of a far M4 row is finite, nonzero and that of the objective", {
    for (cens in c(1, -1)) {
      for (f in c(-60, -45, -12, 12, 45, 60)) {
        dv <- if (cens == 1) 0.05 else 0
        lim <- if (cens == 1) 0 else 0.05
        .ll <- function(f, r) censRowPartials_(cens, dv, lim, f, r, 0)$ll
        p <- censRowPartials_(cens, dv, lim, f, 1, 0)
        h <- 1e-4
        fd <- c(.ll(f + h, 1) - .ll(f - h, 1), .ll(f, 1 + h) - .ll(f, 1 - h))
        fd <- fd / (2 * h)
        expect_true(all(is.finite(p$rho)) && all(p$rho[1:2] != 0))
        expect_equal(p$dll, fd, tolerance = 1e-5)
      }
    }
  })

  test_that("the narrow-interval and tail forms join the general one", {
    # widths either side of the switch, and a bound either side of z = -7
    .rho <- function(w, f) {
      p <- censRowPartials_(1, w, 0, f, 1, 0)
      c(p$ll - log(w), p$rho)
    }
    expect_equal(
      .rho(1e-3 * (1 - 1e-9), 0.3),
      .rho(1e-3 * (1 + 1e-9), 0.3),
      tolerance = 1e-8
    )
    expect_equal(
      .rho(0.5, 7.5 - 1e-10),
      .rho(0.5, 7.5 + 1e-10),
      tolerance = 1e-8
    )
  })

  test_that("the LIMIT partials are 0 once the interval is the whole tail", {
    p <- censRowPartials_(1, 2, 0, -300, 0.3, 0)
    expect_equal(p$lim, rep(0, 6))
    expect_equal(p$ll, 0)
  })

  test_that("an M4 interval of no width stays finite", {
    for (nu in c(0, 5)) {
      p <- censRowPartials_(1, 1, 1, 3, 1, nu)
      expect_true(all(is.finite(unlist(p))))
    }
  })

  test_that("a far M4 row reaches the outer gradient and the etas", {
    skip_on_cran()
    m <- function() {
      ini({
        tcl <- 0
        tv <- 0
        eta.v ~ 0.1
        add.sd <- 0.02
      })
      model({
        cl <- exp(tcl)
        v <- exp(tv + eta.v)
        d / dt(center) <- -cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    # subject 1: a row far above its interval (both cdfs near 0); subject 2: far below it (near 1)
    d <- data.frame(
      ID = rep(1:2, each = 4),
      TIME = rep(c(0, 0.5, 1, 1.5), 2),
      EVID = rep(c(1, 0, 0, 0), 2),
      AMT = rep(c(1, 0, 0, 0), 2),
      DV = c(NA, 0.6, 0.38, 0.05, NA, 0.62, 0.36, 2),
      CENS = c(0, 0, 0, 1, 0, 0, 0, 1),
      LIMIT = c(NA, NA, NA, 0, NA, NA, NA, 1.5)
    )
    f <- suppressMessages(suppressWarnings(nlmixr2(
      m,
      d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        maxOuterIterations = 0L,
        calcTables = FALSE,
        fast = TRUE
      )
    )))
    .ob <- function(th) nlmixr2ObjGrad(f, theta = th, omega = f$omega)
    th <- f$theta
    g <- .ob(th)
    expect_gt(attr(g, "nAnalyticGradDirect"), 0L)
    # the floor moved this by about 1400
    expect_lt(abs(g$objective), 500)
    fd <- vapply(
      names(th),
      function(nm) {
        h <- 1e-5
        tp <- tm <- th
        tp[[nm]] <- tp[[nm]] + h
        tm[[nm]] <- tm[[nm]] - h
        (.ob(tp)$objective - .ob(tm)$objective) / (2 * h)
      },
      numeric(1)
    )
    expect_equal(unname(g$gradient[names(fd)]), unname(fd), tolerance = 1e-3)
    # the row moves the subject's eta, as it does with its interval widened into an M3 row
    d3 <- d
    d3$LIMIT <- NA
    f3 <- suppressMessages(suppressWarnings(
      nlmixr2(m, d3[d3$ID == 1, ], "focei", f$control)
    ))
    expect_equal(f$eta$eta.v[1], f3$eta$eta.v[1], tolerance = 0.02)
  })
})
