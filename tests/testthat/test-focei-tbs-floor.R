nmTest({
  # An observation whose prediction is 0 (a dose-time sample) is floored by a log-scale
  # transform: its transformed f is constant in eta, so the inner problem must reach the same
  # etas as without that row (#2055).  The eta sensitivity there is 0/0.
  .d <- nlmixr2data::theo_sd
  .dDrop <- .d[.d$EVID != 0 | .d$TIME > 0, ]

  .base <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      # a small sd: a floored row's residual (log(DV) - log(DBL_EPSILON)) then weighs heavily
      add.sd <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .ctl <- function(interaction) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      interaction = interaction,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
    )
  }

  .fit <- function(mod, data, interaction) {
    suppressMessages(suppressWarnings(nlmixr2(mod, data, "focei", .ctl(interaction))))
  }

  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    }
  )

  for (.n in names(.cases)) {
    test_that(paste0("a floored ", .n, " prediction leaves the inner etas as without it"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .m <- .cases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .f1 <- .fit(.m, .d, .int)
        .f0 <- .fit(.m, .dDrop, .int)
        .e1 <- as.matrix(.f1$eta[, -1])
        .e0 <- as.matrix(.f0$eta[, -1])
        # the etas left 0 when the 0/0 sensitivity stopped the inner problem
        expect_true(all(apply(abs(.e1), 2, max) > 1e-2))
        expect_equal(.e1, .e0, tolerance = 1e-6)
      }
    })
  }
})
