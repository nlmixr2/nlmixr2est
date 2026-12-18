nmTest({
  # foceiControl(adjointGrad = TRUE) with a transformed DV (#1667): f, R and the data are on the
  # transformed scale, so a fixed transform needs nothing more than the untransformed route.
  .skipAdj <- function() {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
  }
  # a dose-time observation has f = 0, which the log transform floors: keep the observations after the dose
  .d <- nlmixr2data::theo_sd
  .d <- .d[.d$EVID != 0 | .d$TIME > 0, ]

  .base <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(31.5)
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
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

  .ctl <- function(adj, interaction) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      interaction = interaction,
      etaPolish = "none",
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L)
    )
  }
  # the fit and its messages
  .fitMsg <- function(mod, ctl) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, .d, "focei", ctl)),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }

  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    },
    yeoJohnson = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + yeoJohnson(lam)) |> ini(lam <- fix(0.5)))
    }
  )

  for (.n in names(.cases)) {
    test_that(paste0("a fixed ", .n, " transform takes the adjoint route, FOCEI and FOCE"), {
      .skipAdj()
      .m <- .cases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int))
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int))
        expect_false(any(grepl("fitting as with adjointGrad = FALSE", .r1$msg)))
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.r1$fit$env$nAdjCheck[["failed"]], 0L)
        expect_equal(.r0$fit$env$nAdjSeeded, 0L)
        .g1 <- .foceiGradDirect(.r1$fit)
        expect_false(is.null(.g1))
        expect_equal(.g1, .foceiGradDirect(.r0$fit), tolerance = 1e-6)
      }
    })
  }
})
