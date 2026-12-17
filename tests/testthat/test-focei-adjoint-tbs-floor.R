nmTest({
  # A dose-time observation has f = 0, which a log-scale transform floors: f is then constant,
  # so the analytic outer gradient (forward and adjoint) keeps the subject instead of handing
  # it to the per-subject finite difference (#2055).
  .d <- nlmixr2data::theo_sd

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
  # central differences of the objective in the structural thetas
  .cd <- function(mod, interaction, h = 1e-4) {
    .th <- c(tka = log(1.5), tcl = log(2.7), tv = log(31.5))
    .obj <- function(th) {
      .m <- suppressMessages(do.call(ini, c(list(mod), as.list(th))))
      .fitMsg(.m, .ctl(FALSE, interaction))$fit$objective
    }
    vapply(
      seq_along(.th),
      function(i) {
        .e <- replace(numeric(length(.th)), i, h)
        (.obj(.th + .e) - .obj(.th - .e)) / (2 * h)
      },
      numeric(1)
    )
  }

  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    }
  )

  test_that("a positive prediction below DBL_EPSILON is not floored: it keeps its derivative", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # at the dose time cp = 1e-20 exp(eta.v): log(cp) moves with eta.v, so zeroing it would move the etas
    .m <- suppressMessages(.base() |> model(cp <- center / v + 1e-20 * exp(eta.v)) |> model(cp ~ lnorm(add.sd)))
    .r0 <- .fitMsg(.m, .ctl(FALSE, TRUE))
    .g0 <- .foceiGradDirect(.r0$fit)
    expect_false(is.null(.g0))
    expect_equal(.r0$fit$env$nOuterFdInd, 0L)
    expect_equal(unname(.g0[1:3]), .cd(.m, TRUE), tolerance = 1e-5)
  })

  test_that("when R reads f, a floored row still sends its subject to the finite difference", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- suppressMessages(.base() |> model(cp ~ lnorm(add.sd) + prop(prop.sd)) |> ini(prop.sd <- 0.1))
    .r0 <- .fitMsg(.m, .ctl(FALSE, TRUE))
    .g0 <- .foceiGradDirect(.r0$fit)
    expect_false(is.null(.g0))
    expect_gt(.r0$fit$env$nOuterFdInd, 0L)
    # (the per-subject finite difference's own precision)
    expect_equal(unname(.g0[1:3]), .cd(.m, TRUE), tolerance = 1e-2)
  })

  for (.n in names(.cases)) {
    test_that(paste0("a floored ", .n, " prediction keeps the analytic gradient, FOCEI and FOCE"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .m <- .cases[[.n]]()
      for (.int in c(TRUE, FALSE)) {
        .r0 <- .fitMsg(.m, .ctl(FALSE, .int))
        expect_equal(.r0$fit$env$nOuterFdInd, 0L)
        .g0 <- .foceiGradDirect(.r0$fit)
        expect_false(is.null(.g0))
        # (FOCE with a boxCox transform differs from central differences without the floor too: #2060)
        if (.int || .n == "lnorm") {
          expect_equal(unname(.g0[1:3]), .cd(.m, .int), tolerance = 1e-5)
        }
        skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
        skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "no discrete adjoint engine")
        .r1 <- .fitMsg(.m, .ctl(TRUE, .int))
        expect_false(any(grepl("fitting as with adjointGrad = FALSE", .r1$msg)))
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_equal(.r1$fit$env$nAdjCheck[["failed"]], 0L)
        expect_equal(.r1$fit$env$nOuterFdInd, 0L)
        expect_equal(.foceiGradDirect(.r1$fit), .g0, tolerance = 1e-6)
      }
    })
  }
})
