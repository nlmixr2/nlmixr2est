nmTest({
  # A dose-time sample (f = 0) is floored by a log-scale transform, so its row is constant in
  # eta.  The AGQ node solves and the conditional inner Hessian must treat it so too (#2065).
  .d <- nlmixr2data::theo_sd
  .dDrop <- .d[.d$EVID != 0 | .d$TIME > 0, ]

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

  .cases <- list(
    lnorm = function() suppressMessages(.base() |> model(cp ~ lnorm(add.sd))),
    boxCox = function() {
      suppressMessages(.base() |> model(cp ~ add(add.sd) + boxCox(lam)) |> ini(lam <- fix(0.5)))
    }
  )

  .ctl <- function(..., fast = TRUE) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = fast,
      etaPolish = "none",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, cores = 1L),
      ...
    )
  }
  .fit <- function(mod, data, est, ctl) {
    suppressMessages(suppressWarnings(nlmixr2(mod, data, est, ctl)))
  }

  for (.n in names(.cases)) {
    test_that(paste0("a floored ", .n, " row leaves the conditional inner Hessian's etas as without it"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .m <- .cases[[.n]]()
      .ctlC <- .ctl(innerHessian = "conditional", detHessian = "conditional")
      .e1 <- as.matrix(.fit(.m, .d, "focei", .ctlC)$eta[, -1])
      .e0 <- as.matrix(.fit(.m, .dDrop, "focei", .ctlC)$eta[, -1])
      # the etas stayed at 0 when the floored row's sensitivity reached the Hessian
      expect_true(all(apply(abs(.e1), 2, max) > 1e-2))
      expect_equal(.e1, .e0, tolerance = 1e-6)
    })

    test_that(paste0("a floored ", .n, " row keeps the AGQ node gradient analytic"), {
      skip_on_cran()
      skip_if_not_installed("nlmixr2data")
      .m <- .cases[[.n]]()
      .f1 <- .fit(.m, .d, "agq", .ctl(nAGQ = 3))
      .g1 <- .foceiGradDirect(.f1)
      expect_false(is.null(.g1))
      expect_gt(.f1$env$nAnalyticGradDirect, 0L)
      expect_equal(sum(.f1$env$nGradDecline), 0L)
      expect_equal(.f1$env$nOuterFdInd, 0L)
      # the floored rows add nothing to the structural theta gradient
      .g0 <- .foceiGradDirect(.fit(.m, .dDrop, "agq", .ctl(nAGQ = 3)))
      expect_equal(unname(.g1[1:3]), unname(.g0[1:3]), tolerance = 1e-6)
      # and agree with central differences of the objective (the analytic gradient off);
      # add.sd keeps the floored rows' residual-scale contribution
      .th <- c(tka = log(1.5), tcl = log(2.7), tv = log(31.5), add.sd = 0.7)
      .obj <- function(th) {
        .mm <- suppressMessages(do.call(ini, c(list(.m), as.list(th))))
        .fit(.mm, .d, "agq", .ctl(nAGQ = 3, fast = FALSE))$objective
      }
      .h <- 1e-4
      .cd <- vapply(
        seq_along(.th),
        function(i) {
          .e <- replace(numeric(4), i, .h)
          (.obj(.th + .e) - .obj(.th - .e)) / (2 * .h)
        },
        numeric(1)
      )
      expect_equal(unname(.g1[1:4]), .cd, tolerance = 1e-3)
    })
  }
})
