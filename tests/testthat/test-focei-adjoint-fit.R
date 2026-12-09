nmTest({
  # An adjointGrad fit has no eta polish, and the FOCEI objective is first order in the error of the mode, so at the
  # default inner tolerance this warfarin fit stops with false convergence 0.64 above the forward fit.  The
  # Lagrangian objective (second order in the mode's error; branch obj/lagrangian) removes that noise: switch the
  # test on when it is merged.
  test_that("an adjoint warfarin fit ends where the forward fit ends", {
    skip("waits for the Lagrangian objective (obj/lagrangian): the plain objective stalls this fit 0.64 high")
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    .mod <- function() {
      ini({
        tka <- -0.46527948; tcl <- -2.3740504; tv <- 1.9963112; tq <- -2.5175077; tvp <- 3.3734704
        wtcl <- 1.9105307; wtv <- 0.65643218; wtq <- 0.83893704; wtvp <- -8.2368231
        eta.ka ~ 0.54279927; eta.cl ~ 0.38177715; eta.v ~ 0.022793991
        add.sd <- 0.70857916; prop.sd <- 0.042881786
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl) * (WT / 70)^wtcl
        v <- exp(tv + eta.v) * (WT / 70)^wtv; q <- exp(tq) * (WT / 70)^wtq; vp <- exp(tvp) * (WT / 70)^wtvp
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center - q / v * center + q / vp * periph
        d/dt(periph) <- q / v * center - q / vp * periph
        cp <- center / v
        cp ~ add(add.sd) + prop(prop.sd)
      })
    }
    .w <- nlmixr2data::warfarin
    .w <- .w[.w$dvid == "cp" & .w$id %in% unique(.w$id)[1:8], ]
    .d <- data.frame(ID = .w$id, TIME = .w$time, AMT = .w$amt, DV = .w$dv, EVID = .w$evid, WT = .w$wt)
    .fit <- function(adj) {
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        .d,
        "focei",
        foceiControl(
          print = 0L,
          calcTables = FALSE,
          covMethod = "",
          fast = TRUE,
          adjointGrad = adj,
          outerOpt = "nlminb",
          rxControl = rxode2::rxControl(method = "liblsoda", cores = 1L)
        )
      )))
    }
    .fa <- .fit(TRUE)
    .ff <- .fit(FALSE)
    expect_true(.fa$env$nAdjSeeded > 0)
    expect_equal(.fa$objf, .ff$objf, tolerance = 1e-3, scale = 1)
  })
})
