# A mu-referenced covariate coefficient on an eta with a subject-constant covariate
# (cl <- exp(tcl + wtcl * log(WT / 70) + eta.cl)) takes its gradient in closed form: the
# eta's row times the subject's covariate scale, with no sensitivity direction of its own.
# Two coefficients on one eta, with distinct scales, check each reads its own scale column.
nmTest({
  test_that("fast gradient: closed-form covariate coefficient matches central differences", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- function() {
      ini({ tka <- 0.45; tcl <- 1.0; tv <- 3.45; wtcl <- 0.75; wt2 <- 0.01; wtv <- 0.5; add.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.07; eta.v ~ 0.02 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + wtcl * log(WT / 70) + wt2 * (WT - 70) + eta.cl)
        v <- exp(tv + wtv * log(WT / 70) + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd) })
    }
    .d <- nlmixr2data::theo_sd
    .rc <- rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
    .ctl <- function(est) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 6,
        maxOuterIterations = 0L,
        rxControl = .rc,
        foceEbeTol = 1e-11,
        maxInnerIterations = 500L,
        interaction = est == "focei",
        foce = "nonmem",
        fast = TRUE,
        # a gradient-only outer optimizer: a fit that forms the analytic outer Hessian (outerOpt = "trust", the
        # default) keeps a direction of its own for each coefficient, so it has no closed-form rows to check
        outerOpt = "nlminb"
      )
    }
    .fit <- function(ui, est) {
      suppressWarnings(suppressMessages(nlmixr2(ui, .d, est, .ctl(est))))
    }
    for (.est in c("focei", "foce")) {
      .f <- .fit(rxode2::rxode2(.m), .est)
      .gs <- .f$env$.foceiGradPooledSetup
      expect_equal(length(.gs$cols$f1), 3L, info = .est) # eta directions only
      expect_length(.gs$gScale, 6L)
      .gAll <- .foceiGradDirect(.f)
      .h <- 1e-3
      for (.p in c("wtcl", "wt2", "wtv")) {
        .v <- .f$finalUi$iniDf$est[.f$finalUi$iniDf$name == .p]
        .ofv <- function(x) {
          .a <- stats::setNames(list(x), .p)
          .fit(do.call(rxode2::ini, c(list(.f$finalUi), .a)), .est)$objf
        }
        .fd <- (.ofv(.v + .h) - .ofv(.v - .h)) / (2 * .h)
        expect_lt(abs(.gAll[[.p]] - .fd), 2e-3 * max(abs(.fd), 1), label = paste(.est, .p))
      }
    }
  })
})
