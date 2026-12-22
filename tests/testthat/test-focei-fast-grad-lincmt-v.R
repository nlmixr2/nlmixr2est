# fast = TRUE analytic outer gradient of linCmt() models with an eta on a V that is not
# mu-referenced (V <- TVV*exp(eta.v), CL/V parameterization): the theta entries were wrong
# because rxFromSE() printed a spliced `V` expression without grouping (a/(b*c) as a/b*c).
# The gradient agrees with central differences and the fast fit reaches the default objective.

nmTest({
  # needs the rxode2 fix (rxode2#2637) that keeps a spliced Subs() operand grouped
  .skipNoSubsFix <- function() {
    testthat::skip_if_not(
      identical(gsub(" ", "", rxode2::rxFromSE("Subs(a/b, b, c*d)")), "a/(c*d)"),
      "rxode2 lacks the rxFromSE() Subs grouping fix"
    )
  }
  .lcVMod <- function() {
    ini({
      TVCL <- 2.7
      TVV <- 31.5
      TVKA <- 1.5
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      CL <- TVCL
      V <- TVV * exp(eta.v)
      KA <- TVKA
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }

  test_that("linCmt() with V <- TVV*exp(eta.v): analytic gradient matches central differences", {
    skip_on_cran()
    .skipNoSubsFix()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    .ctl <- function(...) {
      foceiControl(print = 0L, covMethod = "", sigdig = 4, maxOuterIterations = 0L, maxInnerIterations = 300L, ...)
    }
    ph <- suppressMessages(nlmixr2(.lcVMod, d, "focei", .ctl(fast = TRUE)))
    g <- .foceiGradDirect(ph)
    expect_false(is.null(g))
    expect_gt(attr(nlmixr2ObjGrad(ph), "nAnalyticGradDirect"), 0)
    base <- fixef(ph)
    ofvAt <- function(nm, val) {
      ui2 <- do.call(rxode2::ini, c(list(ph$finalUi), setNames(list(val), nm)))
      suppressMessages(suppressWarnings(nlmixr2(ui2, d, "focei", .ctl())))$objf
    }
    fd <- vapply(
      names(base),
      function(nm) {
        h <- 1e-3 * max(abs(base[[nm]]), 1)
        (ofvAt(nm, base[[nm]] + h) - ofvAt(nm, base[[nm]] - h)) / (2 * h)
      },
      numeric(1)
    )
    expect_lt(max(abs(unname(g[names(base)]) - unname(fd)) / pmax(abs(unname(fd)), 1)), 1e-3)
  })

  test_that("linCmt() with V <- TVV*exp(eta.v): the fast fit reaches the default objective", {
    skip_on_cran()
    .skipNoSubsFix()
    skip_if_not_installed("nlmixr2data")
    d <- nlmixr2data::theo_sd
    fast <- suppressMessages(nlmixr2(.lcVMod, d, "focei", foceiControl(print = 0L, covMethod = "", fast = TRUE)))
    ref <- suppressMessages(nlmixr2(.lcVMod, d, "focei", foceiControl(print = 0L, covMethod = "")))
    expect_lt(fast$objf, ref$objf + 0.1)
  })
})
