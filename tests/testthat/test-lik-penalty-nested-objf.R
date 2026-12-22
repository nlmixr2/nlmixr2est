## A penalty left out of the objective comes off it once, also when the method
## takes its objective from a nested FOCEi fit (#1809).

# nolint start: object_usage_linter. ini()/model() are rxode2 NSE blocks.
.likPenNestedMod <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl)
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}
# nolint end

test_that("inObjf = FALSE takes a constant penalty off the objective once", {
  skip_on_cran()
  .ctls <- list(
    focei = foceiControl(print = 0L, covMethod = "", maxOuterIterations = 0L),
    imp = impControl(print = 0L, covMethod = "", nIter = 5L),
    emvi = emviControl(print = 0L, covMethod = "")
  )
  for (.est in names(.ctls)) {
    # a constant 100 on the -2LL scale: the estimates do not move
    .fit <- function(inObjf) {
      .pen <- list(nlmixr2LikPenaltySpec("thetaL2", thetas = "tka", par = c(0, 0, 100), inObjf = inObjf))
      suppressWarnings(nlmixr2(
        .likPenNestedMod,
        nlmixr2data::theo_sd,
        est = .est,
        control = .ctls[[.est]],
        likPenalty = .pen
      ))
    }
    .in <- .fit(TRUE)
    .out <- .fit(FALSE)
    expect_equal(.in$objDf$OBJF - .out$objDf$OBJF, rep(100, nrow(.in$objDf)), tolerance = 1e-6, label = .est)
    expect_equal(.out$likPenalty$population, 100, label = .est)
  }
})
