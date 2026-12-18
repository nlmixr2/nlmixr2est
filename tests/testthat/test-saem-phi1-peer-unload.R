nmTest({
  # setupRx registers the phi1 pred peer without loading it; with an innerHess2
  # peer the pool solve loads only innerHess2, so a post-fit dopred() after an
  # rxUnloadAll() called into the unloaded pred dll and segfaulted (#1938)
  test_that("post-fit saem dopred reloads an unloaded phi1 pred peer", {
    skip_on_cran()
    mLl2 <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        lsd <- fixed(log(0.7))
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        sd <- exp(lsd)
        ll(err) ~ -lsd - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / sd)^2
      })
    }
    .fit <- suppressMessages(nlmixr(
      mLl2,
      nlmixr2data::theo_sd,
      "saem",
      saemControl(
        nBurn = 5,
        nEm = 5,
        print = 0,
        calcTables = FALSE,
        seed = 42,
        phi1Hessian = TRUE
      )
    ))
    .opt <- attr(.fit$saem, "saem.cfg")$opt
    expect_false(is.null(.opt$saemPhi1Hess2))
    expect_false(is.null(.opt$saemPhi1Pred))
    # what the next estimation's rxUnloadAll() does to the unlocked peers
    rxode2::rxSolveFree()
    rxode2::rxAllowUnload(TRUE)
    rxode2::rxUnloadAll()
    # rxUnloadAll() keeps recently used models loaded, so after earlier fits it
    # can leave the peers in place; unload them directly
    rxode2::rxUnload(.opt$saemPhi1Hess2)
    rxode2::rxUnload(.opt$saemPhi1Pred)
    expect_false(rxode2::rxIsLoaded(.opt$saemPhi1Pred))
    expect_true(is.finite(.fit$objf))
    expect_true(rxode2::rxIsLoaded(.opt$saemPhi1Pred))
  })
})
