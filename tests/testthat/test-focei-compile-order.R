# The events FD model is handed to the compiler before the outer model's long symbolic build, so its C compile
# (rxode2.compile.async) overlaps that work instead of trailing it.
nmTest({
  test_that("the events FD model is compiled before the outer model is built", {
    # a random constant in model() makes the model new: no bundle cached by an earlier fit of the session is reused
    # (the cache key holds the model lines, not the initial estimates)
    .k <- signif(runif(1, 1, 2), 8)
    .f <- eval(parse(
      text = paste0(
        "function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v * ",
        .k,
        "
        cp ~ add(add.sd)
      })
    }"
      ),
      keep.source = TRUE
    ))
    .roles <- character()
    .orig <- nlmixr2est:::.nlmixr2estRxode2
    testthat::local_mocked_bindings(
      .nlmixr2estRxode2 = function(txt, role = NA_character_, ...) {
        .roles <<- c(.roles, role)
        .orig(txt, role, ...)
      },
      .package = "nlmixr2est"
    )
    suppressMessages(suppressWarnings(
      nlmixr2(
        .f,
        nlmixr2data::theo_sd,
        "focei",
        foceiControl(fast = TRUE, print = 0L, maxOuterIterations = 0L, covMethod = "")
      )
    ))
    expect_true(all(c("rxPredNoLhs", "rxOuter") %in% .roles))
    expect_lt(match("rxPredNoLhs", .roles), match("rxOuter", .roles))
  })
})
