nmTest({
  .genLikMixMod <- function() {
    ini({
      tka <- log(1.57); tcl1 <- log(2); tcl2 <- log(4); tv <- log(31.5)
      p1 <- 0.5
      eta.cl ~ 0.1
      add.sd <- 0.7
      nu <- fix(5)
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p1, exp(tcl2 + eta.cl))
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd) + dt(nu)
    })
  }

  .genLikMixFit <- function(...) {
    suppressMessages(suppressWarnings(nlmixr2(
      .genLikMixMod,
      nlmixr2data::theo_sd,
      est = "saem",
      control = saemControl(nBurn = 5, nEm = 2, print = 0, calcTables = FALSE, covMethod = "", seed = 1042, ...)
    )))
  }

  test_that("a general-likelihood mix() fit samples during burn-in (#1924)", {
    skip_on_cran()
    skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
    # the mixture chains were scored against a zero loss, so every proposal
    # was rejected and nothing moved until the numerical refinement began;
    # soft EM, so the mixture probability is estimated rather than fixed
    for (.ctl in list(list(mixProbMethod = "regularized"), list(mixSampleMethod = "msaem"))) {
      .ph <- do.call(.genLikMixFit, .ctl)$parHistData
      .info <- paste(names(.ctl), unlist(.ctl))
      expect_gt(length(unique(.ph[["V(eta.cl)"]][1:5])), 1L, label = .info)
      expect_gt(length(unique(.ph[["p1"]][1:5])), 1L, label = .info)
    }
  })
})
