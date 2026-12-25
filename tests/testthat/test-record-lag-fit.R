nmTest({
  # dose, infusion stop, addl repeat; a missing DV and a missing covariate
  .recLagData <- function() {
    .d <- do.call(
      rbind,
      lapply(1:4, function(i) {
        data.frame(
          id = i,
          time = c(0.5, 1, 1.3, 2.5, 6, 6.3, 7.7, 9),
          evid = c(0, 1, 0, 0, 0, 0, 0, 0),
          amt = c(0, 10, 0, 0, 0, 0, 0, 0),
          rate = c(0, 10 / (2.2 + i / 2), 0, 0, 0, 0, 0, 0),
          addl = c(0, 1, 0, 0, 0, 0, 0, 0),
          ii = c(0, 4.5, 0, 0, 0, 0, 0, 0)
        )
      })
    )
    .d$wt <- 10 + sin(3 * .d$time + .d$id)
    .d$dv <- ifelse(.d$evid == 0, 3 + sin(.d$time + .d$id), 0)
    .d$dv[.d$id == 2 & .d$time == 2.5] <- NA
    .d$wt[.d$id == 3 & .d$time == 6] <- NA
    .d
  }

  .recLagFit <- function(term, data, est, eta = TRUE) {
    .txt <- paste0(
      "function() {
        ini({ tv <- log(3); ",
      if (eta) "eta.v ~ 0.04; ",
      "sd <- 1 })
        model({
          v <- exp(tv",
      if (eta) " + eta.v",
      ")
          mtime(m1) <- 5
          d/dt(central) <- -0.1 * central
          cp <- central / v + 0.1 * ",
      term,
      "
          cp ~ add(sd)
        })
      }"
    )
    .ctl <- switch(
      est,
      focei = foceiControl(print = 0, maxOuterIterations = 0, covMethod = ""),
      saem = saemControl(print = 0, nBurn = 5, nEm = 5, seed = 42),
      nlm = nlmControl(print = 0),
      nlme = nlmeControl(verbose = FALSE, returnObject = TRUE)
    )
    suppressWarnings(suppressMessages(nlmixr2(eval(parse(text = .txt)), data, est, control = .ctl)))
  }

  test_that("a fit reads the lag() of a covariate that rxSolve() reads", {
    skip_if_not(
      "recLag" %in% names(rxode2::rxModelVars("a <- 1")$flags),
      "this rxode2 counts the records it adds"
    )
    .d <- .recLagData()
    .s <- rxode2::rxSolve(
      rxode2::rxode2("pw <- lag0(wt, 1)\nd/dt(central) <- -0.1 * central"),
      NULL,
      .d,
      addDosing = TRUE,
      returnType = "data.frame"
    )
    .d$pwv <- 0
    for (.i in which(.d$evid == 0)) {
      .d$pwv[.i] <- .s$pw[.s$id == .d$id[.i] & .s$time == .d$time[.i] & .s$evid %in% c(0, 2)][1]
    }
    .d$pwv[is.na(.d$pwv)] <- 0
    for (.est in c("focei", "saem", "nlm", "nlme")) {
      .lag <- .recLagFit("lag0(wt, 1)", .d, .est, eta = .est != "nlm")
      .ref <- .recLagFit("pwv", .d, .est, eta = .est != "nlm")
      expect_equal(.lag$objf, .ref$objf, tolerance = 1e-5, info = .est)
      expect_equal(.lag$theta, .ref$theta, tolerance = 1e-4, info = .est)
      expect_equal(.lag$IPRED, .ref$IPRED, tolerance = 1e-4, info = .est)
    }
  })
})
