nmTest({
  .mod <- function() {
    ini({
      tk <- log(0.5)
      tk2 <- log(0.3)
      add.sd <- 1
      eta.k ~ 0.01
    })
    model({
      splitBolus(depot, depot, central)
      k <- exp(tk + eta.k)
      k2 <- exp(tk2)
      d/dt(depot) <- -k * depot
      d/dt(central) <- k * depot - k2 * central
      cp <- central
      cp ~ add(add.sd)
    })
  }

  .dat <- function(amt, ss, ii) {
    set.seed(1)
    do.call(
      rbind,
      lapply(1:4, function(i) {
        data.frame(
          ID = i,
          TIME = c(rep(0, length(amt)), 0.5, 1, 1.5, 3),
          AMT = c(amt, 0, 0, 0, 0),
          EVID = c(rep(1, length(amt)), 0, 0, 0, 0),
          SS = c(ss, 0, 0, 0, 0),
          II = c(ii, 0, 0, 0, 0),
          CMT = c(rep("depot", length(amt)), rep("central", 4)),
          DV = c(rep(0, length(amt)), c(160, 130, 100, 45) + rnorm(4))
        )
      })
    )
  }

  # the fit's IPRED of the first subject against rxSolve() of the untranslated data
  .check <- function(d, est, control) {
    .fit <- suppressWarnings(suppressMessages(nlmixr2(.mod, d, est, control = control)))
    .s <- as.data.frame(.fit)
    .eta <- if (is.null(.s$eta.k)) 0 else .s$eta.k[.s$ID == 1][1]
    .sim <- rxode2::rxode2("splitBolus(depot,depot,central)\nd/dt(depot)=-k*depot\nd/dt(central)=k*depot-k2*central")
    .ref <- rxode2::rxSolve(
      .sim,
      c(k = exp(.fit$theta[["tk"]] + .eta), k2 = exp(.fit$theta[["tk2"]])),
      d[d$ID == 1, c("TIME", "AMT", "EVID", "SS", "II", "CMT")],
      returnType = "data.frame"
    )
    expect_equal(.s$IPRED[.s$ID == 1], .ref$central, tolerance = 1e-4)
  }

  for (.n in c("steady state", "several doses at one time")) {
    local({
      .d <- if (.n == "steady state") {
        .dat(100, 1, 2)
      } else {
        .dat(c(100, 40, 30, 20, 10), rep(0, 5), rep(0, 5))
      }
      test_that(paste0("splitBolus() fit predictions: ", .n), {
        .check(.d, "posthoc", list())
        .check(.d, "focei", foceiControl(print = 0, maxOuterIterations = 0, covMethod = ""))
        .check(.d, "saem", saemControl(print = 0, nBurn = 3, nEm = 3, covMethod = "", calcTables = TRUE))
      })
    })
  }
})
