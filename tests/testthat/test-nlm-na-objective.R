nmTest({
  # A failed ODE solve (NA prediction) used to score 0 in the nlm objective,
  # which beats every real -LL, so the first long step of nlm's line search
  # (solveType "fun"/"grad", a PK model plus an effect-compartment endpoint)
  # was accepted at a point where the solve fails; the fit then stopped with
  # "the ODE solve failed for every subject at the initial estimates".
  .pkpd <- function() {
    ini({
      tka <- log(1.57); tcl <- log(2.72); tv <- log(31.5)
      tke0 <- log(0.5); temax <- log(3)
      pk.prop <- 0.1; pd.sd <- 0.3
    })
    model({
      ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
      ke0 <- exp(tke0); emax <- exp(temax)
      d/dt(depot) <- -ka * depot
      d/dt(central) <- ka * depot - (cl / v) * central
      C2 <- central / v
      d/dt(ce) <- ke0 * (C2 - ce)
      eff <- emax * ce
      C2 ~ prop(pk.prop)
      eff ~ add(pd.sd)
    })
  }

  .sim <- rxode2::rxode2({
    ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv)
    ke0 <- exp(tke0); emax <- exp(temax)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / v) * central
    C2 <- central / v
    d/dt(ce) <- ke0 * (C2 - ce)
    eff <- emax * ce
  })
  .th <- c(tka = log(1.57), tcl = log(2.72), tv = log(31.5), tke0 = log(0.5), temax = log(3))
  .ev <- rxode2::et(amt = 320, cmt = "depot")
  .ev <- rxode2::et(.ev, seq(0.5, 24, by = 2))
  .ev <- rxode2::et(.ev, id = 1:8)
  # the individual parameters are kept in the data, so the "truth" below is the
  # model of the fit (no etas) at its estimates, and only the data come from them
  rxode2::rxWithSeed(42, {
    .s <- rxode2::rxSolve(
      .sim,
      .th,
      .ev,
      omega = lotri::lotri(eta.ka ~ 0.2, eta.cl ~ 0.1),
      addDosing = FALSE,
      returnType = "data.frame"
    )
    .obs <- rbind(
      data.frame(id = .s$id, time = .s$time, dv = .s$C2 * (1 + 0.1 * rxode2::rxnorm(0, 1, nrow(.s))), cmt = "C2"),
      data.frame(id = .s$id, time = .s$time, dv = .s$eff + 0.3 * rxode2::rxnorm(0, 1, nrow(.s)), cmt = "eff")
    )
  })
  .obs$amt <- NA_real_
  .obs$evid <- 0
  .d <- rbind(data.frame(id = 1:8, time = 0, dv = NA_real_, cmt = "depot", amt = 320, evid = 1), .obs)
  .d <- .d[order(.d$id, .d$time, -.d$evid), ]
  .sim0 <- rxode2::rxode2({
    ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)
    ke0 <- exp(tke0); emax <- exp(temax)
    d/dt(depot) <- -ka * depot
    d/dt(central) <- ka * depot - (cl / v) * central
    C2 <- central / v
    d/dt(ce) <- ke0 * (C2 - ce)
    eff <- emax * ce
  })

  # -2 log-likelihood (without the n*log(2*pi) constant, as OBJF) by hand at the fit's estimates
  .hand <- function(fit) {
    .p <- fit$theta
    .sol <- rxode2::rxSolve(.sim0, .p[names(.th)], .ev, addDosing = FALSE, returnType = "data.frame")
    .o <- merge(.obs, .sol[, c("id", "time", "C2", "eff")], by = c("id", "time"))
    .f <- ifelse(.o$cmt == "C2", .o$C2, .o$eff)
    .r <- ifelse(.o$cmt == "C2", (.f * .p[["pk.prop"]])^2, .p[["pd.sd"]]^2)
    sum(log(.r) + (.o$dv - .f)^2 / .r)
  }

  .nlmFit <- function(st, ...) {
    suppressWarnings(suppressMessages(nlmixr2(
      .pkpd,
      .d,
      est = "nlm",
      control = nlmControl(print = 0, iterlim = 1, calcTables = FALSE, solveType = st, ...)
    )))
  }

  for (.st in c("fun", "grad", "hessian")) {
    # nlm's first step is long (stepmax is large): it ends where the solve may fail
    test_that(paste0("nlm solveType = '", .st, "': a failed solve is not an improvement"), {
      .fit <- .nlmFit(.st)
      expect_true(is.finite(.fit$objDf$OBJF))
      # the step does reach a failed solve (the hessian route steps elsewhere)
      if (.st != "hessian") expect_true(any(grepl("1e10", .fit$runInfo, fixed = TRUE)))
    })
    # a bounded step stays where the model solves: OBJF is the hand -2LL
    test_that(paste0("nlm solveType = '", .st, "': two endpoints with an effect compartment"), {
      .fit <- .nlmFit(.st, stepmax = 0.5)
      expect_equal(.fit$objDf$OBJF, .hand(.fit), tolerance = 1e-4)
    })
  }
})
