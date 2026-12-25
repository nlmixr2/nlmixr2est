# Models with estimated f(), alag(), rate() or dur(), as linCmt() and as ODEs, and data for them
# (test-laplace-lincmt-sweep-hess.R, test-focei-lincmt-outer-hessian.R)

# one compartment (oral: with a depot), etas on cl and v and on each dose parameter
.lcDoseModel <- function(lin, oral, dose, eta = TRUE) {
  .th <- c(alag = -0.9, f = -0.35, rate = 3.7, dur = 0.5)[dose]
  .c <- if (oral) "depot" else "central"
  .ini <- c(
    "tcl <- 0",
    "tv <- 2.3",
    if (oral) "tka <- 0.2",
    "add.sd <- 0.1",
    "prop.sd <- 0.1",
    "eta.cl ~ 0.09",
    "eta.v ~ 0.09",
    sprintf("t%s <- %s", dose, .th),
    if (eta) sprintf("eta.%s ~ 0.04", dose)
  )
  .mod <- c(
    "cl <- exp(tcl + eta.cl)",
    "v <- exp(tv + eta.v)",
    if (oral) "ka <- exp(tka)",
    if (lin) {
      "cp <- linCmt()"
    } else {
      c(
        if (oral) "d/dt(depot) <- -ka * depot",
        paste0("d/dt(central) <- ", if (oral) "ka * depot" else "0", " - cl / v * central"),
        "cp <- central / v"
      )
    },
    sprintf("%s(%s) <- exp(t%s%s)", dose, .c, dose, if (eta) paste0(" + eta.", dose) else ""),
    "cp ~ add(add.sd) + prop(prop.sd)"
  )
  eval(str2lang(paste(c("function() {\nini({", .ini, "})\nmodel({", .mod, "})\n}"), collapse = "\n")))
}
# data of the ODE model with etas and an error that are fixed numbers; no observation next to a start or a stop of a
# dose, where the likelihood has a kink in alag(), rate() and dur()
.lcDoseData <- function(oral, dose = character(0), rate = 0, ss = 0) {
  .c <- if (oral) "depot" else "central"
  .obs <- c(0.15, 1.1, 4.6, 6, 8, 12, 13.6, 17, 19, 24)
  .d <- do.call(
    rbind,
    lapply(1:5, function(i) {
      .d <- rbind(
        data.frame(ID = i, TIME = c(0, 12.5), DV = NA, AMT = c(100, 80), RATE = rate, EVID = 1, CMT = .c),
        data.frame(ID = i, TIME = .obs, DV = 0, AMT = 0, RATE = 0, EVID = 0, CMT = "central")
      )
      .d$SS <- c(ss, rep(0, nrow(.d) - 1L))
      .d$II <- 12 * .d$SS
      .d[order(.d$TIME, -.d$EVID), ]
    })
  )
  .p <- data.frame(id = 1:5, cl = exp(0.3 * sin(1:5)), v = 10 * exp(0.3 * cos(1:5)), ka = 1.2)
  .p$x <- exp(0.15 * sin(3 * 1:5))
  .th <- c(alag = 0.4, f = 0.7, rate = 40, dur = 1.6)[dose]
  .m <- rxode2::rxode2(paste(
    c(
      if (oral) "d/dt(depot) = -ka * depot",
      paste0("d/dt(central) = ", if (oral) "ka * depot" else "0", " - cl / v * central"),
      "cp = central / v",
      sprintf("%s(%s) = %s * x", dose, .c, .th)
    ),
    collapse = "\n"
  ))
  .s <- rxode2::rxSolve(.m, .p, .d, addDosing = FALSE, returnType = "data.frame")
  .d$DV[.d$EVID == 0] <- .s$cp * (1 + 0.1 * sin(7 * seq_along(.s$cp))) + 0.02
  .d
}
