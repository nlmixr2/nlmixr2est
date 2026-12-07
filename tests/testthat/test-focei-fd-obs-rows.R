nmTest({
  # focei's finite-difference sensitivities (eventSens = "fd", and a delay()
  # duration in every mode) build one vector entry per observation, which
  # likInner0() reads in its own observation order.  Records that are neither
  # doses nor observations -- evid 2, and the hidden evid 8 stop rxode2 adds at
  # a lagged dose's record time -- must not take an entry, or every later
  # observation reads the sensitivity of the record before it.  The ODE
  # tolerances are tight so that the extra stops these records add leave no
  # visible integration noise.
  .fdRowsCtl <- function(eventSens = "jump", keep = TRUE, inner = 1000L) {
    foceiControl(
      print = 0L,
      maxOuterIterations = 0L,
      maxInnerIterations = inner,
      covMethod = "",
      eventSens = eventSens,
      rxControl = rxode2::rxControl(addlKeepsCov = keep, atol = 1e-11, rtol = 1e-11)
    )
  }
  .fdRowsLag <- function() {
    ini({
      tka <- log(1.5)
      tcl <- log(2.7)
      tv <- log(30)
      tlag <- log(0.1)
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.lag ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      alag(depot) <- exp(tlag + eta.lag)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  # NONMEM-style EVID 1 doses, so addlKeepsCov = FALSE gives each dose a hidden
  # evid 8 stop at its record time and TRUE gives none
  .fdRowsTheo <- function() {
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID == 101] <- 1L
    .d
  }
  .fdRowsObjf <- function(data, ...) {
    .nlmixr(.fdRowsLag, data, "focei", control = .fdRowsCtl(...))$objf
  }

  test_that("hidden evid 8 stops leave the finite-difference eta sensitivity in place", {
    skip_on_cran()
    .d <- .fdRowsTheo()
    # an rxode2 that adds no knots here would make this test pass vacuously
    .nKnot <- sum(
      rxode2::etTrans(
        .d,
        rxode2::rxode2(.fdRowsLag)$simulationModel,
        addlKeepsCov = FALSE
      )$EVID ==
        8L
    )
    skip_if(.nKnot == 0L, "this rxode2 adds no evid 8 knots at lagged doses")
    for (.inner in c(0L, 1000L)) {
      .knots <- .fdRowsObjf(.d, eventSens = "fd", keep = FALSE, inner = .inner)
      .none <- .fdRowsObjf(.d, eventSens = "fd", keep = TRUE, inner = .inner)
      expect_lt(abs(.knots - .none), 1e-8)
      # the analytic (jump) sensitivity is the reference; the finite
      # difference agrees with it to its step error
      .jump <- .fdRowsObjf(.d, eventSens = "jump", keep = TRUE, inner = .inner)
      expect_lt(abs(.none - .jump), if (.inner == 0L) 1e-4 else 2e-4)
    }
  })

  test_that("evid 2 records leave the finite-difference eta sensitivity in place", {
    skip_on_cran()
    .d <- .fdRowsTheo()
    .ids <- unique(.d$ID)
    .e2 <- .d[match(rep(.ids, each = 2), .d$ID), ]
    .e2$TIME <- rep(c(1.5, 4.5), length(.ids))
    .e2$DV <- NA_real_
    .e2$AMT <- 0
    .e2$EVID <- 2L
    .d2 <- rbind(.d, .e2)
    .d2 <- .d2[order(.d2$ID, .d2$TIME, -.d2$EVID), ]
    for (.inner in c(0L, 1000L)) {
      expect_lt(
        abs(
          .fdRowsObjf(.d2, eventSens = "fd", keep = TRUE, inner = .inner) -
            .fdRowsObjf(.d, eventSens = "fd", keep = TRUE, inner = .inner)
        ),
        1e-7
      )
    }
  })

  test_that("mtime() records leave the finite-difference eta sensitivity in place", {
    skip_on_cran()
    # an mtime() record is neither a dose, an observation nor an evid 2 row
    .mtimeMod <- .fdRowsLag()
    .mtimeMod <- rxode2::model(.mtimeMod, mtime(t1) <- 3.3, append = alag(depot))
    .d <- .fdRowsTheo()
    for (.inner in c(0L, 1000L)) {
      .fit <- function(eventSens) {
        .nlmixr(.mtimeMod, .d, "focei", control = .fdRowsCtl(eventSens, inner = .inner))$objf
      }
      .fd <- .fit("fd")
      .jump <- .fit("jump")
      expect_true(is.finite(.fd))
      expect_lt(abs(.fd - .jump), if (.inner == 0L) 1e-4 else 2e-4)
    }
  })

  test_that("a delay() duration's finite-difference sensitivity ignores evid 2 records", {
    skip_on_cran()
    # a delay() duration's eta and theta are finite-differenced in every
    # mode, so this runs on the default event sensitivities
    .delayMod <- function() {
      ini({
        lkel <- log(0.3)
        lv <- log(5)
        lkin <- log(2)
        lTR <- log(6)
        ls <- log(0.5)
        eta.kin ~ 0.05
        eta.TR ~ 0.05
        pkadd <- 0.1
        pdprop <- 0.05
      })
      model({
        kel <- exp(lkel)
        v <- exp(lv)
        kin <- exp(lkin + eta.kin)
        TR <- exp(lTR + eta.TR)
        s <- exp(ls)
        C <- central / v
        R(0) <- kin * TR
        d / dt(central) <- -kel * central
        d / dt(R) <- kin * s * C - kin * s * delay(central, TR) / v
        C ~ add(pkadd) | central
        R ~ prop(pdprop) | R
      })
    }
    .testSeed(7)
    .ev <- rxode2::et(amt = 50, cmt = "central") |>
      rxode2::et(c(0.5, 2, 4, 6, 8, 10, 12, 16, 24)) |>
      rxode2::et(id = 1:6)
    .sim <- rxode2::rxSolve(.delayMod, .ev, returnType = "data.frame", addDosing = TRUE)
    .obs <- .sim$evid == 0
    .pd <- .sim[, c("id", "time", "evid", "amt")]
    .pd$cmt <- ifelse(.obs, "R", "central")
    .pd$dv <- ifelse(.obs, .sim$R * (1 + stats::rnorm(nrow(.sim), 0, 0.05)), NA_real_)
    .pk <- .sim[.obs, c("id", "time", "evid", "amt")]
    .pk$cmt <- "central"
    .pk$dv <- .sim$C[.obs] + stats::rnorm(sum(.obs), 0, 0.1)
    .d <- rbind(.pd, .pk)
    .d <- .d[order(.d$id, .d$time, -.d$evid), ]
    .e2 <- data.frame(
      id = rep(1:6, each = 2),
      time = rep(c(1, 3), 6),
      evid = 2L,
      amt = NA_real_,
      cmt = "central",
      dv = NA_real_
    )
    .d2 <- rbind(.d, .e2)
    .d2 <- .d2[order(.d2$id, .d2$time, -.d2$evid), ]
    .m <- rxode2::rxode2(.delayMod)$foceiModel
    expect_equal(.m$eventEta, c(0L, 1L))
    for (.inner in c(0L, 1000L)) {
      .a <- .nlmixr(.delayMod, .d, "focei", control = .fdRowsCtl(inner = .inner))$objf
      .b <- .nlmixr(.delayMod, .d2, "focei", control = .fdRowsCtl(inner = .inner))$objf
      expect_lt(abs(.a - .b), 5e-5)
    }
  })
})
