# The nlm family translates the data for its sensitivity model and solves the
# prediction model over that table; each model has to read the endpoint (CMT)
# column in its own compartment numbering.

.endpointData <- function(constant) {
  d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      time <- c(1, 2, 3, 4, 6, 8)
      wt <- c(1, 1, 1.5, 1.5, 1.5, 1) + i / 10
      if (constant) {
        wt[] <- wt[1]
      }
      dv <- 3 * exp(-0.1 * time) + 0.1 * sin(time * i)
      rbind(
        data.frame(id = i, time = 0, evid = 1, amt = 100, wt = wt[1], dv = 0, cmt = "central"),
        data.frame(id = i, time = time, evid = 0, amt = 0, wt = wt, dv = dv, cmt = "cp"),
        data.frame(id = i, time = time, evid = 0, amt = 0, wt = wt, dv = 2 * dv + 0.05, cmt = "cp2")
      )
    })
  )
  d[order(d$id, d$time, d$evid != 1), ]
}

.endpointLinCmt <- function() {
  ini({
    tcl <- log(3)
    tv <- log(30)
    sd <- 0.3
    sd2 <- 0.3
  })
  model({
    cl <- exp(tcl) * wt
    v <- exp(tv)
    cp <- linCmt()
    cp2 <- cp * 2
    cp ~ add(sd)
    cp2 ~ add(sd2)
  })
}

.endpointOde <- function() {
  ini({
    tcl <- log(3)
    tv <- log(30)
    sd <- 0.3
    sd2 <- 0.3
  })
  model({
    cl <- exp(tcl) * wt
    v <- exp(tv)
    d/dt(central) <- -cl / v * central
    cp <- central / v
    cp2 <- cp * 2
    cp ~ add(sd)
    cp2 ~ add(sd2)
  })
}

# at the initial estimates: the prediction solve, the sensitivity solve, its
# gradient and central differences of the prediction solve
.endpointEval <- function(mod, data, eventSens = "jump") {
  ui <- rxode2::.copyUi(rxode2::assertRxUi(mod))
  ctl <- nlmControl(
    print = 0L,
    solveType = "grad",
    eventSens = eventSens,
    rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12)
  )
  ui$control <- ctl
  ret <- new.env(parent = emptyenv())
  .foceiPreProcessData(data, ret, ui, ctl$rxControl)
  on.exit(.nlmFreeEnv())
  p <- setNames(ui$nlmParIni, ui$nlmParName)
  x <- .nlmSetupEnv(p, ui, ret$dataSav, ui$nlmSensModel, ctl)$par.ini + 0
  pred <- sum(nlmSolveR(x))
  full <- .nlmixrNlmFunC(x)
  fd <- vapply(
    seq_along(x),
    function(i) {
      e <- replace(numeric(length(x)), i, 1e-5)
      (sum(nlmSolveR(x + e)) - sum(nlmSolveR(x - e))) / 2e-5
    },
    numeric(1)
  )
  list(pred = pred, obj = as.numeric(full), grad = as.numeric(attr(full, "gradient")), fd = fd)
}

test_that("with several endpoints the nlm prediction and sensitivity solves agree", {
  skip_on_cran()

  for (constant in c(TRUE, FALSE)) {
    d <- .endpointData(constant)
    mods <- list(ode = .endpointOde)
    if (constant || .rxFoceiLinCmtCarryCapable()) {
      mods$linCmt <- .endpointLinCmt
    }
    for (m in names(mods)) {
      info <- paste(m, if (constant) "constant" else "changing", "covariate")
      r <- .endpointEval(mods[[m]], d)
      expect_equal(r$pred, r$obj, tolerance = 1e-6, info = info)
      expect_equal(r$grad, r$fd, tolerance = 1e-4, info = info)
    }
  }
})

test_that("with several endpoints a finite-differenced event parameter has its gradient", {
  skip_on_cran()

  mod <- function() {
    ini({
      tcl <- log(3)
      tv <- log(30)
      tf <- 0
      sd <- 0.3
      sd2 <- 0.3
    })
    model({
      cl <- exp(tcl) * wt
      v <- exp(tv)
      d/dt(central) <- -cl / v * central
      f(central) <- exp(tf)
      cp <- central / v
      cp2 <- cp * 2
      cp ~ add(sd)
      cp2 ~ add(sd2)
    })
  }
  r <- .endpointEval(mod, .endpointData(FALSE), eventSens = "fd")
  # the event parameter's own difference is a one-sided one
  expect_equal(r$grad, r$fd, tolerance = 1e-2)
})

test_that("nlm, nlminb and bobyqa fit several endpoints, linCmt() as the ODE model", {
  skip_on_cran()

  for (constant in c(TRUE, FALSE)) {
    if (!constant && !.rxFoceiLinCmtCarryCapable()) {
      next
    }
    d <- .endpointData(constant)
    for (est in c("nlm", "nlminb", "bobyqa")) {
      info <- paste(est, if (constant) "constant" else "changing", "covariate")
      ode <- suppressMessages(suppressWarnings(nlmixr2(.endpointOde, d, est, list(print = 0L))))
      lin <- suppressMessages(suppressWarnings(nlmixr2(.endpointLinCmt, d, est, list(print = 0L))))
      expect_equal(lin$theta[c("tcl", "tv")], ode$theta[c("tcl", "tv")], tolerance = 0.01, info = info)
      # both leave the initial estimates, towards a half lower clearance
      expect_lt(ode$theta[["tcl"]], 1.05)
      expect_lt(lin$theta[["tcl"]], 1.05)
    }
  }
})
