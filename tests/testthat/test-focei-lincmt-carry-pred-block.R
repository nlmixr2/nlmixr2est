# A pred-only model solved in the shared pool of a sensitivity model with
# linCmt() carry states has to carry the same states: rxode2 takes the linCmt()
# layout from the pool's model, and a narrower pred-only model got a negative
# ODE count, which liblsoda refused from inside the parallel solve (an R error
# raised off the main thread, which took R down with more than one core).
# est = "nlm" reaches it with a covariate on a linCmt() parameter, and focei
# with eventSens = "fd" through its finite-difference model.

.carryPredMod <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl) * (wt / 70)^0.75
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

# six subjects, wt either constant or stepping up twice
.carryPredDat <- function(varying) {
  .d <- do.call(
    rbind,
    lapply(1:6, function(i) {
      .t <- c(0, 3, 7, 15, 24, 30, 41, 50) + (i - 1) * 0.5
      .w0 <- 60 + 5 * i
      data.frame(
        id = i,
        time = .t,
        amt = c(100, 0, 100, 0, 100, 0, 100, 0),
        evid = c(1, 0, 1, 0, 1, 0, 1, 0),
        cmt = 1,
        wt = if (varying) ifelse(.t < 20, .w0, ifelse(.t < 40, .w0 + 15, .w0 + 30)) else .w0
      )
    })
  )
  set.seed(42)
  .d$dv <- ifelse(.d$evid == 0, 5 + stats::rnorm(nrow(.d), 0, 0.3), 0)
  .d
}

.carryPredNlm <- function(model, data, carry, cores = 1L) {
  .nlmixr(
    model,
    data,
    est = "nlm",
    control = nlmControl(
      print = 0,
      linCmtSensCarry = carry,
      rxControl = rxode2::rxControl(
        cores = cores,
        covsInterpolation = "nocb",
        atol = 1e-10,
        rtol = 1e-10
      )
    )
  )
}

# the package this run tests, for a child process: a namespace that
# devtools::load_all() made carries .__DEVTOOLS__
.carryPredChildPkg <- function() {
  .ns <- asNamespace("nlmixr2est")
  if (exists(".__DEVTOOLS__", envir = .ns, inherits = FALSE)) {
    getNamespaceInfo(.ns, "path")
  } else {
    ""
  }
}

# In a child process, so a crash fails this test instead of ending the run:
# the carry fit on two cores
.carryPredNlmChild <- function(pkg, data) {
  if (nzchar(pkg)) {
    devtools::load_all(pkg, quiet = TRUE)
  } else {
    library(nlmixr2est)
  }
  .mod <- function() {
    ini({
      tcl <- log(2)
      tv <- log(20)
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl) * (wt / 70)^0.75
      v <- exp(tv)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .fit <- suppressMessages(suppressWarnings(nlmixr2(
    .mod,
    data,
    est = "nlm",
    control = nlmControl(
      print = 0,
      linCmtSensCarry = "auto",
      rxControl = rxode2::rxControl(cores = 2L, covsInterpolation = "nocb", atol = 1e-10, rtol = 1e-10)
    )
  )))
  list(objf = .fit$objf, theta = .fit$theta)
}

test_that("est = 'nlm' fits a linCmt() model with a covariate under the theta carry", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not_installed("callr")
  .ode <- rxode2::linToOde(rxode2::rxode2(.carryPredMod))
  for (.varying in c(FALSE, TRUE)) {
    .d <- .carryPredDat(.varying)
    .c <- .carryPredNlm(.carryPredMod, .d, "auto")
    .n <- .carryPredNlm(.carryPredMod, .d, "none")
    .o <- .carryPredNlm(.ode, .d, "none")
    # the ODE form's optimum; the naive gradient stops within its own
    # convergence of it (7e-5 with the time-varying covariate)
    expect_lt(abs(.c$objf - .o$objf), 1e-6)
    expect_lt(max(abs(.c$theta - .o$theta)), 1e-6)
    expect_lt(abs(.c$objf - .n$objf), 1e-3)
    .c2 <- callr::r(.carryPredNlmChild, args = list(pkg = .carryPredChildPkg(), data = .d))
    # two cores solve each subject as one core does
    expect_lt(abs(.c2$objf - .c$objf), 1e-10)
    expect_lt(max(abs(.c2$theta - .c$theta)), 1e-10)
  }
})

test_that("focei's finite-difference model carries the eta carry's linCmt() states", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # an eta on alag() is finite-differenced under eventSens = "fd", through the
  # pred-only model, in the pool of the inner model, which carries for eta.cl
  .mod <- function() {
    ini({
      tka <- log(1)
      tcl <- log(2)
      tv <- log(20)
      tlag <- log(0.3)
      add.sd <- 0.5
      eta.cl ~ 0.1
      eta.lag ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl) * (wt / 70)^0.75
      v <- exp(tv)
      alag(depot) <- exp(tlag + eta.lag)
      cp <- linCmt()
      cp ~ add(add.sd)
    })
  }
  .d <- do.call(
    rbind,
    lapply(1:6, function(i) {
      data.frame(
        id = i,
        time = c(0, 1, 3, 7, 15),
        amt = c(100, 0, 0, 0, 0),
        evid = c(1, 0, 0, 0, 0),
        cmt = "depot",
        wt = 60 + 5 * i
      )
    })
  )
  set.seed(42)
  .d$dv <- ifelse(.d$evid == 0, 3 + stats::rnorm(nrow(.d), 0, 0.3), 0)
  .ofv <- function(model, carry) {
    .nlmixr(
      model,
      .d,
      "focei",
      control = foceiControl(
        print = 0,
        eventSens = "fd",
        linCmtSensCarry = carry,
        maxOuterIterations = 0L,
        covMethod = "",
        rxControl = rxode2::rxControl(cores = 1L, atol = 1e-10, rtol = 1e-10)
      )
    )$objf
  }
  .c <- .ofv(.mod, "auto")
  expect_lt(abs(.c - .ofv(.mod, "none")), 1e-7)
  expect_lt(abs(.c - .ofv(rxode2::linToOde(rxode2::rxode2(.mod)), "none")), 1e-7)
})
