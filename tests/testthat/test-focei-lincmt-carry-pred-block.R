# A pred-only model solved in the shared pool of a sensitivity model with
# linCmt() carry states has to carry the same states: rxode2 takes the linCmt()
# layout from the pool's model, and a narrower pred-only model got a negative
# ODE count, which liblsoda refused from inside the parallel solve (an R error
# raised off the main thread, which corrupted the heap or crashed R).
# est = "nlm" reaches it with a covariate on a linCmt() parameter, and focei
# with eventSens = "fd" through its finite-difference model.  The fits that
# reach it run in a child process, so a regression fails these tests instead
# of ending the run.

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

# the covariate term through an intermediate variable
.carryPredWtcMod <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    add.sd <- 0.5
  })
  model({
    wtc <- (wt / 70)^0.75
    cl <- exp(tcl) * wtc
    v <- exp(tv)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

# covariates on two linCmt() parameters, one mu-referenced
.carryPredTwoCovMod <- function() {
  ini({
    tcl <- log(2)
    tv <- log(20)
    add.sd <- 0.5
  })
  model({
    cl <- exp(tcl + 0.75 * log(wt / 70))
    v <- exp(tv) * (wt / 70)
    cp <- linCmt()
    cp ~ add(add.sd)
  })
}

.carryPredLagMod <- function() {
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

.carryPredLagDat <- function() {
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
  .d
}

.carryPredNlmCtl <- function(carry, cores = 1L) {
  nlmControl(
    print = 0,
    linCmtSensCarry = carry,
    rxControl = rxode2::rxControl(cores = cores, covsInterpolation = "nocb", atol = 1e-10, rtol = 1e-10)
  )
}

.carryPredFdCtl <- function(carry) {
  foceiControl(
    print = 0,
    eventSens = "fd",
    linCmtSensCarry = carry,
    maxOuterIterations = 0L,
    covMethod = "",
    rxControl = rxode2::rxControl(cores = 1L, atol = 1e-10, rtol = 1e-10)
  )
}

# rxode2's linCmt() layout flags of a compiled model
.carryPredLayout <- function(model) {
  rxode2::rxModelVars(model)$flags[c("linCmtFlg", "linCmtCarry")]
}

.carryPredNlsCtl <- function(carry) {
  nlsControl(
    print = 0,
    linCmtSensCarry = carry,
    rxControl = rxode2::rxControl(cores = 1L, covsInterpolation = "nocb", atol = 1e-10, rtol = 1e-10)
  )
}

# a ui with the carry on, as a fit sets it
.carryPredUi <- function(model) {
  .ui <- rxode2::rxUiDecompress(rxode2::rxode2(model))
  rxode2::rxAssignControlValue(.ui, "linCmtSensCarry", "auto")
  .ui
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

# runs in the child: one fit, returning what the tests compare
.carryPredChild <- function(pkg, model, data, est, control) {
  if (nzchar(pkg)) {
    devtools::load_all(pkg, quiet = TRUE)
  } else {
    library(nlmixr2est)
  }
  .fit <- suppressMessages(suppressWarnings(
    nlmixr2est::nlmixr2(model, data, est = est, control = control)
  ))
  list(objf = .fit$objf, theta = .fit$theta)
}

.carryPredInChild <- function(model, data, est, control) {
  # the model function goes over without the test file's environment
  environment(model) <- globalenv()
  callr::r(
    .carryPredChild,
    args = list(pkg = .carryPredChildPkg(), model = model, data = data, est = est, control = control)
  )
}

test_that(".rxCarryBlockLines() keeps each carry emission's block", {
  expect_identical(
    .rxCarryBlockLines(c("a~1\nb~2\nd1=a+b", "d2=3", "c~1\nd3=c"), c(TRUE, FALSE, TRUE)),
    c("a~1", "b~2", "c~1")
  )
  expect_identical(.rxCarryBlockLines("d1=1", FALSE), character(0))
  expect_identical(.rxCarryBlockLines(character(0), logical(0)), character(0))
})

test_that(".rxCarryAddPredBlock() splices after the last assignment", {
  # nothing carried: the text is returned as it was
  expect_identical(.rxCarryAddPredBlock("a=1\ncmt(cp)", "c=wt", character(0)), "a=1\ncmt(cp)")
  # trailing cmt(), dvid() and blank lines stay last; the copies go first
  expect_identical(
    .rxCarryAddPredBlock("a=1\ncmt(cp)\n\ndvid(1)", c("c=wt", "e=ht"), c("x~f(c)", "y~g(x)")),
    "a=1\nc=wt\ne=ht\nx~f(c)\ny~g(x)\ncmt(cp)\n\ndvid(1)"
  )
  # a closing brace is a statement, not a tail line
  expect_identical(
    .rxCarryAddPredBlock("if (t > 1) {\n  a=1\n} else {\n  a=2\n}\ncmt(cp)", "c=wt", "x~f(c)"),
    "if (t > 1) {\n  a=1\n} else {\n  a=2\n}\nc=wt\nx~f(c)\ncmt(cp)"
  )
  # no tail lines: appended
  expect_identical(.rxCarryAddPredBlock(c("a=1", "b=2"), NULL, "x~f(a)"), "a=1\nb=2\nx~f(a)")
  # only tail lines: the block goes first and nothing is dropped
  expect_identical(
    .rxCarryAddPredBlock("cmt(cp)\ndvid(1)", "c=wt", "x~f(c)"),
    "c=wt\nx~f(c)\ncmt(cp)\ndvid(1)"
  )
})

test_that("the pred-only models have the linCmt() layout of the model they are pooled with", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  # one linCmt() compartment, two linCmt() sensitivities and two carry states
  # per covariate-driven parameter
  .want <- list(
    list(model = .carryPredMod, layout = c(linCmtFlg = 210L, linCmtCarry = 2L)),
    list(model = .carryPredWtcMod, layout = c(linCmtFlg = 210L, linCmtCarry = 2L)),
    list(model = .carryPredTwoCovMod, layout = c(linCmtFlg = 210L, linCmtCarry = 4L))
  )
  for (.w in .want) {
    .sm <- .carryPredUi(.w$model)$nlmSensModel
    expect_identical(.carryPredLayout(.sm$thetaGrad), .w$layout)
    expect_identical(.carryPredLayout(.sm$predOnly), .w$layout)
  }
  .fm <- .carryPredUi(.carryPredLagMod)$foceiModel
  expect_identical(.carryPredLayout(.fm$inner), c(linCmtFlg = 421L, linCmtCarry = 10L))
  expect_identical(.carryPredLayout(.fm$predNoLhs), c(linCmtFlg = 421L, linCmtCarry = 10L))
})

test_that("est = 'nlm' fits a linCmt() model with a covariate under the theta carry", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not_installed("callr")
  .ode <- rxode2::linToOde(rxode2::rxode2(.carryPredMod))
  for (.varying in c(FALSE, TRUE)) {
    .d <- .carryPredDat(.varying)
    .c <- .carryPredInChild(.carryPredMod, .d, "nlm", .carryPredNlmCtl("auto"))
    .n <- .nlmixr(.carryPredMod, .d, est = "nlm", control = .carryPredNlmCtl("none"))
    .o <- .nlmixr(.ode, .d, est = "nlm", control = .carryPredNlmCtl("none"))
    # the ODE form's optimum; the naive gradient stops within its own
    # convergence of it (7e-5 with the time-varying covariate)
    expect_lt(abs(.c$objf - .o$objf), 1e-6)
    expect_lt(max(abs(.c$theta - .o$theta)), 1e-6)
    expect_lt(abs(.c$objf - .n$objf), 1e-3)
    # two cores solve each subject as one core does
    .c2 <- .carryPredInChild(.carryPredMod, .d, "nlm", .carryPredNlmCtl("auto", 2L))
    expect_lt(abs(.c2$objf - .c$objf), 1e-10)
    expect_lt(max(abs(.c2$theta - .c$theta)), 1e-10)
  }
})

test_that("est = 'nlm' carries through an intermediate variable and two covariate slots", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not_installed("callr")
  .d <- .carryPredDat(TRUE)
  for (.mod in list(.carryPredWtcMod, .carryPredTwoCovMod)) {
    .c <- .carryPredInChild(.mod, .d, "nlm", .carryPredNlmCtl("auto"))
    .o <- .nlmixr(rxode2::linToOde(rxode2::rxode2(.mod)), .d, est = "nlm", control = .carryPredNlmCtl("none"))
    expect_lt(abs(.c$objf - .o$objf), 1e-6)
    expect_lt(max(abs(.c$theta - .o$theta)), 1e-6)
  }
})

test_that("est = 'nls' fits a linCmt() model with a covariate under the theta carry", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not_installed("callr")
  .d <- .carryPredDat(TRUE)
  .c <- .carryPredInChild(.carryPredMod, .d, "nls", .carryPredNlsCtl("auto"))
  .o <- .nlmixr(rxode2::linToOde(rxode2::rxode2(.carryPredMod)), .d, est = "nls", control = .carryPredNlsCtl("none"))
  expect_lt(abs(.c$objf - .o$objf), 1e-6)
  expect_lt(max(abs(.c$theta - .o$theta)), 1e-6)
})

test_that("focei's finite-difference model carries the eta carry's linCmt() states", {
  skip_on_cran()
  skip_if_not(.rxFoceiLinCmtCarryCapable())
  skip_if_not_installed("callr")
  # an eta on alag() is finite-differenced under eventSens = "fd", through the
  # pred-only model, in the pool of the inner model, which carries for eta.cl
  .d <- .carryPredLagDat()
  .c <- .carryPredInChild(.carryPredLagMod, .d, "focei", .carryPredFdCtl("auto"))$objf
  .n <- .nlmixr(.carryPredLagMod, .d, "focei", control = .carryPredFdCtl("none"))$objf
  .ode <- rxode2::linToOde(rxode2::rxode2(.carryPredLagMod))
  .o <- .nlmixr(.ode, .d, "focei", control = .carryPredFdCtl("none"))$objf
  expect_lt(abs(.c - .n), 1e-7)
  expect_lt(abs(.c - .o), 1e-7)
})
