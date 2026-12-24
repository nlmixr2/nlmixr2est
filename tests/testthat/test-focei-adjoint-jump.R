nmTest({
  # adjointGrad = TRUE with an rxode2 whose event jumps (eventSens = "jump") move the tangent states of the adjoint
  # model (`tanJump`): every dose, infusion and state record is served, whatever the mix of kinds in a compartment.
  .skip <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not(.foceiAdjointDoseCaps()[["tanJump"]], "this rxode2 does not jump the adjoint's tangent states")
  }
  .par <- c(
    tx = "tx <- -0.2; eta.x ~ 0.05",
    tlag = "tlag <- -0.9; eta.lag ~ 0.05",
    trate = "trate <- log(40); eta.r ~ 0.05",
    tdur = "tdur <- 0.7; eta.d ~ 0.05"
  )
  .mF <- "f(center) <- exp(tx + eta.x)"
  .mL <- "alag(center) <- exp(tlag + eta.lag)"
  .mR <- "rate(center) <- exp(trate + eta.r)"
  .mD <- "dur(center) <- exp(tdur + eta.d)"
  .mod <- function(..., err = "cp ~ add(add.sd)", ini = "") {
    .dose <- paste(c(...), collapse = "\n")
    .use <- .par[vapply(names(.par), function(.n) grepl(paste0("\\b", .n, "\\b"), .dose), logical(1))]
    eval(parse(
      text = paste0(
        "function() {\n ini({ tka <- 0.3; tcl <- 1; tv <- 3.4; eta.cl ~ 0.1; eta.v ~ 0.05; add.sd <- 0.3\n",
        paste(c(.use, ini), collapse = "\n"),
        "\n })\n model({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
        .dose,
        "\n d/dt(depot) <- -ka * depot\n d/dt(center) <- ka * depot - cl / v * center\n cp <- center / v\n",
        err,
        "\n })\n}"
      )
    ))
  }
  .rec <- function(time, amt, cmt = "center", rate = 0, dur = 0, evid = 1L) {
    data.frame(TIME = time, EVID = evid, AMT = amt, CMT = cmt, RATE = rate, DUR = dur, SS = 0L, II = 0, DV = NA_real_)
  }
  # observations away from where the starts and stops of the infusions land: an inner mode with a stop exactly at one
  # is a kink of the objective, where the two gradients take one side each and differences are of no use
  .dat <- function(..., cmts = "center", tobs = c(0.15, 0.9, 1.7, 3.4, 3.9, 5.1, 7.4, 8.9, 10, 12.3)) {
    .o <- do.call(rbind, lapply(cmts, function(.c) .rec(tobs, 0, .c, evid = 0L)))
    .r <- rbind(..., .o)
    .r <- .r[order(.r$TIME, .r$EVID == 0L), ]
    do.call(rbind, lapply(1:4, function(.i) cbind(ID = .i, .r)))
  }
  # the observations come from the model: with others the inner problem has several modes and no usable differences
  .sim <- function(mod, dat) {
    set.seed(3)
    rxode2::rxSetSeed(3)
    .s <- suppressMessages(suppressWarnings(rxode2::rxSolve(
      mod,
      dat[, names(dat) != "DV"],
      nStud = 1L,
      returnType = "data.frame"
    )))
    dat$DV[dat$EVID == 0L] <- round(.s$sim, 4)
    dat
  }
  .fit <- function(mod, dat, adj, cores = 1L, method = "liblsoda", tol = 1e-12) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(
        mod,
        dat,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          fast = TRUE,
          adjointGrad = adj,
          outerOpt = "nlminb",
          etaPolish = "none",
          sigdig = 8,
          maxOuterIterations = 0L,
          maxInnerIterations = 500L,
          rxControl = rxode2::rxControl(
            method = method,
            atol = tol,
            rtol = tol,
            maxsteps = 5000000L,
            cores = cores
          )
        )
      )),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = grep("adjointGrad:", .msg, value = TRUE))
  }
  .served <- function(mod, dat, fd = character(0), ...) {
    dat <- .sim(mod, dat)
    .a <- .fit(mod, dat, TRUE, ...)
    .g0 <- .foceiGradDirect(.fit(mod, dat, FALSE, ...)$fit)
    expect_equal(.a$msg, character(0))
    expect_gt(.a$fit$env$nAdjSeeded, 0L)
    .g <- .foceiGradDirect(.a$fit)
    # by parameter: the residual error entry is far larger than the dosing ones
    expect_lt(max(abs(.g - .g0) / pmax(abs(.g0), 1e-2)), 1e-6)
    .ini <- rxode2::rxode2(mod)$iniDf
    for (.n in fd) {
      .o <- function(.d) {
        .v <- .ini$est[match(.n, .ini$name)] + .d
        .fit(suppressMessages(eval(bquote(rxode2::ini(mod, .(as.name(.n)) <- .(.v))))), dat, FALSE)$fit$objf
      }
      .h <- 2e-3
      .fd <- (8 * (.o(.h) - .o(-.h)) - (.o(2 * .h) - .o(-2 * .h))) / (12 * .h)
      expect_equal(.g[[.n]], .fd, tolerance = 1e-5)
    }
  }
  .bolus <- .rec(0, 100)
  .late <- .rec(6, 60)
  .rate <- .rec(4, 80, rate = 35)
  .dur <- .rec(4, 80, dur = 1.5)

  test_that("bolus and infusions of every kind into one compartment", {
    .skip()
    .served(.mod(.mF, .mL), .dat(.bolus, .rec(1, 50, rate = 35), .dur), fd = c("tcl", "tx", "tlag"))
    .served(.mod(.mR), .dat(.rec(0, 100, rate = -1), .rate, .late), fd = "trate")
    .served(.mod(.mD), .dat(.rec(0, 100, rate = -2), .rate, .late), fd = "tdur")
  })

  test_that("a lag with a modeled rate or duration, and one eta in two modifiers", {
    .skip()
    .served(.mod(.mF, .mL, .mR), .dat(.rec(0, 100, rate = -1), .late), fd = c("tlag", "trate"))
    .served(.mod(.mF, .mL, .mD), .dat(.rec(0, 100, rate = -2), .rate), fd = c("tlag", "tdur"))
    .served(.mod(.mF, "alag(center) <- 0.5 * exp(tx + eta.x)"), .dat(.bolus, .rate))
    .served(.mod(.mF, "dur(center) <- 2 * exp(tx + eta.x)"), .dat(.rec(0, 100, rate = -2)), fd = "tx")
  })

  test_that("a constant f() beside an estimated alag() counts in the lag term", {
    .skip()
    .l <- "alag(depot) <- exp(tlag + eta.lag)"
    .d <- .dat(.rec(0, 100, "depot"), .rec(6, 60, "depot"))
    .served(.mod("f(depot) <- 0.5", .l), .d, fd = c("tcl", "tlag"))
    .served(.mod("f(depot) <- 0.5", .l), .d, method = "dop853")
  })

  test_that("replace, multiply, compartment-off, EVID 7 and reset records", {
    .skip()
    .m <- .mod(.mF, .mL)
    .served(.m, .dat(.bolus, .rec(3.5, 40, evid = 5L), .late), fd = "tcl")
    .served(.m, .dat(.bolus, .rec(3.5, 0.5, evid = 6L), .rate))
    .served(.m, .dat(.bolus, .rec(3.5, 0, "-center"), .late))
    .served(.m, .dat(.rec(0, 100, rate = 20), .rec(2, 0, "-center"), .late))
    .served(.m, .dat(.bolus, .rec(3.5, 50, evid = 7L), .late))
    .served(.m, .dat(.bolus, .rec(3.5, 0, evid = 3L), .rec(6, 60, rate = 30, evid = 4L)))
    .served(.mod(""), .dat(.bolus, .rec(3.5, 40, evid = 5L)))
  })

  test_that("records at one time and an observation at an infusion's stop", {
    .skip()
    .served(.mod(.mF, .mL), .dat(.bolus, .rec(3.4, 40), .rec(3.4, 60, rate = 20), .rec(3.4, 20, dur = 1)))
    .served(.mod(.mF, .mL), .dat(.bolus, .rec(4, 30, evid = 5L), .rate))
    # the last observation, and one before other records
    .served(.mod(.mF), .dat(.bolus, .rec(10.3, 60, dur = 2)))
    .served(.mod(.mF), .dat(.rec(0, 100, dur = 1.7), .late))
  })

  test_that("several endpoints and two threads", {
    .skip()
    .m <- .mod(.mF, .mL, err = "cp ~ add(add.sd) | cp\n dd <- depot / 10\n dd ~ add(add2) | dd", ini = "add2 <- 0.4")
    .served(.m, .dat(.rec(0, 100, "depot"), .bolus, .rate, cmts = c("cp", "dd")))
    .served(.mod(.mF, .mL), .dat(.bolus, .rate), cores = 2L)
  })

  # a linear model whose only eta is in f(): no tangent equation reads a state, so the costate of the states gets
  # nothing through the steps, only the jumps at the records
  .linF <- function(lag = "") {
    eval(parse(
      text = paste0(
        "function() {\n ini({ tka <- 0.3; tcl <- 1; tv <- 3.4; tx <- -0.2; eta.x ~ 0.05; add.sd <- 0.3 })\n",
        " model({ ka <- exp(tka); cl <- exp(tcl); v <- exp(tv)\n f(center) <- exp(tx + eta.x)\n",
        lag,
        "\n d/dt(depot) <- -ka * depot\n d/dt(center) <- ka * depot - cl / v * center\n cp <- center / v\n",
        " cp ~ add(add.sd) })\n}"
      )
    ))
  }
  .linDat <- function() .dat(.bolus, .rec(3.5, 0.5, evid = 6L), .rec(5, 40, evid = 5L), .rate)

  test_that("a linear model with an eta only in f()", {
    .skip()
    .served(.linF(), .dat(.bolus, .rate, .late), fd = "tx")
  })

  test_that("a linear model with an eta only in f(): replace and multiply records under a fixed lag", {
    .skip()
    .served(.linF("alag(center) <- 0.4"), .linDat(), fd = c("tcl", "tx"))
  })

  # (the blocks are declared by the nlmixr2est that reads nlmixr2est.adjointBlocks; without it both runs are alike)
  test_that("the jumps keep the state costate with and without declared blocks", {
    .skip()
    for (.blocks in c(TRUE, FALSE)) {
      withr::local_options(nlmixr2est.adjointBlocks = .blocks)
      .served(.linF("alag(center) <- 0.4"), .linDat())
    }
  })

  test_that("a lag or a bioavailability reading the time, a covariate or the dose history", {
    .skip()
    .d <- .dat(.bolus, .late)
    for (.h in c("dose0()", "dosenum()", "t")) {
      .served(.mod(paste0("alag(center) <- exp(tlag + eta.lag + 0.002 * ", .h, ")")), .d, fd = "tlag")
    }
    .served(.mod("f(center) <- exp(tx + eta.x + 0.05 * tad0())"), .d, fd = "tx")
    .d <- .dat(.bolus, .rate)
    .d$WT <- 60 + 5 * .d$ID + 3 * .d$TIME
    .served(.mod("f(center) <- exp(tx + eta.x) * (WT / 70)^0.7", .mL), .d, fd = c("tx", "tlag"))
  })

  test_that("a modifier reading the time of a dose is declined and named with an eta in a lag", {
    .skip()
    .d <- .sim(.mod(.mL), .dat(.bolus, .late))
    for (.m in list(
      .mod("alag(center) <- exp(tlag + eta.lag + 0.002 * tlast0())"),
      .mod("f(center) <- exp(tx + eta.x + 0.05 * tad0())", .mL)
    )) {
      .r <- .fit(.m, .d, TRUE)
      expect_match(
        .r$msg,
        "reading the time of a dose, with an eta in a lag, is not covered",
        fixed = TRUE,
        all = FALSE
      )
      expect_equal(.r$fit$env$nAdjSeeded, 0L)
    }
  })

  test_that("every adjoint engine moves the tangent states with the event jumps", {
    .skip()
    .m <- rxode2::rxUiDecompress(suppressMessages(rxode2::rxode2(.mod(.mL))))
    for (.method in c(names(.foceiAdjointEngines), "lsoda")) {
      rxode2::rxAssignControlValue(.m, "rxControl", rxode2::rxControl(method = .method))
      expect_equal(isTRUE(.foceiAdjointFacts(.m, .dat(.bolus, .late))$jump), .method != "lsoda")
    }
    for (.method in c("dop853", "ros4", "radauiia5")) {
      .t <- if (.method == "ros4") 1e-9 else 1e-10
      .served(.mod(.mF, .mL), .dat(.bolus, .rec(1, 50, rate = 35), .dur), method = .method, tol = .t)
      .served(.mod(.mF, .mL, .mR), .dat(.rec(0, 100, rate = -1), .late), method = .method, tol = .t)
      .served(.mod(.mF, .mL), .dat(.bolus, .rec(3.5, 40, evid = 5L), .late), method = .method, tol = .t)
    }
  })

  .skipSs <- function() {
    .skip()
    skip_if_not(
      .foceiAdjointDoseCaps()[["tanJumpSs"]],
      "this rxode2 has dosed copies of the tangents at a steady state"
    )
  }

  test_that("a steady-state dose with an eta in every modifier is served", {
    .skipSs()
    .ss <- function(r, ss = 1L, ii = 12) {
      r$SS <- ss
      r$II <- ii
      r
    }
    for (.s in 1:3) {
      .served(.mod(.mF, .mL), .dat(.bolus, .ss(.rec(2, 80), .s)))
      # shorter and longer than the interval
      .served(.mod(.mF, .mL), .dat(.bolus, .ss(.rec(2, 80, rate = 35), .s)))
      .served(.mod(.mF, .mL), .dat(.bolus, .ss(.rec(2, 80, dur = 15.3), .s)))
    }
    .served(.mod(.mF, .mL, .mR), .dat(.ss(.rec(0, 100, rate = -1)), .rec(6, 60, rate = 20)))
    .served(.mod(.mL, .mD), .dat(.ss(.rec(0, 100, rate = -2), 2L), .rec(6, 60)))
    # with a record that acts on the state
    .served(.mod(.mF, .mL), .dat(.ss(.rec(0, 80, rate = 35)), .rec(6, 0.5, evid = 6L)))
  })

  test_that("a steady-state dose with an eta in every modifier is served by the one-step solvers", {
    .skipSs()
    for (.method in c("dop853", "ros4", "radauiia5")) {
      .t <- if (.method == "ros4") 1e-9 else 1e-10
      .r <- .rec(2, 80, rate = 35)
      .r$SS <- 1L
      .r$II <- 12
      .served(.mod(.mF, .mL), .dat(.bolus, .r), method = .method, tol = .t)
      .r <- .rec(0, 100, rate = -2)
      .r$SS <- 2L
      .r$II <- 12
      .served(.mod(.mL, .mD), .dat(.r, .late), method = .method, tol = .t)
    }
  })

  test_that("a steady-state dose in classic EVID form with an eta in a modifier", {
    .skip()
    .d <- .dat(.bolus)
    .w <- .d$EVID == 1L
    .d$EVID[.w] <- 210L
    .d$II[.w] <- 12
    .d <- .sim(.mod(.mF), .d[, setdiff(names(.d), c("CMT", "RATE", "DUR", "SS"))])
    if (.foceiAdjointDoseCaps()[["tanJumpSs"]]) {
      .served(.mod(.mF), .d)
    } else {
      .r <- .fit(.mod(.mF), .d, TRUE)
      expect_match(.r$msg, "a steady-state dose in classic EVID form is not covered", fixed = TRUE, all = FALSE)
      expect_equal(.r$fit$env$nAdjSeeded, 0L)
    }
  })

  test_that("data with a steady-state dose of one subject, and rate() beside dur()", {
    .skip()
    .d <- .dat(.bolus, .late)
    .w <- .d$ID == 2 & .d$TIME == 0
    .d$SS[.w] <- 1L
    .d$II[.w] <- 12
    .served(.mod(.mF), .d)
    .m <- .mod(.mR, .mD)
    .d <- .sim(.m, .dat(.rec(0, 100, rate = -1), .rec(6, 60, rate = -2)))
    .served(.m, .d)
  })
})
