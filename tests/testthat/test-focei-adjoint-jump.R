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
  .fit <- function(mod, dat, adj, cores = 1L) {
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
          rxControl = rxode2::rxControl(atol = 1e-12, rtol = 1e-12, maxsteps = 500000L, cores = cores)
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

  test_that("a lag reading the time since or of a dose is declined and named", {
    .skip()
    for (.h in c("tad0()", "tlast0()")) {
      .m <- .mod(paste0("alag(center) <- exp(tlag + eta.lag + 0.002 * ", .h, ")"))
      .r <- .fit(.m, .sim(.mod(.mL), .dat(.bolus, .late)), TRUE)
      expect_match(.r$msg, "a lag reading the time since or of a dose", fixed = TRUE, all = FALSE)
      expect_equal(.r$fit$env$nAdjSeeded, 0L)
    }
  })

  test_that("a lag reading dose0() or dosenum() is served", {
    .skip()
    for (.h in c("dose0()", "dosenum()")) {
      .served(.mod(paste0("alag(center) <- exp(tlag + eta.lag + 0.002 * ", .h, ")")), .dat(.bolus, .late), fd = "tlag")
    }
  })

  test_that("a modifier reading tad0() with an eta in a lag is declined and named", {
    .skip()
    .m <- .mod(
      "f(center) <- exp(tx + eta.x + 0.05 * tad0())\n alag(center) <- exp(tlag + eta.lag)"
    )
    .r <- .fit(.m, .sim(.mod(.mL), .dat(.bolus, .late)), TRUE)
    expect_match(.r$msg, "reading tad0() or tafd0(), with an eta in a lag", fixed = TRUE, all = FALSE)
    expect_equal(.r$fit$env$nAdjSeeded, 0L)
  })

  test_that("the expansion is told which covariates change in time", {
    .skip()
    expect_equal(
      .foceiAdjointTimeCovs(list(tv = "WT"), function(object, calcSens, timeCovs = NULL) NULL),
      list(timeCovs = "WT")
    )
    expect_equal(.foceiAdjointTimeCovs(list(tv = "WT"), function(object, calcSens) NULL), list())
    skip_if_not("timeCovs" %in% names(formals(rxode2::.rxAdjointExpand)), "this rxode2 has no timeCovs")
    # a covariate that is constant in every subject gets no time terms in the generated model
    .m <- .mod("alag(depot) <- exp(-1.5)\n f(depot) <- (WT / 70)^0.1")
    .dt <- .dat(.rec(0, 100, "depot"), .rec(6, 60, "depot"))
    .dt$WT <- 60 + 5 * .dt$ID
    .r <- .fit(.m, .sim(.m, .dt), TRUE)
    expect_gt(.r$fit$env$nAdjSeeded, 0L)
    .lhs <- rxode2::rxModelVars(rxUiGet.foceiOuter(list(.r$fit$ui))$augMod)$lhs
    expect_length(grep("^rx__adjTime_", .lhs), 0L)
  })

  # the sweep of another solver does not transpose the jumps, so its model keeps the dosed copies
  test_that("the event jumps are used with liblsoda only", {
    .skip()
    .m <- rxode2::rxUiDecompress(suppressMessages(rxode2::rxode2(.mod(.mL))))
    .dt <- .dat(.bolus, .late)
    for (.method in c("liblsoda", "dop853")) {
      rxode2::rxAssignControlValue(.m, "rxControl", rxode2::rxControl(method = .method))
      expect_equal(isTRUE(.foceiAdjointFacts(.m, .dt)$jump), .method == "liblsoda")
    }
  })

  test_that("steady-state data keep the dosed copies and rate() beside dur() is served or named", {
    .skip()
    .d <- .dat(.bolus, .late)
    .w <- .d$ID == 2 & .d$TIME == 0
    .d$SS[.w] <- 1L
    .d$II[.w] <- 12
    .served(.mod(.mF), .d)
    .m <- .mod(.mR, .mD)
    .d <- .sim(.m, .dat(.rec(0, 100, rate = -1), .rec(6, 60, rate = -2)))
    if (.foceiAdjointDoseCaps()[["tanJumpRateDur"]]) {
      .served(.m, .d)
    }
    withr::local_options(nlmixr2est.adjointDoseCaps = c(tanJumpRateDur = FALSE))
    .r <- .fit(.m, .d, TRUE)
    expect_match(.r$msg, "rate() and dur() on one compartment", fixed = TRUE, all = FALSE)
  })
})
