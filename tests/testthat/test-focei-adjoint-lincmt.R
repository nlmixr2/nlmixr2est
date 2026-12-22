# adjointGrad = TRUE on a pure linCmt() model with mu-referenced thetas: the FOCEi gradient is served through
# rxode2's linCmt() costate sweep (adjCbLin) and equals the forward gradient.
.dat <- function(oral, inf, n = 8L) {
  set.seed(7)
  .t <- c(0.5, 1, 2, 4, 6, 9, 12, 24)
  .d <- do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      rbind(
        data.frame(
          ID = i,
          TIME = 0,
          DV = NA,
          AMT = 100,
          EVID = 1,
          CMT = if (oral) 1 else 1,
          RATE = if (inf) 50 else 0
        ),
        data.frame(
          ID = i,
          TIME = .t,
          DV = 5 * exp(-0.15 * .t) * exp(rnorm(length(.t), 0, 0.15)) + 0.1,
          AMT = 0,
          EVID = 0,
          CMT = if (oral) 2 else 1,
          RATE = 0
        )
      )
    })
  )
  .d
}
.gr <- function(f, dat, adj) {
  .res <- new.env()
  .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
    .x <- par + 0.01 * rep_len(c(1, -1), length(par))
    fn(.x)
    .res$g <- gr(.x)
    list(x = par, convergence = 0L, message = "hook")
  }
  .rc <- rxode2::rxControl(method = "liblsoda", atol = 1e-12, rtol = 1e-12, cores = 1L)
  .fit <- suppressWarnings(nlmixr2(
    f,
    dat,
    "focei",
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = "none",
      rxControl = .rc,
      outerOpt = .hook
    )
  ))
  list(g = .res$g, env = .fit$env)
}

# why the capability check says no: an rxode2 without the costate driver, or an rxode2lincmt without its entry points
.lcSkip <- function() {
  .r <- attr(.foceiLinCmtAdjOk(), "reason")
  if (is.null(.r)) "linCmt() costate sweep" else .r
}

test_that("adjointGrad serves linCmt() models: the gradient equals the forward one", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .mods <- list(
    oral1 = function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
    },
    iv1 = function() {
      ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
    },
    oral2 = function() {
      ini({
        tka <- 0.45; tcl <- 1; tv <- 3.45; tq <- 0.5; tvp <- 3.9
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1; eta.q ~ 0.15; eta.vp ~ 0.2
        prop.sd <- 0.2; add.sd <- 0.5
      })
      model({
        ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        q <- exp(tq + eta.q); vp <- exp(tvp + eta.vp)
        cp <- linCmt(); cp ~ prop(prop.sd) + add(add.sd)
      })
    },
    iv2 = function() {
      ini({
        tcl <- 1; tv <- 3.45; tq <- 0.5; tvp <- 3.9
        eta.cl ~ 0.3; eta.v ~ 0.1; eta.q ~ 0.15; eta.vp ~ 0.2
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); q <- exp(tq + eta.q); vp <- exp(tvp + eta.vp)
        cp <- linCmt(); cp ~ add(add.sd)
      })
    }
  )
  for (.cs in list(
    list("oral1", TRUE, FALSE),
    list("oral1", TRUE, TRUE),
    list("iv1", FALSE, FALSE),
    list("iv1", FALSE, TRUE),
    list("oral2", TRUE, FALSE),
    list("oral2", TRUE, TRUE),
    list("iv2", FALSE, FALSE),
    list("iv2", FALSE, TRUE)
  )) {
    .d <- .dat(.cs[[2]], .cs[[3]])
    if (!.cs[[2]]) {
      .d$CMT <- 1
    }
    .f <- .gr(.mods[[.cs[[1]]]], .d, FALSE)
    .a <- .gr(.mods[[.cs[[1]]]], .d, TRUE)
    expect_gt(.a$env$nAdjSeeded, 0L)
    expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = paste(unlist(.cs), collapse = " "))
  }
})

test_that("adjointGrad declines visibly for an eta on F and a non-mu-referenced theta of a linCmt() model", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  # (volume has its own eta here, so only the modeled bioavailability can decline the first model)
  .fEta <- function() {
    ini({ tcl <- 1; tv <- 3.45; tf <- 0.4; eta.cl ~ 0.3; eta.v ~ 0.1; eta.f ~ 0.1; add.sd <- 0.7 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); f(central) <- expit(tf + eta.f)
      cp ~ add(add.sd)
    })
  }
  .nonMu <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl) * (1 + tv * 0); v <- exp(tv); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d <- .dat(FALSE, FALSE)
  .d$CMT <- 1
  for (.cs in list(
    list(.fEta, "a modeled dose with the linCmt\\(\\) costate sweep"),
    list(.nonMu, "not mu-referenced")
  )) {
    .m <- .cs[[1]]
    .ui <- rxode2::rxode2(.m)
    .ok <- .foceiLinCmtAdjOk(.ui)
    expect_false(isTRUE(.ok))
    expect_match(attr(.ok, "reason"), .cs[[2]])
    # through an actual fit: a visible message with the reason, and the forward gradient
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.m, .d, TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .f <- .gr(.m, .d, FALSE)
    # the fast gradient says first that it does not apply (the adjoint decline reads "a linCmt() model is not covered")
    expect_true(any(grepl("does not apply|a linCmt\\(\\) model is not covered", .msg)))
    expect_equal(.a$g, .f$g, tolerance = 1e-12)
    expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L)
  }
})

test_that("adjointGrad declines visibly, without a crash, when rxode2lincmt lacks the costate entry points", {
  skip_on_cran()
  skip_if_not(
    all(.rxode2Optional()[c("linCmtAdjSet", "linCmtAdjGrad")]),
    "rxode2 without the linCmt() costate driver"
  )
  # the probe's answer is replaced, so nothing is uninstalled
  withr::local_options(nlmixr2est.lincmtEntries = FALSE)
  .ok <- .foceiLinCmtAdjOk()
  expect_false(isTRUE(.ok))
  expect_match(attr(.ok, "reason"), "rxode2lincmt has no linCmt() costate entry points", fixed = TRUE)
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d <- .dat(FALSE, FALSE)
  .d$CMT <- 1
  .msg <- character(0)
  .a <- withCallingHandlers(
    .gr(.m, .d, TRUE),
    message = function(c) {
      .msg <<- c(.msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("costate entry points", .msg, fixed = TRUE)))
  expect_equal(.a$g, .gr(.m, .d, FALSE)$g, tolerance = 1e-12)
  expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L)
})

test_that("adjointGrad declines visibly when the rxode2 driver lacks seed sets and the second-order slot terms", {
  skip_on_cran()
  skip_if_not(
    all(.rxode2Optional()[c("linCmtAdjSet", "linCmtAdjGrad")]),
    "rxode2 without the linCmt() costate driver"
  )
  # the entry-point decline fires first when rxode2lincmt lacks the costate entry points; forcing the probe
  # TRUE there would call missing entry points, so this test needs the real ones
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the linCmt() costate entry points")
  # an older driver reports no `caps`; the report is replaced, so nothing is uninstalled
  withr::local_options(nlmixr2est.lincmtDriverCaps = character(0))
  .ok <- .foceiLinCmtAdjOk()
  expect_false(isTRUE(.ok))
  expect_match(attr(.ok, "reason"), "lacks seed sets", fixed = TRUE)
  # a driver that binds inside the parallel loop or drops the first-record volume term reports neither fix
  for (.caps in list(c("nSet", "d2slot"), c("nSet", "d2slot", "mainBind"), c("nSet", "d2slot", "firstObs"))) {
    withr::with_options(list(nlmixr2est.lincmtDriverCaps = .caps), expect_false(isTRUE(.foceiLinCmtDriverOk())))
  }
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d <- .dat(FALSE, FALSE)
  .d$CMT <- 1
  .msg <- character(0)
  .a <- withCallingHandlers(
    .gr(.m, .d, TRUE),
    message = function(c) {
      .msg <<- c(.msg, conditionMessage(c))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("seed sets", .msg, fixed = TRUE)))
  expect_equal(.a$g, .gr(.m, .d, FALSE)$g, tolerance = 1e-12)
  expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L)
  # and the real probe on the installed driver answers without error
  withr::local_options(nlmixr2est.lincmtDriverCaps = NULL)
  expect_true(is.logical(.foceiLinCmtDriverOk()))
})

# the model-side declines (review of #2225): each of these was served with a silently wrong gradient
test_that("the linCmt() sweep declines the parameterizations and models it does not differentiate", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .why <- function(f) {
    .r <- .foceiLinCmtAdjOk(rxode2::rxode2(f))
    expect_false(isTRUE(.r))
    attr(.r, "reason")
  }
  # trans = 2 (k, v): v1 is the central volume only for clearance/volume
  expect_match(
    .why(function() {
      ini({ tk <- -2; tv <- 3.45; eta.k ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ k <- exp(tk + eta.k); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
    }),
    "trans = 1",
    fixed = TRUE
  )
  # time in a slot: `t`, a time switch, a time function
  .tv <- "time-varying linCmt\\(\\) parameter"
  expect_match(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ cl <- exp(tcl + eta.cl) * (1 + 0.05 * t); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
    }),
    .tv
  )
  expect_match(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({
        cl <- exp(tcl + eta.cl)
        if (t >= 4) cl <- cl * 2
        v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd)
      })
    }),
    .tv
  )
  expect_match(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({ cl <- exp(tcl + eta.cl) * (1 + 0.05 * tad()); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
    }),
    .tv
  )
  # an initial amount of a linCmt() compartment (eta-dependent or constant): the check on rx_<cmt>_ini_0__ fires, and
  # it is the reason given
  .ic <- "an initial amount of a linCmt() compartment is not covered"
  expect_identical(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; tc0 <- 0.5; eta.cl ~ 0.3; eta.v ~ 0.1; eta.c0 ~ 0.1; add.sd <- 0.7 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); c0 <- exp(tc0 + eta.c0)
        central(0) <- c0 * v
        cp <- linCmt(); cp ~ add(add.sd)
      })
    }),
    .ic
  )
  expect_identical(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        central(0) <- 5
        cp <- linCmt(); cp ~ add(add.sd)
      })
    }),
    .ic
  )
  # no eta at all: the reason is the missing eta (paste0() of a zero-length vector gave "ETA__")
  expect_match(
    .why(function() {
      ini({ add.sd <- 0.7 })
      model({ cl <- 1; v <- 10; cp <- linCmt(); cp ~ add(add.sd) })
    }),
    "no eta"
  )
})

test_that("adjointGrad keeps the forward gradient, visibly, for reset records and runtime-declined doses", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d1 <- .dat(FALSE, FALSE)
  .d1$CMT <- 1
  .d0 <- .dat(FALSE, TRUE)
  .d0$CMT <- 1
  # EVID 4 (reset and dose) and EVID 3 (reset) at t = 6
  .reset <- function(.evid) {
    do.call(
      rbind,
      lapply(split(.d1, .d1$ID), function(x) {
        .y <- x[1, ]
        .y$TIME <- 6
        .y$EVID <- .evid
        .y$DV <- NA
        if (.evid == 3) {
          .y$AMT <- 0
        }
        .z <- rbind(x, .y)
        .z[order(.z$TIME, -.z$EVID), ]
      })
    )
  }
  # steady-state doses, and a second infusion that overlaps the first
  .ss <- function(d) {
    d$SS <- ifelse(d$EVID == 1, 1, 0)
    d$II <- ifelse(d$EVID == 1, 12, 0)
    d
  }
  .over <- do.call(
    rbind,
    lapply(split(.d0, .d0$ID), function(x) {
      .y <- x[1, ]
      .y$TIME <- 1
      rbind(x[1, ], .y, x[-1, ])
    })
  )
  for (.cs in list(
    list("EVID 4", .reset(4), "reset"),
    list("EVID 3", .reset(3), "reset"),
    list("SS = 1", .ss(.d1), "steady-state doses"),
    list("overlapping infusions", .over, "declined")
  )) {
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.m, .cs[[2]], TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .f <- .gr(.m, .cs[[2]], FALSE)
    expect_true(any(grepl(.cs[[3]], .msg, fixed = TRUE)), label = .cs[[1]])
    expect_equal(.a$g, .f$g, tolerance = 1e-8, label = .cs[[1]])
    expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L, label = .cs[[1]])
  }
})

# the infusion start/stop records are told apart by the sign of the dose (rxode2EventTranslate.h: a fixed infusion is
# +rate at the start and -rate at its stop; a stop sorts before a start at the same time; a modeled rate/duration stop
# gets -amt/dur at run time). Every case equals the forward gradient; a back-to-back pair is one run of the rate to the
# driver, which refuses it visibly (overlapping), so it is not served
test_that("infusion starts and stops at the same time, and observations at a stop, give the forward gradient", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d0 <- .dat(FALSE, TRUE)
  .d0$CMT <- 1
  # a record at the given time for every subject (a dose, or an observation)
  .at <- function(d, time, amt = 100, rate = 50, obs = FALSE) {
    do.call(
      rbind,
      lapply(split(d, d$ID), function(x) {
        .y <- x[1, ]
        .y$TIME <- time
        .y$AMT <- amt
        .y$RATE <- rate
        if (obs) {
          .y$EVID <- 0
          .y$AMT <- 0
          .y$RATE <- 0
          .y$DV <- 3.3
        }
        .z <- rbind(x, .y)
        .z[order(.z$TIME, -.z$EVID), ]
      })
    )
  }
  .run <- function(d) {
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.m, d, TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .f <- .gr(.m, d, FALSE)
    list(rel = max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), n = .a$env$nAdjSeeded, msg = .msg)
  }
  # served: a bolus at the stop of an infusion, an observation at the stop
  for (.cs in list(
    list("bolus at the stop", .at(.d0, 2, 100, 0)),
    list("observation at the stop", .at(.d0, 2, obs = TRUE))
  )) {
    .r <- .run(.cs[[2]])
    expect_lt(.r$rel, 1e-8, label = .cs[[1]])
    expect_gt(.r$n, 0L, label = .cs[[1]])
  }
  # back-to-back (same or other rate or duration, the second starting where the first stops; with an observation there):
  # served: the driver gives each infusion its own rate rows, so a stop and a start at one time are two infusions
  for (.cs in list(
    list("back-to-back", .at(.d0, 2)),
    list("back-to-back other rate", .at(.d0, 2, 100, 25)),
    list("back-to-back shorter", .at(.d0, 2, 40, 80)),
    list("back-to-back, observation at the switch", .at(.at(.d0, 2), 2, obs = TRUE))
  )) {
    .r <- .run(.cs[[2]])
    expect_lt(.r$rel, 1e-8, label = .cs[[1]])
    expect_gt(.r$n, 0L, label = .cs[[1]])
    expect_false(any(grepl("declined", .r$msg, fixed = TRUE)), label = .cs[[1]])
  }
  # a modeled rate (RATE = -1) or duration (RATE = -2): the model declines (modeled dose), the forward gradient is used
  .mr <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      rate(central) <- 50
      cp <- linCmt(); cp ~ add(add.sd)
    })
  }
  .md <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      dur(central) <- 2
      cp <- linCmt(); cp ~ add(add.sd)
    })
  }
  for (.cs in list(list("modeled rate", .mr, -1), list("modeled duration", .md, -2))) {
    .d <- .d0
    .d$RATE <- .cs[[3]]
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.cs[[2]], .d, TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .f <- .gr(.cs[[2]], .d, FALSE)
    expect_true(any(grepl("a modeled dose", .msg, fixed = TRUE)), label = .cs[[1]])
    expect_equal(.a$g, .f$g, tolerance = 1e-8, label = .cs[[1]])
  }
})

# review of #2225 (second round)
test_that("the linCmt() sweep declines every dose-history function rxode2 treats as time-varying", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .fns <- get(".rxToSEDualVarFunction", envir = asNamespace("rxode2"))
  expect_gt(length(.fns), 0L)
  for (.fn in .fns) {
    .m <- eval(parse(
      text = sprintf(
        "function() {
        ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
        model({ cl <- exp(tcl + eta.cl) * (1 + 0.05 * %s()); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
      }",
        .fn
      )
    ))
    # (a name in the list that rxode2's parser does not accept in a model cannot appear in one)
    .ui <- tryCatch(rxode2::rxode2(.m), error = function(e) NULL)
    if (is.null(.ui)) {
      next
    }
    .r <- .foceiLinCmtAdjOk(.ui)
    expect_false(isTRUE(.r), label = .fn)
    expect_match(attr(.r, "reason"), "time-varying linCmt\\(\\) parameter", label = .fn)
  }
})

test_that("the linCmt() sweep declines the kernels without the first-order carry and the same-time seeds", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtEntriesOk()), "rxode2lincmt without the linCmt() costate entry points")
  skip_if_not(isTRUE(.foceiLinCmtDriverOk()), "rxode2 without the linCmt() driver seed sets")
  for (.caps in list(character(0), "sameTimeObs", "etaOrder1")) {
    withr::local_options(nlmixr2est.lincmtKernelCaps = .caps)
    .ok <- .foceiLinCmtAdjOk()
    expect_false(isTRUE(.ok))
    expect_match(attr(.ok, "reason"), "first-order eta carry or the seeding of observations at dose times")
  }
  withr::local_options(nlmixr2est.lincmtKernelCaps = c("etaOrder1", "sameTimeObs"))
  expect_true(isTRUE(.foceiLinCmtAdjOk()))
})

test_that("adjointGrad declines peripheral doses and steady-state doses, and serves observations at dose times", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .iv2 <- function() {
    ini({
      tcl <- 1; tv <- 3.45; tq <- 0.5; tvp <- 3.9
      eta.cl ~ 0.3; eta.v ~ 0.1; eta.q ~ 0.15; eta.vp ~ 0.2
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); q <- exp(tq + eta.q); vp <- exp(tvp + eta.vp)
      cp <- linCmt(); cp ~ add(add.sd)
    })
  }
  .iv1 <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d1 <- .dat(FALSE, FALSE)
  .d1$CMT <- 1
  .per <- .d1
  .per$CMT[.per$EVID == 1] <- 2
  .ss <- .d1
  .ss$SS <- ifelse(.ss$EVID == 1, 1, 0)
  .ss$II <- ifelse(.ss$EVID == 1, 12, 0)
  .ssInf <- .dat(FALSE, TRUE)
  .ssInf$CMT <- 1
  .ssInf$SS <- ifelse(.ssInf$EVID == 1, 1, 0)
  .ssInf$II <- ifelse(.ssInf$EVID == 1, 12, 0)
  # the compartment column under the other names etTrans() takes, and a classic SS = 3 record without an SS column
  .alias <- lapply(c("YTYPE", "STATE", "VAR"), function(.n) {
    .d <- .per
    names(.d)[names(.d) == "CMT"] <- .n
    list(paste("peripheral bolus as", .n), .iv2, .d, "other than the depot or central")
  })
  .ss3 <- .d1
  .ss3$EVID[.ss3$EVID == 1] <- 111
  .ss3$II <- ifelse(.ss3$EVID == 111, 12, 0)
  for (.cs in c(
    .alias,
    list(
      list("classic SS = 3 bolus", .iv1, .ss3, "steady-state doses"),
      list("peripheral bolus", .iv2, .per, "other than the depot or central"),
      list("SS bolus", .iv1, .ss, "steady-state doses"),
      list("SS infusion", .iv1, .ssInf, "steady-state doses")
    )
  )) {
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.cs[[2]], .cs[[3]], TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .f <- .gr(.cs[[2]], .cs[[3]], FALSE)
    expect_true(any(grepl(.cs[[4]], .msg, fixed = TRUE)), label = .cs[[1]])
    expect_equal(.a$g, .f$g, tolerance = 1e-8, label = .cs[[1]])
    expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L, label = .cs[[1]])
  }
  # an observation at the time of a bolus: at the first record time, in the middle, and after a terminal bolus
  .at <- function(when) {
    do.call(
      rbind,
      lapply(split(.d1, .d1$ID), function(x) {
        .o <- x[2, ]
        .o$TIME <- when
        .o$DV <- 3.3
        if (when == 0) {
          return(rbind(x[1, ], .o, x[-1, ]))
        }
        .y <- x[1, ]
        .y$TIME <- when
        .z <- rbind(x[x$TIME < when | x$EVID == 1, ], .y, .o, x[x$TIME > when, ])
        .z[order(.z$TIME, -.z$EVID), ]
      })
    )
  }
  for (.when in c(0, 6, 24)) {
    .d <- .at(.when)
    .f <- .gr(.iv1, .d, FALSE)
    .msg <- character(0)
    .a <- withCallingHandlers(
      .gr(.iv1, .d, TRUE),
      message = function(c) {
        .msg <<- c(.msg, conditionMessage(c))
        invokeRestart("muffleMessage")
      }
    )
    .l <- paste("obs at bolus time", .when)
    expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = .l)
    # which path ran: the sweep for the first and intermediate times; after a terminal bolus every subject is refused
    if (.when < 24) {
      expect_gt(.a$env$nAdjSeeded, 0L, label = .l)
      expect_false(any(grepl("declined", .msg, fixed = TRUE)), label = .l)
    } else {
      expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L, label = .l)
    }
  }
})

test_that("a bolus at the last observation time up to rounding is not swept", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .iv1 <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  # the solver takes 0.3 and 0.1 + 0.2 as one time, so the tape has no row after the second bolus
  .d <- do.call(
    rbind,
    lapply(1:8, function(i) {
      data.frame(
        ID = i,
        TIME = c(0, 0.2, 0.3, 0.1 + 0.2),
        DV = c(NA, 3 + i / 10, NA, 5 + i / 10),
        AMT = c(100, 0, 50, 0),
        EVID = c(1, 0, 1, 0),
        CMT = 1
      )
    })
  )
  .f <- .gr(.iv1, .d, FALSE)
  .a <- .gr(.iv1, .d, TRUE)
  expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8)
  expect_true(is.null(.a$env$nAdjSeeded) || .a$env$nAdjSeeded == 0L)
})

test_that("the linCmt() sweep declines NEWIND in a slot, in both spellings", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  for (.n in c("newind", "NEWIND")) {
    .m <- eval(str2lang(sprintf(
      paste0(
        "function() { ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 }); ",
        "model({ cl <- exp(tcl + eta.cl) * %s; v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) }) }"
      ),
      .n
    )))
    .ok <- .foceiLinCmtAdjOk(rxode2::rxode2(.m))
    expect_false(isTRUE(.ok), label = .n)
    expect_match(attr(.ok, "reason"), "time-varying", fixed = TRUE, label = .n)
  }
})
