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
  expect_match(attr(.ok, "reason"), "lacks seed sets and the second-order slot terms", fixed = TRUE)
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
  # an initial amount of a linCmt() compartment
  expect_match(
    .why(function() {
      ini({ tcl <- 1; tv <- 3.45; tc0 <- 0.5; eta.cl ~ 0.3; eta.v ~ 0.1; eta.c0 ~ 0.1; add.sd <- 0.7 })
      model({
        cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); c0 <- exp(tc0 + eta.c0)
        central(0) <- c0 * v
        cp <- linCmt(); cp ~ add(add.sd)
      })
    }),
    "initial amount|time-varying|not mu-referenced|no eta|not a pure"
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

test_that("back-to-back infusions give the forward gradient (rxode2 serves or declines them at run time)", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), .lcSkip())
  .m <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; eta.v ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d0 <- .dat(FALSE, TRUE)
  .d0$CMT <- 1
  # the second infusion starts where the first one stops (t = 2)
  .d <- do.call(
    rbind,
    lapply(split(.d0, .d0$ID), function(x) {
      .y <- x[1, ]
      .y$TIME <- 2
      .z <- rbind(x[1, ], .y, x[-1, ])
      .z[order(.z$TIME, -.z$EVID), ]
    })
  )
  .f <- .gr(.m, .d, FALSE)
  .a <- .gr(.m, .d, TRUE)
  expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8)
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
  for (.cs in list(
    list("peripheral bolus", .iv2, .per, "other than the depot or central"),
    list("SS bolus", .iv1, .ss, "steady-state doses"),
    list("SS infusion", .iv1, .ssInf, "steady-state doses")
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
    .a <- .gr(.iv1, .d, TRUE)
    expect_lt(max(abs(.a$g - .f$g) / (abs(.f$g) + 1)), 1e-8, label = paste("obs at bolus time", .when))
  }
})
