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
  .r <- attr(nlmixr2est:::.foceiLinCmtAdjOk(), "reason")
  if (is.null(.r)) "linCmt() costate sweep" else .r
}

test_that("adjointGrad serves linCmt() models: the gradient equals the forward one", {
  skip_on_cran()
  skip_if_not(isTRUE(nlmixr2est:::.foceiLinCmtAdjOk()), .lcSkip())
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
  skip_if_not(isTRUE(nlmixr2est:::.foceiLinCmtAdjOk()), .lcSkip())
  .fEta <- function() {
    ini({ tcl <- 1; tv <- 3.45; tf <- 0.4; eta.cl ~ 0.3; eta.f ~ 0.1; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl); v <- exp(tv); cp <- linCmt(); f(central) <- expit(tf + eta.f); cp ~ add(add.sd) })
  }
  .nonMu <- function() {
    ini({ tcl <- 1; tv <- 3.45; eta.cl ~ 0.3; add.sd <- 0.7 })
    model({ cl <- exp(tcl + eta.cl) * (1 + tv * 0); v <- exp(tv); cp <- linCmt(); cp ~ add(add.sd) })
  }
  .d <- .dat(FALSE, FALSE)
  .d$CMT <- 1
  for (.m in list(.fEta, .nonMu)) {
    .ui <- rxode2::rxode2(.m)
    .ok <- nlmixr2est:::.foceiLinCmtAdjOk(.ui)
    expect_false(isTRUE(.ok))
    expect_true(nzchar(attr(.ok, "reason")))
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
    all(nlmixr2est:::.rxode2Optional()[c("linCmtAdjSet", "linCmtAdjGrad")]),
    "rxode2 without the linCmt() costate driver"
  )
  # the probe's answer is replaced, so nothing is uninstalled
  withr::local_options(nlmixr2est.lincmtEntries = FALSE)
  .ok <- nlmixr2est:::.foceiLinCmtAdjOk()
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
    all(nlmixr2est:::.rxode2Optional()[c("linCmtAdjSet", "linCmtAdjGrad")]),
    "rxode2 without the linCmt() costate driver"
  )
  # the entry-point decline fires first when rxode2lincmt lacks the costate entry points; forcing the probe
  # TRUE there would call missing entry points, so this test needs the real ones
  skip_if_not(isTRUE(nlmixr2est:::.foceiLinCmtEntriesOk()), "rxode2lincmt without the linCmt() costate entry points")
  # an older driver reports no `caps`; the report is replaced, so nothing is uninstalled
  withr::local_options(nlmixr2est.lincmtDriverCaps = character(0))
  .ok <- nlmixr2est:::.foceiLinCmtAdjOk()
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
  expect_true(is.logical(nlmixr2est:::.foceiLinCmtDriverOk()))
})
