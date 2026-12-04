# Events and steady state on the continuous adjoint route (foceiControl(adjointGrad = TRUE), #1496):
# bolus F / lag, modeled and data rate / dur (overlapping infusions too), replace / multiply, an eta
# in a dosing modifier or an initial condition, ss = 1 / 2.  Detected by what rxode2 covers
# (.foceiAdjointCovers()); an rxode2 without it keeps the one-message declines.

nmTest({
  skip_if_not(.foceiAdjointRxOk() && .foceiLeanRxOk(), "this rxode2 has no first-order adjoint route")
  covers <- c("events", "ss")
  have <- all(covers %in% .foceiAdjointCovers())
  tight <- function(m) rxode2::rxControl(method = m, atol = 1e-10, rtol = 1e-10)
  ctlF <- function(interaction = TRUE, maxOuterIterations = 0L, ...) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      sigdig = 8L,
      maxOuterIterations = maxOuterIterations,
      maxInnerIterations = 300L,
      interaction = interaction,
      ...
    )
  }
  rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  nSeeded <- function(f) if (is.null(f$env$nAdjSeeded)) 0L else f$env$nAdjSeeded
  # theo_sd: dose rows (EVID 101, CMT 1) and observations (CMT 2)
  theo <- function(...) {
    d <- nlmixr2data::theo_sd
    d$RATE <- 0
    d$EVID[d$EVID == 101] <- 1L # plain dose records: RATE and SS columns are read with them
    d
  }
  doseRows <- function(d) d$EVID > 0
  mk <- function(dosing, etas = "eta.f ~ 0.1", ini = "tf <- 0.1", ic = "") {
    pre <- function(x) if (nzchar(x)) paste0(x, "; ") else ""
    eval(parse(
      text = sprintf(
        "function() {
      ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; %sadd.sd <- 0.7
        eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1%s })
      model({ ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        %s
        %s
        cp <- center / v; cp ~ add(add.sd) })
    }",
        pre(ini),
        if (nzchar(etas)) paste0("; ", etas) else "",
        paste(dosing, collapse = "\n"),
        ic
      )
    ))
  }
  # (name, model, data, how many etas of dosing / ic it carries is in the model)
  cases <- function() {
    d <- theo()
    dd <- d
    dd$RATE <- ifelse(doseRows(dd), -1, 0)
    dr <- d
    dr$RATE <- ifelse(doseRows(dr), 60, 0)
    # a second dose at time 1 (overlaps the first infusion)
    ov <- function(r, time = 1) {
      x <- d[doseRows(d), ]
      x$TIME <- time
      x$AMT <- 0.4 * x$AMT
      x <- rbind(d, x)
      x <- x[order(x$ID, x$TIME, -x$EVID), ]
      x$RATE <- ifelse(x$EVID > 0, r, 0)
      x
    }
    # replace (EVID 5) / multiply (EVID 6) of the depot at time 6
    rm56 <- function(evid, amt) {
      x <- d[doseRows(d), ]
      x$TIME <- 6
      x$EVID <- evid
      x$AMT <- amt
      x <- rbind(d, x)
      x[order(x$ID, x$TIME, -x$EVID), ]
    }
    list(
      etaF = list(mk("f(depot) <- exp(tf + eta.f)"), d),
      etaLag = list(mk("alag(depot) <- exp(tl + eta.l)", "eta.l ~ 0.05", "tl <- -1.2"), d),
      etaFLag = list(
        mk(
          c("f(depot) <- exp(tf + eta.f)", "alag(depot) <- exp(tl + eta.l)"),
          "eta.f ~ 0.1; eta.l ~ 0.05",
          "tf <- 0.1; tl <- -1.2"
        ),
        d
      ),
      etaRate = list(mk("rate(depot) <- exp(tr + eta.r)", "eta.r ~ 0.1", "tr <- 4.5"), dd),
      etaDur = list(
        mk("dur(depot) <- exp(td + eta.d)", "eta.d ~ 0.1", "td <- 1.5"),
        transform(dd, RATE = ifelse(doseRows(dd), -2, 0))
      ),
      dataRateEtaF = list(mk("f(depot) <- exp(tf + eta.f)"), dr),
      overlapRate = list(mk("rate(depot) <- exp(tr + eta.r)", "eta.r ~ 0.1", "tr <- 4.3"), ov(-1, 3)),
      overlapDur = list(mk("dur(depot) <- exp(td + eta.d)", "eta.d ~ 0.1", "td <- 1.4"), ov(-2)),
      replaceEtaF = list(mk("f(depot) <- exp(tf + eta.f)"), rm56(5, 60)),
      multiplyEtaF = list(mk("f(depot) <- exp(tf + eta.f)"), rm56(6, 0.5)),
      replace = list(mk("", "", ""), rm56(5, 60)),
      etaIC = list(mk("", "eta.c ~ 0.01", "", "center(0) <- 0.1 * exp(eta.c)"), d)
    )
  }
  # the gradient at the initial estimates: the continuous adjoint and the forward analytic one
  gradPair <- function(m, d, meth, interaction = TRUE, fd = FALSE, fwd = TRUE, fdFast = TRUE, ...) {
    fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        m,
        d,
        if (interaction) "focei" else "foce",
        ctlF(interaction = interaction, rxControl = tight(meth), foceEbeTol = 1e-11, ...)
      )))
    }
    fa <- fit(adjointGrad = TRUE, ...)
    ga <- .foceiGradDirect(fa)
    gf <- if (fwd) .foceiGradDirect(fit(fast = TRUE, ...)) else ga
    r <- list(
      nl = nSeeded(fa),
      nd = sum(fa$env$nGradDecline),
      ga = ga,
      gf = gf,
      rf = if (fwd) rel(ga[names(gf)], gf) else NA_real_
    )
    if (fd) {
      nf <- intersect(names(gf), names(fixef(fa)))
      v <- .ofvFd(
        fa,
        d,
        if (interaction) "focei" else "foce",
        ctlF(interaction = interaction, rxControl = tight(meth), fast = fdFast, foceEbeTol = 1e-11),
        nf,
        richardson = TRUE
      )
      r$fd <- rel(unname(ga[nf]), unname(v))
    }
    r
  }
  # the forward gradient of a modeled / data rate with an eta is not exact (it is off by 1e-2 here, the
  # adjoint is on the finite differences to 1e-5), nor is it for overlapping modeled-duration infusions on
  # an rxode2 with the forward-sensitivity changes of main (2.8e-2): those cases are checked against
  # finite differences, and loosely against the forward gradient
  fwdOff <- c("etaRate", "dataRateEtaF", "overlapRate", "overlapDur")
  # the objective of the modeled-rate model is noisy at the 1e-3 steps (an infusion end crosses an observation
  # in some subject): no FD check for it (the modeled-duration, data-rate and overlap cases carry it)
  fdOff <- "etaRate"
  logErr <- function(what, meth, r) {
    cat(sprintf(
      "EVENTS %-14s %-9s |g|1 %.6f  vs forward %.2e  vs FD %s\n",
      what,
      meth,
      sum(abs(r$ga)),
      r$rf,
      if (is.null(r$fd)) "      -" else sprintf("%.2e", r$fd)
    ))
  }

  test_that("FOCEI gradient on event models: forward gradient and finite differences, dop853 and liblsoda", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(have, "this rxode2's continuous adjoint does not cover events and steady state")
    for (nm in names(cases())) {
      cs <- cases()[[nm]]
      for (meth in c("dop853", "liblsoda")) {
        r <- gradPair(cs[[1]], cs[[2]], meth, fd = !nm %in% fdOff)
        logErr(nm, meth, r)
        expect_gt(r$nl, 0)
        expect_equal(r$nd, 0, label = paste(nm, meth, "declines"))
        if (!nm %in% fwdOff) {
          expect_lt(r$rf, 1e-6, label = paste(nm, meth, "vs forward"))
        } else {
          expect_lt(r$rf, 0.2, label = paste(nm, meth, "vs forward (loose)"))
        }
        if (!nm %in% fdOff) expect_lt(r$fd, 5e-3, label = paste(nm, meth, "vs FD"))
      }
    }
  })

  test_that("FOCE gradient (nonmem and foce+) on event models", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(have, "this rxode2's continuous adjoint does not cover events and steady state")
    for (nm in c("etaF", "etaFLag", "etaDur", "overlapDur", "replaceEtaF", "etaIC")) {
      cs <- cases()[[nm]]
      for (foce in c("nonmem", "foce+")) {
        r <- gradPair(cs[[1]], cs[[2]], "dop853", interaction = FALSE, foce = foce)
        logErr(paste0(nm, "/", foce), "dop853", r)
        expect_gt(r$nl, 0)
        expect_lt(r$rf, if (nm %in% fwdOff) 0.2 else 1e-6, label = paste(nm, foce, "vs forward"))
      }
    }
  })

  # steady-state doses: ss = 1 / 2 bolus (with eta in F excluded: rxode2 declines a parameter-dependent F at ss)
  ssData <- function(ss, ii = 24, rate = 0) {
    d <- theo()
    i <- doseRows(d)
    d$SS <- 0L
    d$II <- 0
    d$SS[i] <- ss
    d$II[i] <- ii
    d$RATE[i] <- rate
    d
  }
  ssModel <- mk("", "", "")
  test_that("FOCEI gradient with steady-state doses (ss = 1, 2, infusion), liblsoda", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(have, "this rxode2's continuous adjoint does not cover events and steady state")
    cs <- list(ss1 = ssData(1L), ss2 = ssData(2L), ss1inf = ssData(1L, 24, 60), ss2inf = ssData(2L, 24, 60))
    for (nm in names(cs)) {
      for (meth in c("dop853", "liblsoda")) {
        # (the forward gradient is the reference only where its own solve runs: it aborts in rxode2 for ss = 1
        # on dop853 and ss = 2 on liblsoda; the finite differences of the objective are the reference there)
        fw <- nm == "ss1" && meth == "liblsoda"
        r <- gradPair(ssModel, cs[[nm]], meth, fd = TRUE, fwd = fw, fdFast = FALSE)
        logErr(nm, meth, r)
        expect_gt(r$nl, 0)
        expect_equal(r$nd, 0, label = paste(nm, meth, "declines"))
        # (the gradient carries the tolerance of the steady-state solve: ssAtol / ssRtol)
        if (fw) {
          expect_lt(r$rf, 1e-5, label = paste(nm, meth, "vs forward"))
        }
        expect_lt(r$fd, 5e-3, label = paste(nm, meth, "vs FD"))
      }
    }
  })

  test_that("a steady-state fit equals the forward fit (theo, ss = 1)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(have, "this rxode2's continuous adjoint does not cover events and steady state")
    d <- ssData(1L)
    ctl <- function(...) {
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        sigdig = 4,
        maxInnerIterations = 300L,
        outerOpt = "nlminb",
        rxControl = rxode2::rxControl(method = "liblsoda"),
        ...
      )
    }
    fa <- suppressMessages(suppressWarnings(nlmixr2(ssModel, d, "focei", ctl(adjointGrad = TRUE))))
    ff <- suppressMessages(suppressWarnings(nlmixr2(ssModel, d, "focei", ctl(fast = TRUE))))
    cat(sprintf(
      "EVENTS theo-ss fit objf adjoint %.8f forward %.8f  max |dfixef| %.2e\n",
      fa$objf,
      ff$objf,
      max(abs(fixef(fa) - fixef(ff)))
    ))
    expect_gt(nSeeded(fa), 0)
    expect_equal(fa$objf, ff$objf, tolerance = 1e-5)
    expect_equal(fixef(fa), fixef(ff), tolerance = 1e-3)
  })

  test_that("1 and 4 threads give identical gradients on event and steady-state models", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    skip_if_not(have, "this rxode2's continuous adjoint does not cover events and steady state")
    skip_if(rxode2::getRxThreads() < 4L && parallel::detectCores() < 4L, "needs 4 threads")
    cs <- cases()
    one <- function(m, d, cores, meth = "dop853") {
      f <- suppressMessages(suppressWarnings(nlmixr2(
        m,
        d,
        "focei",
        foceiControl(
          print = 0L,
          covMethod = "",
          calcTables = FALSE,
          sigdig = 4,
          maxInnerIterations = 300L,
          maxOuterIterations = 0L,
          adjointGrad = TRUE,
          rxControl = rxode2::rxControl(method = meth, cores = cores)
        )
      )))
      list(g = .foceiGradDirect(f), o = f$objf, n = nSeeded(f))
    }
    for (x in list(
      list(cs$etaFLag, "dop853"),
      list(cs$overlapRate, "liblsoda"),
      list(cs$replaceEtaF, "dop853"),
      list(list(ssModel, ssData(2L, 24, 60)), "liblsoda")
    )) {
      a <- one(x[[1]][[1]], x[[1]][[2]], 1L, x[[2]])
      b <- one(x[[1]][[1]], x[[1]][[2]], 4L, x[[2]])
      expect_gt(a$n, 0)
      expect_identical(a$g, b$g)
      expect_identical(a$o, b$o)
    }
  })

  # what rxode2 still declines: the one-message decline and the adjointGrad = FALSE gradient
  declined <- function(m, d, why, meth = "dop853") {
    note <- function(r) grep("adjointGrad:", r$msg, fixed = TRUE, value = TRUE)
    run <- function(...) {
      msgs <- character()
      f <- withCallingHandlers(
        suppressWarnings(nlmixr2(
          m,
          d,
          "focei",
          ctlF(maxOuterIterations = 2L, rxControl = rxode2::rxControl(method = meth), ...)
        )),
        message = function(c) {
          msgs <<- c(msgs, conditionMessage(c))
          invokeRestart("muffleMessage")
        }
      )
      list(f = f, msg = msgs)
    }
    ra <- run(adjointGrad = TRUE)
    # the fit a declined request is: adjointGrad = FALSE (the defaults)
    rf <- run()
    expect_length(note(ra), 1L)
    expect_match(note(ra), why, fixed = TRUE)
    expect_length(note(rf), 0L)
    expect_equal(nSeeded(ra$f), 0)
    expect_identical(ra$f$objf, rf$f$objf)
  }

  test_that("what rxode2 still declines keeps its one-message decline", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # a dosing modifier reading time; compartment-off records; EVID 7 are declined on the estimation side
    declined(
      mk("f(depot) <- exp(tf) / (1 + 0.01 * t)", "", "tf <- 0"),
      theo(),
      "a dosing modifier reading time or a time-varying covariate"
    )
    d <- theo()
    x <- d[doseRows(d), ]
    x$TIME <- 6
    x$EVID <- 7
    x$AMT <- 0
    d7 <- rbind(d, x)
    d7 <- d7[order(d7$ID, d7$TIME, -d7$EVID), ]
    declined(mk("", "", ""), d7, "compartment-off, EVID = 2, missing-DV or MDV = 1 records")
  })

  test_that("an rxode2 that covers neither keeps the replace / multiply decline (the others: test-focei-adjoint-lean.R)", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    testthat::local_mocked_bindings(.foceiAdjointCovers = function() character(0), .package = "nlmixr2est")
    cs <- cases()
    declined(cs$replace[[1]], cs$replace[[2]], "compartment-off, EVID = 2, missing-DV or MDV = 1 records")
  })
})
