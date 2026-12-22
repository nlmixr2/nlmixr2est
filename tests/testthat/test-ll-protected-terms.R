nmTest({
  # A term of an ll() row that rxode2's protected arithmetic freezes has no derivative, while the terms
  # beside it keep theirs (#2253).

  # values, and the masked derivatives of order 1 and 2 with the central differences they must equal
  .maskCheck <- function(txt, vals, dirs = c("THETA_1_", "ETA_1_"), h = 1e-5) {
    .toRx <- function(e) {
      force(e)
      rxode2::rxFromSE(e)
    }
    .p <- symengine::S(txt)
    .m <- .foceiLlMask(.p, "x")
    .l <- c(paste0("rx_v_=", .toRx(.p)), .foceiLlMaskLines(.m$nodes), paste0("rx_m_=", .toRx(.m$pred)))
    for (.d in dirs) {
      .e <- symengine::D(.m$pred, symengine::S(.d))
      .l <- c(.l, paste0("rx_d_", .d, "=", .toRx(.e)))
      for (.q in dirs) {
        .l <- c(.l, paste0("rx_e_", .d, "_", .q, "=", .toRx(symengine::D(.e, symengine::S(.q)))))
      }
    }
    .l <- gsub("ETA\\[([0-9]+)\\]", "ETA_\\1_", gsub("THETA\\[([0-9]+)\\]", "THETA_\\1_", .l))
    .mod <- rxode2::rxode2(paste(c(paste0("param(", paste(names(vals), collapse = ","), ")"), .l), collapse = "\n"))
    .ev <- function(v) {
      unlist(as.data.frame(rxode2::rxSolve(.mod, as.data.frame(c(list(id = 1, time = 0), as.list(v)))))[1, ])
    }
    .r <- .ev(vals)
    .got <- .r["rx_m_"]
    .want <- .r["rx_v_"]
    for (.d in dirs) {
      .hi <- .ev(replace(vals, .d, vals[[.d]] + h))
      .lo <- .ev(replace(vals, .d, vals[[.d]] - h))
      .got <- c(.got, .r[paste0("rx_d_", .d)], .r[paste0("rx_e_", dirs, "_", .d)])
      .c <- c("rx_v_", paste0("rx_d_", dirs))
      .want <- c(.want, ((.hi - .lo) / (2 * h))[.c])
    }
    list(n = length(.m$nodes), got = unname(.got), want = unname(.want))
  }

  test_that(".foceiLlMask() keeps the value and gives the derivatives of the protected value", {
    skip_on_cran()
    .hit <- c(THETA_1_ = 0.7, ETA_1_ = 0.2, x = 0, ON = 0, DV = 1, CMT = 1)
    .cases <- list(
      # a frozen log() beside a term that moves, and with a coefficient that moves
      list("DV*log(exp(THETA_1_+ETA_1_)*ON)-exp(THETA_1_)*THETA_1_", 1L),
      list("ETA_1_*(DV*log(THETA_1_*ON*exp(ETA_1_))-THETA_1_)", 1L),
      # the denominator of a product is protected as one
      list("-log(THETA_1_*x)-0.5*(1.2e-7*DV-x*exp(ETA_1_))^2/(THETA_1_*x)^2-ETA_1_^2", 2L),
      # nested operands
      list("ETA_1_*log(1e-3+log(THETA_1_*ON))+THETA_1_^2", 2L),
      # an endpoint indicator, a function argument and a real power
      list("rxEq(CMT,1)*(log(THETA_1_*ON)-ETA_1_*THETA_1_)+(1-ON)*exp(ETA_1_)", 1L),
      list("1e-9*(THETA_1_*ON)^(-0.5)*ETA_1_+gamma(1+1e-15/(THETA_1_*ON))*ETA_1_", 2L),
      # only the base is protected: the value still moves with the exponent
      list("1e-9*(THETA_1_*ON)^(-THETA_1_)*ETA_1_+THETA_1_", 1L),
      # in a sum, a number times a power is a power and not a division
      list("ETA_1_*(THETA_1_+1e-9*x^(-1/2))", 1L),
      list("ETA_1_*(THETA_1_-2e-31*x^(-2))", 1L),
      # an argument that holds another one, in either order
      list("ifelse(rxEq(CMT,2),log(THETA_1_*DV),log(THETA_1_*DV)+log(THETA_1_*ON))*ETA_1_", 2L),
      list("ifelse(rxEq(CMT,1),log(THETA_1_*DV)+log(THETA_1_*ON),log(THETA_1_*DV))*ETA_1_", 2L),
      # a log() rxode2 writes as a function it does not protect
      list("ETA_1_*log(beta(600+THETA_1_,600+x))+THETA_1_^2", 1L),
      list("ETA_1_*(exp(THETA_1_)-exp(ETA_1_+THETA_1_*log(2-exp(-x))))", 1L),
      # a log() of parameters alone
      list("ETA_1_*log(ETA_1_-THETA_1_)+THETA_1_^2", 1L)
    )
    for (.c in .cases) {
      for (.v in list(.hit, replace(.hit, c("x", "ON"), c(1.3, 1)))) {
        .r <- .maskCheck(.c[[1]], .v)
        expect_equal(.r$n, .c[[2]], info = .c[[1]])
        expect_equal(.r$got, .r$want, tolerance = 1e-6, info = .c[[1]])
      }
    }
  })

  test_that("an operand that overflows without being frozen leaves the other derivatives finite", {
    skip_on_cran()
    .r <- .maskCheck("THETA_1_/(1+x^(-2))", c(THETA_1_ = 0.7, ETA_1_ = 0.2, x = 1e-155), dirs = "THETA_1_")
    expect_equal(.r$n, 2L)
    expect_equal(.r$got, .r$want)
  })

  test_that(".foceiLlMask() leaves alone what cannot freeze", {
    # no parameter or state in the operand, a positive power, a divisor of parameters alone, a linCmt() or
    # history call's arguments
    for (.p in c("log(WT)+DV/WT+THETA_1_^2", "x/THETA_1_", "exp(ETA_1_)*lag(v, x^(-1))")) {
      .m <- .foceiLlMask(symengine::S(.p), "x")
      expect_length(.m$nodes, 0L)
      expect_identical(symengine::get_str(.m$pred), symengine::get_str(symengine::S(.p)))
    }
    # the other powers of a masked operand's base are not rewritten
    .m <- .foceiLlMask(symengine::S("x^2+1/x"), "x")
    expect_identical(symengine::get_str(symengine::D(.m$pred, symengine::S("x"))), "2*x - rx_llg_1_/x^2")
  })

  .ctl <- laplaceControl(
    print = 0L,
    covMethod = "",
    calcTables = FALSE,
    fast = TRUE,
    etaPolish = "none",
    sigdig = 8,
    maxOuterIterations = 0L,
    maxInnerIterations = 300L,
    rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10)
  )

  # events (DV = 1) at zero hazard (FZ = 1): the switch is off, or no drug yet
  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 6, ]
  .i <- seq_len(nrow(.dat))
  .dat$ON <- as.integer(.i %% 4 != 0)
  .dat$DV <- as.integer(.dat$EVID == 0 & .i %% 2 == 0)
  .dat$FZ <- as.integer(.dat$ON == 0 | .dat$TIME == 0)
  .dat$LATE <- as.integer(.dat$TIME > 4)

  .fit <- function(m, dat = .dat) suppressMessages(suppressWarnings(nlmixr2(m, dat, "laplace", .ctl)))
  # the same log-density with the frozen log() written as the constant it is
  .ref <- function(m) {
    .t <- paste(deparse(m), collapse = "\n")
    .r <- sub("DV * log(haz)", "DV * (log(haz * (1 - FZ) + FZ) - 36.04365338911715 * FZ)", .t, fixed = TRUE)
    stopifnot(!identical(.r, .t))
    eval(parse(text = .r))
  }

  # the columns/lines of the models a fit compiles that carry the masks
  .maskedModels <- function(m) {
    .ui <- rxode2::.copyUi(rxode2::rxode2(m))
    assign("control", .ctl, envir = .ui)
    unlink(.ui$foceiModelCache)
    .n <- character(0)
    .orig <- .nlmixr2estRxode2
    local_mocked_bindings(.nlmixr2estRxode2 = function(model, ...) {
      .r <- .orig(model, ...)
      .l <- rxode2::rxModelVars(.r)$lhs
      .tx <- rxode2::rxModelVars(.r)$model[["normModel"]]
      if (grepl("rx_llg_1_", .tx, fixed = TRUE)) {
        .n <<- c(
          .n,
          if ("rx__d2pred_1_1__" %in% .l) {
            "hess2"
          } else if ("rx_predf_" %in% .l) {
            "outer"
          } else {
            "inner"
          }
        )
      }
      .r
    })
    list(fit = .fit(m), models = sort(unique(.n)))
  }

  test_that("a frozen term beside a moving one has no part in the mode, objective or gradient", {
    skip_on_cran()
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        tlh <- -1.2
        eta.cl ~ 0.2
      })
      model({
        cl <- exp(tcl + eta.cl)
        d / dt(depot) <- -exp(tka) * depot
        d / dt(center) <- exp(tka) * depot - cl / exp(tv) * center
        haz <- exp(tlh) * center / exp(tv) * ON
        d / dt(cumhaz) <- haz
        ll(err) ~ DV * log(haz) - cumhaz
      })
    }
    .c <- .maskedModels(.m)
    expect_equal(.c$models, c("hess2", "inner", "outer"))
    .f <- .c$fit
    .f0 <- .fit(.ref(.m))
    expect_equal(.f$eta$eta.cl, .f0$eta$eta.cl, tolerance = 1e-3)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-7)
    .th <- .f0$theta * 1.02
    .om <- .f0$omega * 1.1
    .o <- function(t) nlmixr2ObjGrad(.f, theta = t, omega = .om)
    .g <- .o(.th)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0)
    .fd <- vapply(
      seq_along(.th),
      function(.i) {
        .h <- replace(numeric(length(.th)), .i, 1e-3)
        (.o(.th + .h)$objective - .o(.th - .h)$objective) / 2e-3
      },
      0
    )
    expect_equal(unname(.g$gradient[seq_along(.th)]), .fd, tolerance = 1e-4)
  })

  .linCmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tlh <- -1.2
      eta.cl ~ 0.2
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      cp <- linCmt()
      haz <- exp(tlh) * cp * ON
      ll(err) ~ DV * log(haz) - exp(tlh) * cp / 5
    })
  }

  test_that("a frozen term of a linCmt() log-density has no derivative, with or without the carry", {
    skip_on_cran()
    # a time-varying covariate on a linCmt() parameter takes the sensitivity carry
    .carry <- eval(parse(
      text = sub("tcl + eta.cl", "tcl + eta.cl + 0.3 * LATE", paste(deparse(.linCmt), collapse = "\n"), fixed = TRUE)
    ))
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.carry))
    assign("control", .ctl, envir = .ui)
    .s <- suppressMessages(rxUiGet.foceiEnv(list(.ui)))
    expect_false(is.null(.s$..linCmtCarryPairs))
    expect_match(.s$..inner, "rx_llg_1_", fixed = TRUE)
    for (.m in list(.linCmt, .carry)) {
      .f <- .fit(.m)
      .f0 <- .fit(.ref(.m))
      expect_equal(.f$eta$eta.cl, .f0$eta$eta.cl, tolerance = 1e-6)
      expect_equal(.f$objf, .f0$objf, tolerance = 1e-8)
      .g <- lapply(list(.f, .f0), nlmixr2ObjGrad, theta = .f0$theta * 1.02, omega = .f0$omega)
      expect_gt(attr(.g[[1]], "nAnalyticGradDirect"), 0)
      expect_equal(.g[[1]]$gradient, .g[[2]]$gradient, tolerance = 1e-5)
    }
  })

  test_that("a frozen linCmt() term is masked when only f() or alag() moves the concentration", {
    skip_on_cran()
    .m <- function() {
      ini({
        tb <- -1
        eta.f ~ 0.1
      })
      model({
        ka <- 1.57
        cl <- 2.72
        v <- 31.5
        f(depot) <- 0.8 * exp(eta.f)
        cp <- linCmt()
        haz <- 0.3 * cp * ON
        ll(err) ~ DV * log(haz) - exp(tb) * cp
      })
    }
    .f <- .fit(.m)
    .f0 <- .fit(.ref(.m))
    expect_equal(.f$eta$eta.f, .f0$eta$eta.f, tolerance = 1e-6)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-8)
  })

  test_that("a lag()ged variable's frozen term has no derivative", {
    skip_on_cran()
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tlh <- -1.2
        eta.cl ~ 0.2
      })
      model({
        cl <- exp(tcl + eta.cl)
        d / dt(depot) <- -1.5 * depot
        d / dt(center) <- 1.5 * depot - cl / exp(tv) * center
        cp <- center / exp(tv)
        haz <- exp(tlh + eta.cl) * cp * ON
        w <- DV * log(haz) - cp / 5
        ll(err) ~ w + 0.3 * lag0(w, 1) - 0.1 * lag0(cp, 1) * exp(tlh)
      })
    }
    .f <- .fit(.m)
    .f0 <- .fit(.ref(.m))
    expect_equal(.f$eta$eta.cl, .f0$eta$eta.cl, tolerance = 1e-6)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-8)
  })

  test_that("a frozen term that reads a reassigned lag()ged variable has no derivative", {
    skip_on_cran()
    .m <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        haz <- exp(tl + eta.l) - 5 * FZ
        lp <- DV * log(haz)
        haz <- 2 * haz + eta.l
        ll(err) ~ lp - exp(tl + eta.l) - 0.1 * lag0(haz, 1)
      })
    }
    .d <- .dat[.dat$EVID == 0, ]
    # the operand is negative on these rows: it moves, its log() does not
    .d$FZ <- 1L - .d$ON
    .f <- .fit(.m, .d)
    .f0 <- .fit(.ref(.m), .d)
    expect_equal(.f$eta$eta.l, .f0$eta$eta.l, tolerance = 1e-6)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-8)
  })

  test_that("the guard of a reassigned lag()ged variable steps by what still moves in it", {
    skip_on_cran()
    .m <- function() {
      ini({
        tl <- 0.5
        eta.l ~ 0.2
      })
      model({
        haz <- exp(tl + eta.l) * ON
        v <- DV * log(haz) - (tl + eta.l)
        w <- v
        v <- 2 * v + 1
        ll(err) ~ w + 0 * lag0(v, 1) - 0.1 * ON * exp(tl + eta.l)
      })
    }
    .d <- .dat[.dat$EVID == 0, ]
    .d$FZ <- 1L - .d$ON
    .f <- .fit(.m, .d)
    .f0 <- .fit(.ref(.m), .d)
    expect_equal(.f$eta$eta.l, .f0$eta$eta.l, tolerance = 1e-6)
    expect_equal(.f$objf, .f0$objf, tolerance = 1e-8)
  })

  test_that("the exact Hessian of a closed-form density built apart from the inner model is masked", {
    skip_on_cran()
    .m <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 32
        eta.cl ~ 0.3
        eta.v ~ 0.1
        prop.sd <- 0.2
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- tv * exp(eta.v)
        d / dt(depot) <- -exp(tka) * depot
        d / dt(center) <- exp(tka) * depot - cl / v * center
        cp <- center / v
        cp ~ prop(prop.sd) + dnorm()
      })
    }
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.m))
    assign("control", foceiControl(fast = TRUE), envir = .ui)
    .s <- suppressMessages(rxUiGet.foceiHdEta(list(.ui)))
    expect_null(.s$..llMask)
    .p <- get("rx_pred_", .foceiWithLlik(rxUiGet.loadPruneSens(list(.ui))))
    .s <- .foceiAddHdEta2(.s, pred = .p)
    expect_true(any(startsWith(.s$..HdEta2, "rxh_llg_1_~")))
    expect_true(any(grepl("rxh_llg_1_", .s$..HdEta2[!startsWith(.s$..HdEta2, "rxh_ll")], fixed = TRUE)))
    # an observation at a zero prediction has no curvature, one at a positive prediction has
    .e <- suppressMessages(rxUiGet.foceiEnv(list(.ui)))
    .h <- suppressMessages(rxode2::rxode2(paste0(.uiGetThetaEtaParams(.ui, TRUE), "\n", .e$..innerHess2)))
    .d <- .dat[.dat$ID == 1, c("ID", "TIME", "AMT", "EVID", "CMT")]
    .d$DV <- 1
    .p <- c("THETA[1]" = 0.45, "THETA[2]" = 1, "THETA[3]" = 32, "THETA[4]" = 0.2, "ETA[1]" = 0.1, "ETA[2]" = 0.1)
    .r <- rxode2::rxSolve(.h, .p, .d, returnType = "data.frame")
    .r <- as.matrix(.r[startsWith(names(.r), "rx__d2pred_")])
    expect_equal(ncol(.r), 3L)
    expect_true(all(.r[1, ] == 0))
    expect_true(all(is.finite(.r)) && all(.r[2, ] != 0))
  })

  test_that("a theta that divides the prediction keeps the chain rule over the density's arguments", {
    skip_on_cran()
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 32
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.2
      })
      model({
        v <- tv * exp(eta.v)
        d / dt(center) <- -exp(tcl + eta.cl) / v * center
        cp <- center / v
        cp ~ add(add.sd) + dnorm()
      })
    }
    .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(.m))
    .am <- .foceiAnalyticAugModelDirs(.ui, c("ETA_1_", "ETA_2_", "THETA_1_", "THETA_2_"), llik = TRUE, third = TRUE)
    expect_false(is.null(.am$cols$lap))
  })
})
