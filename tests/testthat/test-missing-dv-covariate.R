nmTest({
  # the covariate steps from 1 to 5 at a record without a DV
  .d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      data.frame(
        id = i,
        time = c(0, 1, 2, 3, 4, 6, 8),
        evid = c(1, 0, 0, 0, 0, 0, 0),
        amt = c(10, 0, 0, 0, 0, 0, 0),
        wt = c(1, 1, 1, 5, 5, 5, 1) + i / 10
      )
    })
  )
  .d$dv <- ifelse(.d$evid == 1, 0, 3 * exp(-0.05 * .d$wt * .d$time) + 0.1 * sin(.d$time * .d$id))
  .d$dv[.d$time == 3] <- NA

  test_that("the nlm family and nlme keep the covariates of a record without a DV", {
    .pop <- function() {
      ini({
        tv <- log(3)
        sd <- 0.3
      })
      model({
        v <- exp(tv)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .mix <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .fit <- function(mod, est, ctl) suppressWarnings(suppressMessages(nlmixr2(mod, .d, est, control = ctl)))
    .ref <- .fit(.pop, "focei", foceiControl(print = 0, covMethod = ""))
    for (.est in c("nlm", "nlminb", "bobyqa", "nls")) {
      .ctl <- switch(
        .est,
        nlm = nlmControl(print = 0),
        nlminb = nlminbControl(print = 0),
        bobyqa = bobyqaControl(print = 0),
        nls = nlsControl(print = 0)
      )
      .f <- .fit(.pop, .est, .ctl)
      expect_equal(.f$objf, .ref$objf, tolerance = 1e-3, info = .est)
      expect_equal(.f$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3, info = .est)
    }
    # no between-subject variability in the data
    .f <- .fit(.mix, "nlme", nlmeControl(verbose = FALSE, returnObject = TRUE))
    expect_equal(.f$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
  })

  test_that("nlm and nlme with mtime() and a subject without observations", {
    .pop <- function() {
      ini({
        tv <- log(3)
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .mix <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .d2 <- .d
    .d2$dv[.d2$id == 2 & .d2$evid == 0] <- NA
    .fit <- function(mod, est, ctl) suppressWarnings(suppressMessages(nlmixr2(mod, .d2, est, control = ctl)))
    .ref <- .fit(.pop, "focei", foceiControl(print = 0, covMethod = ""))
    .nlm <- .fit(.pop, "nlm", nlmControl(print = 0))
    .nlme <- .fit(.mix, "nlme", nlmeControl(verbose = FALSE, returnObject = TRUE))
    expect_equal(nrow(.nlm), 18L)
    expect_equal(nrow(.nlme), 18L)
    expect_equal(.nlm$objf, .ref$objf, tolerance = 1e-3)
    expect_equal(.nlm$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
    expect_equal(.nlme$theta[["tv"]], .ref$theta[["tv"]], tolerance = 1e-3)
  })

  test_that("augPred() of a model with mtime()", {
    .mod <- function() {
      ini({
        tv <- log(3)
        eta.v ~ 0.04
        sd <- 0.3
      })
      model({
        mtime(m1) <- 2.5
        v <- exp(tv + eta.v)
        d/dt(central) <- -0.05 * wt * central
        cp <- central / v
        cp ~ add(sd)
      })
    }
    .f <- suppressWarnings(suppressMessages(nlmixr2(
      .mod,
      .d,
      "focei",
      control = foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
    )))
    .a <- as.data.frame(augPred(.f))
    # the mtime() records of the solve are not predictions of an endpoint
    expect_equal(levels(.a$Endpoint), "central")
    expect_false(2.5 %in% .a$time)
    .a <- .a[.a$ind == "Individual" & .a$id == 1, ]
    .t <- as.data.frame(.f)
    .t <- .t[.t$ID == 1 & .t$TIME %in% c(1, 4, 6), ]
    expect_equal(.a$values[match(.t$TIME, .a$time)], .t$IPRED, tolerance = 1e-5)
  })

  # the covariates differ at a record without a DV whose compartment is the
  # output, so no other record is there to carry them into the lhs walk
  .cpRow <- function(d) {
    .d <- d[d$time != 3, ]
    .d$cmt <- ifelse(.d$evid == 1, "central", "cp")
    .e <- data.frame(id = unique(.d$id), time = 2.5, evid = 2, amt = 0, wt = 5, dv = NA, cmt = "cp")
    .d <- rbind(.d, .e)
    .d[order(.d$id, .d$time), ]
  }

  # nlm's objective and gradient at the initial estimates, and central differences
  .nlmStart <- function(mod, data) {
    .ui <- rxode2::assertRxUi(mod)
    .ctl <- nlmControl(print = 0L, solveType = "grad")
    .ret <- new.env(parent = emptyenv())
    .foceiPreProcessData(data, .ret, .ui, .ctl$rxControl)
    on.exit(.nlmFreeEnv())
    .p <- setNames(.ui$nlmParIni, .ui$nlmParName)
    .x <- .nlmSetupEnv(.p, .ui, .ret$dataSav, .ui$nlmSensModel, .ctl)$par.ini + 0
    .fd <- vapply(
      seq_along(.x),
      function(i) {
        .e <- replace(numeric(length(.x)), i, 1e-5)
        (nlmSolveR(.x + .e) - nlmSolveR(.x - .e)) / 2e-5
      },
      numeric(1)
    )
    .g <- .nlmixrNlmFunC(.x)
    list(obj = as.numeric(.g), grad = as.numeric(attr(.g, "gradient")), fd = .fd)
  }

  test_that("nlm carries the linCmt() sensitivities over an EVID = 2 row of the output compartment", {
    .mod <- function() {
      ini({
        tcl <- log(0.15)
        tv <- log(3)
        sd <- 0.3
      })
      model({
        cl <- exp(tcl) * wt
        v <- exp(tv)
        cp <- linCmt()
        cp ~ add(sd)
      })
    }
    .r <- .nlmStart(.mod, .cpRow(.d))
    expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
  })

  test_that("nlm sees an EVID = 2 row of the output compartment in lag0()", {
    .mod <- function() {
      ini({
        tv <- log(3)
        sd <- 0.3
      })
      model({
        v <- exp(tv)
        w2 <- wt * 2
        d/dt(central) <- -0.05 * central
        cp <- central / v + 0.1 * lag0(w2)
        cp ~ add(sd)
      })
    }
    .d2 <- .cpRow(.d)
    .s <- rxode2::rxSolve(
      rxode2::rxode2({
        v <- 3
        w2 <- wt * 2
        d/dt(central) <- -0.05 * central
        cp <- central / v + 0.1 * lag0(w2)
      }),
      .d2,
      returnType = "data.frame",
      addDosing = FALSE
    )
    .o <- .d2[.d2$evid == 0, ]
    .cp <- .s$cp[match(paste(.o$id, .o$time), paste(.s$id, .s$time))]
    .r <- .nlmStart(.mod, .d2)
    expect_equal(.r$obj, -sum(stats::dnorm(.o$dv, .cp, 0.3, log = TRUE)), tolerance = 1e-6)
  })
})
