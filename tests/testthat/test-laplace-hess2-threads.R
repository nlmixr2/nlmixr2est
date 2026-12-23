nmTest({
  # The exact inner Hessian of laplace (without fast) solves the second-order model
  # under its own dose-event sensitivities.  Each thread has its own shape, so the
  # subject loops run in parallel and give the bits of a one-thread fit.
  .h2Model <- function() {
    ini({
      tka <- 0.3; tcl <- 1; tv <- 3.4; tl <- -1.5; tr <- 4
      eta.f ~ 0.05; eta.l ~ 0.05; eta.r ~ 0.05; eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- exp(eta.f)
      alag(depot) <- exp(tl + eta.l)
      rate(center) <- exp(tr + eta.r)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  .h2Dur <- function() {
    ini({
      tka <- 0.3; tcl <- 1; tv <- 3.4; td <- 0.5
      eta.d ~ 0.05; eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      dur(center) <- exp(td + eta.d)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  # an ll() endpoint takes the same second-order route
  .h2Pois <- function() {
    ini({
      tka <- 0.3
      tcl <- 1
      tv <- 3.4
      tl <- -1.5
      tr <- 4
      eta.f ~ 0.05
      eta.l ~ 0.05
      eta.r ~ 0.05
      eta.cl ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      f(depot) <- exp(eta.f)
      alag(depot) <- exp(tl + eta.l)
      rate(center) <- exp(tr + eta.r)
      lam <- 1 + center / v
      y ~ dpois(lam)
    })
  }

  # subjects take turns: bolus, infusion by the data, modeled rate, steady state
  .h2Data <- function(n = 12L, modeled = -1, seed = 1L) {
    set.seed(seed)
    .t <- c(0.5, 1, 2, 4, 6, 9, 11.5)
    do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        .dose <- data.frame(ID = i, TIME = 0, DV = 0, AMT = 320, EVID = 1L, CMT = 1L, RATE = 0, SS = 0, II = 0)
        .k <- i %% 4L
        if (.k == 1L) {
          .dose$CMT <- 2L
        }
        if (.k == 1L) {
          .dose$RATE <- 80
        }
        if (.k == 2L) {
          .dose$CMT <- 2L
        }
        if (.k == 2L) {
          .dose$RATE <- modeled
        }
        if (.k == 3L) {
          .dose$SS <- 1
        }
        if (.k == 3L) {
          .dose$II <- 12
        }
        .obs <- data.frame(ID = i, TIME = .t, DV = 0, AMT = 0, EVID = 0L, CMT = 2L, RATE = 0, SS = 0, II = 0)
        .obs$DV <- pmax(
          8 * (exp(-0.09 * .t) - exp(-1.35 * .t)) * exp(rnorm(1, 0, 0.2)) + rnorm(length(.t), 0, 0.5),
          0.1
        )
        rbind(.dose, .obs)
      })
    )
  }

  # objective, etas and outer gradient at two parameter points
  .h2Eval <- function(model, data, cores, ...) {
    .res <- list()
    .hook <- function(par, fn, gr, lower = -Inf, upper = Inf, control = list(), ...) {
      for (k in 1:2) {
        .x <- par + 0.01 * k
        .res[[k]] <<- list(f = fn(.x), g = as.numeric(gr(.x)))
      }
      list(x = par, convergence = 0L, message = "")
    }
    .fit <- suppressMessages(suppressWarnings(nlmixr2(
      model,
      data,
      "laplace",
      laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        outerOpt = .hook,
        rxControl = rxode2::rxControl(cores = cores),
        ...
      )
    )))
    list(res = .res, eta = as.data.frame(.fit$eta), hess2 = .fit$env$nInnerSolves[["hess2"]])
  }

  .h2Track <- function(on) .Call(`_nlmixr2est_nmRxThreadIdTrack`, on, PACKAGE = "nlmixr2est")
  .h2Parallel <- function() .Call(`_nlmixr2est_nmRxThreadIdMissTest`, TRUE, PACKAGE = "nlmixr2est")
  # can this build give each thread its own shape?  With a name, look that function up instead
  .h2ThreadShape <- function(name = NULL) .Call(`_nlmixr2est_esThreadShape`, name, PACKAGE = "nlmixr2est")

  # the same bits on every number of threads, and forked loops where rxode2 has per-thread shapes
  .h2Same <- function(model, data, ...) {
    .one <- .h2Eval(model, data, 1L, ...)
    expect_gt(.one$hess2, 0)
    for (.cores in c(2L, 4L)) {
      .h2Parallel()
      .par <- .h2Eval(model, data, .cores, ...)
      .n <- .h2Parallel()
      if (.h2ThreadShape()) {
        expect_gt(.n[1], 0L) # the subject loops did fork
      }
      expect_identical(.par$res, .one$res)
      expect_identical(.par$eta, .one$eta)
    }
  }

  # an older rxode2 leaves the loops serial: the comparisons above say nothing about the parallel route then
  .h2Reached <- function() {
    skip_if_not(.h2ThreadShape(), "parallel path not reached: no per-thread event-sensitivity shape in rxode2")
  }

  for (.case in c("rate", "dur", "pois")) {
    test_that(paste("laplace with dose events is the same on 1, 2 and 4 threads:", .case), {
      skip_if_not(.h2Parallel()[3] == 1L, "no OpenMP")
      .was <- .h2Track(TRUE)
      on.exit(.h2Track(.was))
      .model <- switch(.case, rate = .h2Model, dur = .h2Dur, pois = .h2Pois)
      .data <- .h2Data(modeled = if (.case == "dur") -2 else -1)
      if (.case == "pois") {
        .data$DV <- round(.data$DV)
      }
      # the same subjects in another order
      .ord <- c(5, 12, 2, 9, 7, 1, 11, 4, 6, 3, 10, 8)
      .shuffled <- do.call(
        rbind,
        lapply(seq_along(.ord), function(i) {
          .d <- .data[.data$ID == .ord[i], ]
          .d$ID <- i
          .d
        })
      )
      for (.d in list(.data, .shuffled)) {
        .h2Same(.model, .d)
      }
      .h2Reached()
    })
  }

  test_that("an rxode2 without the per-thread shape function leaves the loops serial", {
    skip_if_not(.h2Parallel()[3] == 1L, "no OpenMP")
    .was <- .h2Track(TRUE)
    on.exit({
      .h2Track(.was)
      .h2ThreadShape("rxode2EventSensThreadShape")
    })
    .data <- .h2Data()
    .one <- .h2Eval(.h2Model, .data, 1L)
    expect_false(.h2ThreadShape("rxode2NoSuchFunction"))
    # twice: the second fit used to meet the unfinished lookup of the first
    for (k in 1:2) {
      .par <- .h2Eval(.h2Model, .data, 2L)
      expect_identical(.par$res, .one$res)
      expect_identical(.par$eta, .one$eta)
    }
  })

  .h2LinCmt <- function() {
    ini({
      tka <- 0.3; tcl <- 1; tv <- 3.4; tl <- -1.5; tke0 <- 0
      eta.f ~ 0.05; eta.l ~ 0.05; eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      f(depot) <- exp(eta.f)
      alag(depot) <- exp(tl + eta.l)
      cc <- linCmt()
      d/dt(ce) <- exp(tke0) * (cc - ce)
      ce ~ add(add.sd)
    })
  }

  # bolus and steady-state doses into depot
  .h2Depot <- function() {
    .d <- .h2Data()
    .d[.d$EVID == 1L, "CMT"] <- 1L
    .d[.d$EVID == 1L, "RATE"] <- 0
    .d
  }

  test_that("laplace with dose events is the same on 1, 2 and 4 threads: linCmt() with an ODE", {
    skip_if_not(.h2Parallel()[3] == 1L, "no OpenMP")
    .was <- .h2Track(TRUE)
    on.exit(.h2Track(.was))
    .d <- .h2Depot()
    # linCmt() names its own depot
    .d$CMT <- ifelse(.d$EVID == 1L, "depot", "ce")
    .h2Same(.h2LinCmt, .d)
    .h2Reached()
  })

  test_that("a subject whose solves fail inside the loop gives the same on 1, 2 and 4 threads", {
    skip_if_not(.h2Parallel()[3] == 1L, "no OpenMP")
    .was <- .h2Track(TRUE)
    on.exit(.h2Track(.was))
    .model <- function() {
      ini({
        tka <- 0.3; tcl <- 1; tv <- 3.4
        eta.f ~ 0.05; eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center + GROW * center^2
        f(depot) <- exp(eta.f)
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .d <- .h2Depot()
    .d$GROW <- ifelse(.d$ID == 5, 1, 0) # center blows up
    .h2Same(.model, .d)
    .h2Reached()
  })
})
