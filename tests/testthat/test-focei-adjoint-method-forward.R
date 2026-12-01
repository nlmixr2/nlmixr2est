nmTest({
  skip_if_not_installed("nlmixr2data")
  # an adjoint (s) method refuses the inner model (forward sensitivities without
  # the adjoint expansion), so a fit asking for one failed; it now solves with
  # the forward method of the same code (code - 200)
  one.cmt <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(method, est = "focei") {
    suppressMessages(nlmixr(
      one.cmt,
      nlmixr2data::theo_sd,
      est,
      foceiControl(
        maxOuterIterations = 0,
        print = 0,
        covMethod = "",
        calcTables = FALSE,
        rxControl = rxode2::rxControl(method = method)
      )
    ))
  }

  test_that("a focei fit with an adjoint method solves with its forward method", {
    for (.m in c("dop853s", "ros43s", "radauiia5s")) {
      .b <- sub("s$", "", .m)
      expect_message(
        nlmixr(
          one.cmt,
          nlmixr2data::theo_sd,
          "focei",
          foceiControl(
            maxOuterIterations = 0,
            print = 0,
            covMethod = "",
            calcTables = FALSE,
            rxControl = rxode2::rxControl(method = .m)
          )
        ),
        paste0("method='", .b, "'"),
        fixed = TRUE
      )
      expect_equal(.fit(.m)$objf, .fit(.b)$objf, label = .m)
    }
  })

  test_that("the mapping keeps forward methods and maps every adjoint code to its forward code", {
    .ctl <- rxode2::rxControl(method = "liblsoda")
    expect_identical(.rxControlAdjointForward(.ctl), .ctl)
    .idx <- rxode2::odeMethodToInt(NULL)
    for (.m in c("rk4s", "ros4s", "cvodesadj", "backwardEulers", "liblsodaadj")) {
      .f <- .rxControlAdjointForward(rxode2::rxControl(method = .m))$method
      expect_identical(unname(.f), as.integer(.idx[[.m]] - 200L), label = .m)
      expect_identical(.f, rxode2::rxControl(method = names(.f))$method, label = .m)
    }
  })

  test_that("an nlm-family fit with an adjoint method notes it once", {
    pop <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .nlm <- function(method) {
      nlmixr(
        pop,
        nlmixr2data::theo_sd,
        "nlminb",
        nlminbControl(print = 0, calcTables = FALSE, rxControl = rxode2::rxControl(method = method))
      )
    }
    .msgs <- character(0)
    .f1 <- withCallingHandlers(.nlm("dop853s"), message = function(m) {
      .msgs <<- c(.msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    })
    expect_equal(sum(grepl("is an adjoint method", .msgs, fixed = TRUE)), 1L)
    expect_equal(.f1$objf, suppressMessages(.nlm("dop853"))$objf)
  })

  test_that("a general-likelihood saem fit with phi1Hessian solves its innerHess2 forward", {
    mLl <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        lsd <- fixed(log(0.7))
        eta.ka ~ 0.6
        eta.cl ~ 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        sd <- exp(lsd)
        ll(err) ~ -lsd - 0.5 * log(2 * pi) - 0.5 * ((DV - cp) / sd)^2
      })
    }
    .saem <- function(method) {
      suppressMessages(nlmixr(
        mLl,
        nlmixr2data::theo_sd,
        "saem",
        saemControl(
          nBurn = 5,
          nEm = 5,
          print = 0,
          calcTables = FALSE,
          phi1Hessian = TRUE,
          seed = 42,
          rxControl = rxode2::rxControl(method = method)
        )
      ))
    }
    # saem's own (sensitivity-free) model may still solve with the adjoint method
    expect_equal(.saem("dop853s")$objf, .saem("dop853")$objf, tolerance = 1e-5)
  })
  test_that("a delay focei fit keeps the default fit's solver: only the default method becomes dense dop853", {
    skip_on_cran()
    dde <- function() {
      ini({
        tk <- log(0.3)
        ta <- log(2)
        eta.k ~ 0.03
        add.sd <- 0.05
      })
      model({
        k <- exp(tk + eta.k)
        a <- exp(ta)
        y(0) <- a
        d / dt(y) <- -k * delay(y, 1)
        past(y, 1) <- a
        y ~ add(add.sd)
      })
    }
    .m <- rxode2::rxode2("y(0)<-2\nd/dt(y)<- -0.3*delay(y,1)\npast(y,1)<-2\n")
    .s <- rxode2::rxSolve(.m, rxode2::et(seq(0.5, 5, by = 0.5)), atol = 1e-9, rtol = 1e-9)
    .dat <- do.call(
      rbind,
      lapply(1:4, function(id) {
        data.frame(id = id, time = .s$time, dv = .s$y * (1 + 0.02 * id))
      })
    )
    # the control the fit solves with; nothing but the default method (liblsoda) is switched
    .ctl <- function(method) {
      suppressMessages(nlmixr(
        dde,
        .dat,
        "focei",
        foceiControl(
          maxOuterIterations = 0,
          print = 0,
          covMethod = "",
          calcTables = FALSE,
          rxControl = rxode2::rxControl(method = method)
        )
      ))$foceiControl$rxControl
    }
    .l <- .ctl("liblsoda")
    expect_equal(unname(.l$method), 0L)
    expect_true(isTRUE(.l$dense))
    .r <- .ctl("ros43")
    expect_identical(unname(.r$method), unname(rxode2::rxControl(method = "ros43")$method))
    expect_false(isTRUE(.r$dense))
  })
})
