nmTest({
  .clampMsg <- "not supported by"

  test_that("llikLow/llikHi are shared by the quadrature controls and round-trip", {
    for (.fun in c(
      "agqControl",
      "laplaceControl",
      "magqControl",
      "iagqControl",
      "mlaplaceControl",
      "ilaplaceControl"
    )) {
      .f <- get(.fun, mode = "function")
      .ctl <- .f(llikLow = -5, llikHi = 9)
      expect_equal(.llikClamp(.ctl), c(-5, 9), info = .fun)
      expect_equal(do.call(.f, .ctl), .ctl, info = .fun)
      expect_equal(eval(rxode2::rxUiDeparse(.ctl, "x"))[c("llikLow", "llikHi")], .ctl[c("llikLow", "llikHi")])
    }
    expect_equal(.llikClamp(agqControl()), c(-Inf, Inf))
    expect_error(agqControl(llikLow = 2, llikHi = 1), "must be less than")
  })

  test_that("agqLow/agqHi are deprecated names of llikLow/llikHi", {
    expect_warning(.ctl <- agqControl(agqLow = -5), "'agqLow' is deprecated, use 'llikLow'")
    expect_equal(.llikClamp(.ctl), c(-5, Inf))
    expect_warning(.ctl <- laplaceControl(agqHi = 9), "'agqHi' is deprecated, use 'llikHi'")
    expect_equal(.llikClamp(.ctl), c(-Inf, 9))
    expect_error(agqControl(agqLow = -5, llikLow = -6), "deprecated name")
    # a control saved before the rename carries the old defaults
    expect_no_warning(agqControl(agqLow = -Inf, agqHi = Inf))
    expect_equal(.llikClamp(list(agqLow = -3)), c(-3, Inf))
  })

  test_that("a method that does not apply the clamp refuses it", {
    for (.fun in c("foceiControl", "foceControl", "foControl", "mfoceiControl", "impmapControl", "npagControl")) {
      expect_error(get(.fun, mode = "function")(llikLow = -5), .clampMsg, info = .fun)
      expect_error(get(.fun, mode = "function")(llikHi = 5), .clampMsg, info = .fun)
    }
    # nAGQ does not make the sampler apply it
    expect_error(impmapControl(nAGQ = 2, llikLow = -5), .clampMsg)
    for (.fun in c("nlmControl", "nlminbControl", "nlmeControl", "vaeControl")) {
      expect_error(get(.fun, mode = "function")(llikLow = -5), "unused argument", info = .fun)
    }
    # every quadrature control keeps its bounds in another quadrature method
    for (.ctl in list(mlaplaceControl, ilaplaceControl, magqControl, iagqControl, stieltjesControl)) {
      for (.est in c("laplace", "agq", "magq")) {
        .got <- suppressMessages(getValidNlmixrControl(.ctl(llikLow = -5), .est))
        expect_equal(.llikClamp(.got), c(-5, Inf))
      }
    }
    suppressMessages(expect_error(
      getValidNlmixrControl(posthocControl(llikLow = -5, nAGQ = 3L), "agq"),
      "do not carry over"
    ))
    # a Stieltjes first stage without nodes runs unclamped
    .s1 <- function(...) .llikClamp(.stieltjesStage1Control(stieltjesControl(llikLow = -5, ...)))
    expect_equal(.s1(stage1 = "focei"), c(-Inf, Inf))
    expect_equal(.s1(stage1 = "foce"), c(-Inf, Inf))
    expect_equal(.s1(stage1 = "laplace"), c(-5, Inf))
    # these covariances run an engine without the clamp
    expect_error(agqControl(llikLow = -5, covMethod = "imp"), "covMethod=\"imp\"")
    expect_error(laplaceControl(llikLow = -5, covMethod = "sa"), "covMethod=\"sa\"")
    # another method's control may be replaced by the defaults of est
    .ctl <- agqControl(llikLow = -5)
    for (.est in c("focei", "foce", "fo", "mfocei", "nlm", "bobyqa", "nlme", "imp", "npag", "vae")) {
      suppressMessages(expect_error(getValidNlmixrControl(.ctl, .est), .clampMsg, info = .est))
    }
    for (.est in c("agq", "agqf", "laplace", "magq", "ilaplace", "posthoc")) {
      expect_equal(suppressMessages(.llikClamp(getValidNlmixrControl(.ctl, .est))), c(-5, Inf), info = .est)
    }
    expect_no_error(suppressMessages(getValidNlmixrControl(.ctl, "rxSolve")))
    # saem has its own bounds, of an observation instead of a node
    suppressMessages(expect_error(getValidNlmixrControl(.ctl, "saem"), "do not carry over"))
  })

  test_that("a clamped Laplace fit keeps finite differences, and its FOCEi row is unclamped", {
    skip_on_cran()
    .mod <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(...) {
      suppressMessages(suppressWarnings(nlmixr2(
        .mod,
        nlmixr2data::theo_sd,
        "laplace",
        laplaceControl(print = 0, maxOuterIterations = 0L, fast = TRUE, covMethod = "analytic", ...)
      )))
    }
    .free <- .fit()
    .clamped <- .fit(llikHi = -19)
    expect_gt(abs(.free$objf - .clamped$objf), 1)
    # the Laplace kernel has no clamp: its gradient was that of the free objective
    expect_gt(attr(nlmixr2ObjGrad(.free), "nAnalyticGradDirect"), 0)
    expect_error(nlmixr2ObjGrad(.clamped), "no analytic gradient")
    expect_match(.free$covMethod, "analytic")
    expect_no_match(.clamped$covMethod, "analytic")
    expect_error(setCov(.clamped, "imp"), .clampMsg)
    # the FOCEi objective is evaluated without nodes, so without the clamp
    suppressMessages(suppressWarnings({
      setOfv(.free, "focei")
      setOfv(.clamped, "focei")
    }))
    expect_equal(.clamped$objf, .free$objf, tolerance = 1e-4)
  })

  test_that("saemControl() shares the names, with its own default upper bound", {
    expect_equal(.llikClamp(saemControl()), c(-Inf, 700))
    .ctl <- saemControl(llikLow = -20, llikHi = 5)
    expect_equal(do.call(saemControl, .ctl)[c("llikLow", "llikHi")], list(llikLow = -20, llikHi = 5))
    expect_equal(eval(rxode2::rxUiDeparse(.ctl, "x"))[c("llikLow", "llikHi")], list(llikLow = -20, llikHi = 5))
    expect_error(saemControl(llikLow = 2, llikHi = 1), "must be less than")
    expect_error(saemControl(llikLow = -20, covMethod = "imp"), .clampMsg)
    expect_error(saemControl(llikLow = -20, covMethod = "analytic"), .clampMsg)
    # the default bound is not a request; a bound of the user's own is
    expect_no_error(suppressMessages(getValidNlmixrControl(saemControl(), "focei")))
    expect_no_error(suppressMessages(getValidNlmixrControl(list(llikHi = 700), "saem")))
    suppressMessages(expect_error(getValidNlmixrControl(.ctl, "focei"), .clampMsg))
  })

  .saemMod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.cl ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      cp <- linCmt()
      ll(cp) ~ -0.5 * log(2 * pi) - log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
    })
  }

  .saemFit <- function(..., mod = .saemMod) {
    suppressMessages(suppressWarnings(nlmixr2(
      mod,
      nlmixr2data::theo_sd,
      "saem",
      saemControl(nBurn = 6, nEm = 4, print = 0, calcTables = FALSE, covMethod = "", seed = 1042, ...)
    )))
  }

  test_that("saem refuses the clamp without a log-likelihood endpoint", {
    skip_on_cran()
    .norm <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd)
      })
    }
    expect_error(.saemFit(llikLow = -20, mod = .norm), "non-normal endpoint")
    expect_error(.saemFit(llikHi = 5, mod = .norm), "non-normal endpoint")
  })

  test_that("saem bounds the ll() rows in the sampler and the theta steps", {
    skip_on_cran()
    skip_if_not(rxode2hasLlik(), "rxode2 build has no llik support")
    .free <- .saemFit()
    # bounds no row reaches run the bounded code and change nothing
    expect_equal(fixef(.saemFit(llikLow = -1e8, llikHi = 1e8)), fixef(.free))
    .clamped <- .saemFit(llikLow = -1.5)
    expect_gt(max(abs(fixef(.clamped) - fixef(.free))), 1e-3)
    # these evaluate the likelihood without the bounds
    for (.m in c("r,s", "analytic", "imp")) {
      expect_error(setCov(.clamped, .m), .clampMsg)
    }
    # the score of the phi0 step is that of the bounded objective
    .t <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.cl ~ 0.1
        add.sd <- 0.7
        nu <- fix(5)
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        linCmt() ~ add(add.sd) + dt(nu)
      })
    }
    .score <- function(...) {
      saemPhi0NewtonCheck_(TRUE)
      on.exit(saemPhi0NewtonCheck_(FALSE))
      .saemFit(..., mod = .t, nonMuThetaOpt = "newton")
      saemPhi0NewtonCheck_(FALSE)
    }
    .free <- .score()
    for (.args in list(list(llikLow = -1.5), list(llikHi = -0.8))) {
      .r <- do.call(.score, .args)
      expect_length(.r$grad, 2L)
      expect_equal(.r$grad, .r$fd, tolerance = 1e-4)
      expect_gt(max(abs(.r$grad - .free$grad)), 1e-3)
    }
  })
})
