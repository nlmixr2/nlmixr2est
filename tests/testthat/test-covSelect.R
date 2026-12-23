# every warning an expression gives, in order, and its value
.covSelectWarnings <- function(expr) {
  .acc <- new.env(parent = emptyenv())
  .acc$w <- character(0)
  .v <- withCallingHandlers(
    expr,
    warning = function(w) {
      .acc$w <- c(.acc$w, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = .v, warnings = .acc$w)
}

.covSelectEnv <- function(covR = diag(c(0.04, 0.09)), covS = diag(c(0.05, 0.1)), covRS = diag(c(0.045, 0.095))) {
  .env <- new.env(parent = emptyenv())
  .env$covR <- covR
  .env$covS <- covS
  .env$.covSinv <- covS
  .env$covRS <- covRS
  .env
}

test_that(".covSelectFocei() installs the requested covariance when its matrices are usable", {
  # "r,s": the sandwich
  .e <- .covSelectEnv()
  expect_identical(.covSelectFocei(.e, 1L, 1L, 1L, "r", "s", FALSE, FALSE, 1e-5), list(slot = 1L, label = "r,s"))
  expect_identical(.e$cov, .e$covRS)
  expect_identical(.e$covMethod, "r,s")
  # "r"
  .e <- .covSelectEnv()
  expect_identical(.covSelectFocei(.e, 2L, 1L, 0L, "r", "s", FALSE, FALSE, 1e-5), list(slot = 2L, label = "r"))
  expect_identical(.e$cov, .e$covR)
  # "s": the S inverse, with nothing to say
  .e <- .covSelectEnv()
  expect_silent(.r <- .covSelectFocei(.e, 3L, 0L, 1L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r, list(slot = 3L, label = "s"))
  expect_identical(.e$cov, .e$.covSinv)
})

test_that(".covSelectFocei() falls back between R and S and labels what it used", {
  # R not usable: S
  .e <- .covSelectEnv()
  expect_warning(
    .r <- .covSelectFocei(.e, 1L, 2L, 1L, "r", "s", FALSE, FALSE, 1e-5),
    "\"r,s\" not usable (R not PD); installed \"s\"",
    fixed = TRUE
  )
  expect_identical(.r$label, "s")
  expect_identical(.e$cov, .e$.covSinv)
  # "r" whose R is not usable: S
  .e <- .covSelectEnv()
  expect_warning(
    .r <- .covSelectFocei(.e, 2L, 3L, 1L, "r", "s", FALSE, FALSE, 1e-5),
    "\"r\" not usable (R failed); installed \"s\"",
    fixed = TRUE
  )
  expect_identical(.r$slot, 3L)
  # S not positive definite: R
  .e <- .covSelectEnv()
  expect_warning(
    .r <- .covSelectFocei(.e, 1L, 1L, 2L, "r", "s", FALSE, FALSE, 1e-5),
    "\"r,s\" not usable (S not PD); installed \"r\"",
    fixed = TRUE
  )
  expect_identical(.r, list(slot = 2L, label = "r"))
  expect_identical(.e$cov, .e$covR)
  # S not computed: R, with the console note
  .e <- .covSelectEnv()
  expect_warning(
    .r <- .covSelectFocei(.e, 1L, 1L, 3L, "r", "s", FALSE, FALSE, 1e-5),
    "\"r,s\" not usable (S failed); installed \"r\"",
    fixed = TRUE
  )
  expect_identical(.r$slot, 2L)
  # neither usable: none
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 2L, 2L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$value, list(slot = 0L, label = "failed"))
  expect_identical(.r$warnings, c("\"r,s\" not usable (R not PD; S not PD); no covariance", "covariance step failed"))
  expect_false(exists("cov", envir = .e, inherits = FALSE))
})

test_that("a failed FOCEi covariance step names the parameters its R or S lacks (#1398)", {
  .nm <- c("tka", "tcl", "tv", "add.sd")
  .e9 <- function(R0 = NULL, S0 = NULL) {
    .e <- .covSelectEnv()
    .e$thetaNames <- .nm
    # a fixed theta is not in R or S
    .e$skipCov <- c(FALSE, FALSE, TRUE, FALSE, TRUE, TRUE)
    if (!is.null(R0)) {
      .e$R.0 <- R0
    }
    if (!is.null(S0)) {
      .e$S0 <- S0
    }
    .e
  }
  .fail <- function(.e, nsub = 20L) {
    .covSelectWarnings(.covSelectFocei(.e, 1L, 2L, 2L, "r", "s", FALSE, FALSE, 1e-5, c("r", "s"), nsub))
  }
  # all zero
  .r <- .fail(.e9(matrix(0, 3, 3), matrix(0, 3, 3)))
  expect_identical(.r$value, list(slot = 0L, label = "failed"))
  expect_identical(.r$warnings[2], "covariance step failed: tka, tcl, add.sd uninformed")
  # some zero: R is named before S
  .r <- .fail(.e9(diag(c(4, 0, 1)), diag(c(4, 1, 0))))
  expect_identical(.r$warnings[2], "covariance step failed: tcl uninformed")
  expect_identical(.e9()$covTried, NULL)
  # a collinear pair
  .R <- matrix(c(1, -1, 0, -1, 1, 0, 0, 0, 2), 3)
  .R[1, 1] <- 1 - 1e-9
  .r <- .fail(.e9(.R))
  expect_match(.r$warnings[2], "^covariance step failed: (tka, tcl|tcl, tka) collinear$")
  # fewer subjects than parameters: S is singular whatever the data
  .r <- .fail(.e9(NULL, matrix(1, 3, 3)), nsub = 2L)
  expect_identical(.r$warnings[2], "covariance step failed: 2 subjects <= 3 parameters")
  # the outcomes say so too
  .e <- .e9(NULL, diag(c(4, 1, 0)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 2L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$warnings, "\"r,s\" not usable (S not PD: add.sd uninformed); installed \"r\"")
  expect_identical(.e$covTried$outcome, c("S not PD: add.sd uninformed", "used"))
  # unnamed or mis-sized matrices keep the old text
  .r <- .fail(.e9(matrix(0, 2, 2)))
  expect_identical(.r$warnings[2], "covariance step failed")
})

test_that(".covSelectFocei() checks a doubtful sandwich against R and S", {
  # a repaired R: S, the one not repaired
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r+", "s", TRUE, FALSE, 1e-5))
  expect_identical(.r$value, list(slot = 3L, label = "s"))
  expect_identical(.e$cov, .e$covS)
  expect_identical(.r$warnings, "\"r,s\" not usable (sandwich doubtful); installed \"s\"")
  # a repaired S: R, with the R repair warning only when R is in the covariance
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r", "|s|", TRUE, FALSE, 1e-5))
  expect_identical(.r$value$label, "r")
  expect_identical(.e$cov, .e$covR)
  # both repaired: the diagonal sums decide (R x 2, S x 4 against the sandwich)
  .e <- .covSelectEnv(covR = diag(c(0.04, 0.09)), covS = diag(c(0.05, 0.1)), covRS = diag(c(0.5, 0.5)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r+", "s+", TRUE, FALSE, 1e-5))
  expect_identical(.r$value$label, "r+")
  expect_identical(.e$cov, .e$covR)
  expect_identical(
    .r$warnings,
    c(
      "R matrix non-positive definite but corrected (because of cholAccept)",
      "\"r,s\" not usable (sandwich doubtful); installed \"r+\""
    )
  )
  .e <- .covSelectEnv(covR = diag(c(0.04, 0.09)), covS = diag(c(0.05, 0.1)), covRS = diag(c(0.01, 0.01)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "|r|", "s+", TRUE, FALSE, 1e-5))
  expect_identical(.r$value, list(slot = 1L, label = "|r|,s+"))
  expect_identical(.e$cov, .e$covRS)
  expect_identical(
    .r$warnings,
    c(
      "R matrix non-positive definite but corrected by R = sqrtm(R%*%R)",
      "S matrix non-positive definite but corrected (because of cholAccept)",
      "sandwich matrix corrected; compare it to $covR or $covS"
    )
  )
  expect_true(all(cli::ansi_nchar(.r$warnings, type = "width") <= .covWarnWidth))
  # an unrepaired sandwich with a variance below covSmall is checked the same way: kept
  # here, its diagonal sum being the smallest of the three
  .e <- .covSelectEnv(covRS = diag(c(1e-6, 0.095)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$value$label, "r,s")
  expect_identical(.e$cov, .e$covRS)
  # and replaced by R when the sandwich's sum is the largest and R's is below S's
  .e <- .covSelectEnv(covRS = diag(c(1e-6, 2)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$value$label, "r")
  expect_identical(.e$cov, .e$covR)
  expect_identical(.covSandwichChoice(diag(2), diag(2), diag(2), "r", "s", FALSE, 1e-5), "covRS")
})

test_that(".covSelectFocei() gives whole lines for every correction of R and S", {
  .got <- character()
  .covSite(c(".covSelectFocei", ".covTriedSummary"), {
    for (.req in 1:3) {
      for (.rState in if (.req == 3L) 0:3 else 1:3) {
        for (.sState in if (.req == 2L) 0:3 else 1:3) {
          for (.rs in c("r", "r+", "|r|")) {
            for (.ss in c("s", "s+", "|s|")) {
              for (.check in c(FALSE, TRUE)) {
                for (.zero in c(FALSE, TRUE)) {
                  .got <- c(
                    .got,
                    capture_warnings(
                      .covSelectFocei(.covSelectEnv(), .req, .rState, .sState, .rs, .ss, .check, .zero, 1e-5)
                    )
                  )
                }
              }
            }
          }
        }
      }
    }
  })
  expect_gt(length(.got), 1000L)
  expect_true(.covSiteWhole(.got))
  # the lines that name a label carry the decorated one whole
  expect_true(any(endsWith(.got, "installed \"|r|\"")))
  expect_true(any(endsWith(.got, "installed \"s+\"")))
})

test_that(".covSelectFocei() refuses a covariance of all tiny variances and reports S problems", {
  .e <- .covSelectEnv(covR = diag(c(1e-8, 1e-9)))
  .r <- .covSelectWarnings(.covSelectFocei(.e, 2L, 1L, 0L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$value$slot, 0L)
  expect_identical(.r$warnings, c("\"r\" not usable (all variances < 1e-7); no covariance", "covariance step failed"))
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r", "s", FALSE, TRUE, 1e-5))
  expect_identical(.r$value$label, "r,s")
  expect_identical(.r$warnings, "S matrix had problems solving for some subject and parameters")
})

test_that(".covFallbackCheck() takes a named list of methods and their fallbacks", {
  expect_identical(.covFallbackCheck(NULL), list())
  expect_identical(.covFallbackCheck(list()), list())
  expect_identical(.covFallbackCheck(list("r,s" = "s", r = NULL)), list("r,s" = "s", r = character(0)))
  expect_error(.covFallbackCheck(c("r", "s")), "must be a named list")
  expect_error(.covFallbackCheck(list("r", "s")), "must be a named list")
  expect_error(.covFallbackCheck(list(r = "s", r = "r,s")), "uniquely named")
  expect_error(.covFallbackCheck(list(sa = "r")), "names a method without fallbacks: \"sa\"")
  expect_error(.covFallbackCheck(list("r,s" = c("s", "s"))), "must be distinct method names")
  expect_error(.covFallbackCheck(list("r,s" = NA_character_)), "must be distinct method names")
  expect_error(.covFallbackCheck(list("r,s" = "r,s")), "cannot fall back to \"r,s\"")
  expect_error(.covFallbackCheck(list(r = "analytic")), "cannot fall back to \"analytic\"")
  # the default reproduces the established fallbacks
  expect_identical(
    foceiControl()$covFallback,
    list("r,s" = c("r", "s"), r = "s", s = character(0), analytic = c("r,s", "r", "s"))
  )
  expect_identical(foceiControl(covFallback = list(r = "s"))$covFallback, list(r = "s"))
})

test_that(".covSelectFocei() falls back only to the listed methods and records what it tried", {
  # R not usable and "s" not listed: none
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 2L, 0L, "r", "s", FALSE, FALSE, 1e-5, fallback = "r"))
  expect_identical(.r$value$slot, 0L)
  expect_identical(.e$covTried, data.frame(method = "r,s", outcome = "R not PD"))
  # S not usable and "r" not listed: none
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 2L, "r", "s", FALSE, FALSE, 1e-5, fallback = "s"))
  expect_identical(.r$value$slot, 0L)
  expect_identical(.r$warnings, c("\"r,s\" not usable (S not PD); no covariance", "covariance step failed"))
  # the sandwich check may not pick an unlisted method: the sandwich stays
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r+", "s", TRUE, FALSE, 1e-5, fallback = "r"))
  expect_identical(.r$value$label, "r+,s")
  expect_identical(.e$cov, .e$covRS)
  # a fallback that is used, and the request it replaced
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 2L, 1L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(
    .e$covTried,
    data.frame(method = c("r,s", "s"), outcome = c("R not PD", "used"))
  )
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r+", "s", TRUE, FALSE, 1e-5))
  expect_identical(
    .e$covTried,
    data.frame(method = c("r,s", "s"), outcome = c("sandwich doubtful", "used"))
  )
})

test_that("a declined analytic covariance falls back as covFallback$analytic lists", {
  skip_on_cran()
  # linCmt() is outside the analytic covariance's scope
  .lin <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  .fit <- function(fb) {
    .ctl <- foceiControl(print = 0, calcTables = FALSE, covMethod = "analytic", covFull = FALSE, covFallback = fb)
    suppressMessages(suppressWarnings(.nlmixr(.lin, theo_sd, "focei", .ctl)))
  }
  .s <- .fit(list(analytic = "s"))
  expect_identical(.s$covMethod, "s")
  expect_identical(.s$env$covTried$method[nrow(.s$env$covTried)], "s")
  .none <- .fit(list())
  expect_identical(.none$covMethod, "failed")
  expect_true("\"analytic\" not usable (a linCmt() model); no fallback" %in% .none$runInfo)
})

test_that("covFallback round-trips through rxUiDeparse()", {
  .ctl <- foceiControl(covFallback = list("r,s" = "s"))
  .d <- rxode2::rxUiDeparse(.ctl, "ctl")
  expect_match(deparse1(.d), "covFallback", fixed = TRUE)
  expect_identical(eval(.d[[3]])$covFallback, list("r,s" = "s"))
  expect_false(grepl("covFallback", deparse1(rxode2::rxUiDeparse(foceiControl(), "ctl")), fixed = TRUE))
})

test_that("a control without covFallback gets its control function's default", {
  expect_identical(.covFallbackOf(list()), foceiControl()$covFallback)
  expect_identical(.covFallbackOf(list(), "saemControl"), saemControl()$covFallback)
  # an empty list given by the user is no fallback, not the default
  expect_identical(.covFallbackOf(list(covFallback = list())), list())
  expect_identical(.covFallbackOf(list(covFallback = list(r = "s"))), list(r = "s"))
  expect_identical(
    saemControl()$covFallback,
    list(sa = c("linFim", "Ha"), fim = c("linFim", "Ha"), analytic = c("linFim", "Ha"), linFim = "Ha")
  )
  expect_error(saemControl(covFallback = list(sa = "r")), "cannot fall back to \"r\"")
})

test_that("after the fit, a failed covariance falls back to the listed sa/imp in order", {
  .fit <- list(env = new.env(parent = emptyenv()))
  .fit$env$foceiControl <- foceiControl(covMethod = "r,s", covFallback = list("r,s" = c("r", "s", "imp", "sa")))
  .fit$env$covMethod <- "failed"
  .fit$env$covTried <- data.frame(method = "r,s", outcome = "R not PD")
  .calls <- new.env(parent = emptyenv())
  .calls$m <- character(0)
  local_mocked_bindings(
    .covRecompute = function(fit, method, control = NULL) {
      .calls$m <- c(.calls$m, method)
      list(covMethod = method)
    },
    .covInstallResult = function(env, r, warn = FALSE, what = r$covMethod) {
      if (identical(what, "imp")) {
        return(FALSE)
      }
      env$covMethod <- what
      TRUE
    }
  )
  expect_true(.covFallbackAfterFit(.fit))
  expect_identical(.calls$m, c("imp", "sa"))
  expect_identical(.fit$env$covMethod, "sa")
  expect_identical(
    .fit$env$covTried,
    data.frame(
      method = c("r,s", "imp", "sa"),
      outcome = c("R not PD", "could not be computed", "used")
    )
  )
  # a fit whose own step gave a covariance, or no fallback after the fit: nothing
  .calls$m <- character(0)
  .fit$env$cov <- diag(2)
  expect_false(.covFallbackAfterFit(.fit))
  .fit2 <- list(env = new.env(parent = emptyenv()))
  .fit2$env$foceiControl <- foceiControl(covMethod = "r,s")
  .fit2$env$covMethod <- "failed"
  expect_false(.covFallbackAfterFit(.fit2))
  expect_identical(.calls$m, character(0))
  expect_error(foceiControl(covFallback = list(r = "vi")), "cannot fall back to \"vi\"")
  expect_identical(foceiControl(covFallback = list(r = c("s", "sa")))$covFallback, list(r = c("s", "sa")))
})

test_that("a fallback to sa/imp runs with the control's covSa*/covImp* options", {
  .fit <- list(env = new.env(parent = emptyenv()))
  .fit$env$foceiControl <- foceiControl(
    covMethod = "r,s",
    covFallback = list("r,s" = c("imp", "sa")),
    covImpIsample = 500L,
    covImpSeed = 7L,
    covSaNCov = 50L,
    covSaWarmStart = FALSE
  )
  .fit$env$covMethod <- "failed"
  .calls <- new.env(parent = emptyenv())
  .calls$ctl <- list()
  local_mocked_bindings(
    .covRecompute = function(fit, method, control = NULL) {
      .calls$ctl[[method]] <- control
      list(covMethod = method, control = control)
    },
    .covInstallResult = function(env, r, warn = FALSE, what = r$covMethod) {
      # imp gives no covariance, so sa is tried next
      if (identical(what, "imp")) {
        return(FALSE)
      }
      .calls$installed <- r
      env$covMethod <- what
      TRUE
    }
  )
  expect_true(.covFallbackAfterFit(.fit))
  expect_identical(.calls$ctl$imp, impCovControl(isample = 500L, impSeed = 7L))
  expect_identical(.calls$ctl$sa, saControl(nSaCov = 50L, warmStart = FALSE))
  # the recompute's own result is the one installed, with its options recorded
  expect_identical(.calls$installed, list(covMethod = "sa", control = .calls$ctl$sa))
  expect_identical(.fit$env$covOptions$sa, unclass(saControl(nSaCov = 50L, warmStart = FALSE)))
  expect_null(.fit$env$covOptions$imp)
  # none set: the defaults
  .fit$env$foceiControl <- foceiControl(covMethod = "r,s", covFallback = list("r,s" = c("imp", "sa")))
  .fit$env$covMethod <- "failed"
  .calls$ctl <- list()
  expect_true(.covFallbackAfterFit(.fit))
  expect_identical(.calls$ctl, list(imp = impCovControl(), sa = saControl()))
  # an install that is not the method asked for records no options for it
  .fit$env$covOptions <- NULL
  .fit$env$covMethod <- "failed"
  local_mocked_bindings(
    .covInstallResult = function(env, r, warn = FALSE, what = r$covMethod) {
      env$covMethod <- "linFim"
      TRUE
    }
  )
  expect_true(.covFallbackAfterFit(.fit))
  expect_null(.fit$env$covOptions)
  # a control saved before the options existed also gets the defaults
  expect_identical(.covRecomputeControlFrom(list(), "sa"), saControl())
  expect_identical(.covRecomputeControlFrom(list(), "imp"), impCovControl())
})

test_that("covSa*/covImp* options are checked, default as their controls do, and deparse", {
  .ctl <- foceiControl()
  for (.m in names(.covRecomputeOpt)) {
    .o <- .covRecomputeOpt[[.m]]
    .def <- unclass(do.call(.covRecomputeFun[[.m]], list()))
    for (.n in names(.o)) {
      expect_identical(.ctl[[.n]], .def[[.o[[.n]]]], info = .n)
    }
  }
  expect_identical(foceiControl(covImpIsample = 500)$covImpIsample, 500L)
  # every option, set away from its default, reaches its covariance control
  .all <- foceiControl(
    covSaNBurn = 10L,
    covSaNEm = 20L,
    covSaNCov = 30L,
    covSaSeed = 40L,
    covSaWarmStart = FALSE,
    covSaAutoStop = FALSE,
    covImpNIter = 3L,
    covImpIsample = 500L,
    covImpSeed = 7L,
    covImpCrossLegs = 4L
  )
  expect_identical(
    .covRecomputeControlOf(list(control = .all), "sa"),
    saControl(nBurn = 10L, nEm = 20L, nSaCov = 30L, seed = 40L, warmStart = FALSE, saCovAutoStop = FALSE)
  )
  expect_identical(
    .covRecomputeControlOf(list(control = .all), "imp"),
    impCovControl(nIter = 3L, isample = 500L, impSeed = 7L, covCrossLegs = 4L)
  )
  expect_error(foceiControl(covImpIsample = 0), "covImpIsample")
  expect_error(foceiControl(covImpCrossLegs = 3), "covImpCrossLegs")
  expect_error(foceiControl(covSaWarmStart = "a"), "covSaWarmStart")
  expect_error(foceiControl(covSaNCov = 0), "covSaNCov")
  .ctl <- foceiControl(covImpIsample = 500L, covSaNCov = 50L)
  .d <- deparse1(rxode2::rxUiDeparse(.ctl, "ctl"))
  expect_match(.d, "covImpIsample", fixed = TRUE)
  expect_match(.d, "covSaNCov", fixed = TRUE)
  .back <- eval(rxode2::rxUiDeparse(.ctl, "ctl")[[3]])
  for (.n in .covRecomputeArgNames()) {
    expect_identical(.back[[.n]], .ctl[[.n]], info = .n)
  }
  expect_false(grepl("covImp|covSa", deparse1(rxode2::rxUiDeparse(foceiControl(), "ctl"))))
})

test_that("every estimation control takes the same covSa*/covImp* options", {
  # saem's own "sa" covariance is its covariance phase, so it takes only imp's
  .ctls <- list(
    foceiControl = c("sa", "imp"),
    saemControl = "imp",
    nlmeControl = c("sa", "imp"),
    vaeControl = c("sa", "imp")
  )
  .set <- list(sa = list(covSaNCov = 50L, covSaWarmStart = FALSE), imp = list(covImpIsample = 500L, covImpSeed = 7L))
  .want <- list(sa = saControl(nSaCov = 50L, warmStart = FALSE), imp = impCovControl(isample = 500L, impSeed = 7L))
  for (.f in names(.ctls)) {
    .fun <- get(.f)
    .m <- .ctls[[.f]]
    expect_identical(
      intersect(names(formals(.fun)), .covRecomputeArgNames()),
      .covRecomputeArgNames(.m),
      info = .f
    )
    .def <- .fun()
    for (.mm in .m) {
      # defaults are the covariance control's own
      expect_identical(
        .covRecomputeControlOf(list(control = .def), .mm),
        do.call(.covRecomputeFun[[.mm]], list()),
        info = .f
      )
    }
    .ctl <- do.call(.fun, unlist(unname(.set[.m]), recursive = FALSE))
    for (.mm in .m) {
      expect_identical(.covRecomputeControlOf(list(control = .ctl), .mm), .want[[.mm]], info = paste(.f, .mm))
    }
    # checked by the one helper, naming the option
    expect_error(.fun(covImpIsample = 0), "covImpIsample", info = .f)
    # and deparsed
    .back <- eval(rxode2::rxUiDeparse(.ctl, "ctl")[[3]])
    for (.n in .covRecomputeArgNames(.m)) {
      expect_identical(.back[[.n]], .ctl[[.n]], info = paste(.f, .n))
    }
  }
})

test_that("a theta-only \"r,s\" fit keeps its \"r\" and \"s\" covariances to switch to", {
  skip_on_cran()
  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .f <- .nlmixr(.m, theo_sd, "focei", foceiControl(print = 0, calcTables = FALSE, covMethod = "r,s", covFull = FALSE))
  expect_identical(.f$covMethod, "r,s")
  expect_setequal(names(.f$env$covList), c("r", "s"))
  expect_identical(.f$env$covList$r, .f$env$covR)
  expect_identical(.f$env$covList$s, .f$env$covS)
  # swapping needs no refit
  local_mocked_bindings(.setCovRefit = function(...) stop("refit"))
  suppressMessages(setCov(.f, "s"))
  expect_identical(.f$covMethod, "s")
  expect_identical(.f$cov, .f$env$covList[["s"]] %||% .f$env$covS)
  suppressMessages(setCov(.f, "r,s"))
  expect_identical(.f$covMethod, "r,s")
})

test_that(".covNotUsableMsg() takes one string for each part", {
  expect_error(.covNotUsableMsg("analytic", NULL, "no fallback"), "Assertion on 'why' failed", fixed = TRUE)
  expect_error(.covNotUsableMsg("analytic", c("a", "b"), "no fallback"), "Assertion on 'why' failed", fixed = TRUE)
  expect_error(.covNotUsableMsg("analytic", NA_character_, "no fallback"), "Assertion on 'why' failed", fixed = TRUE)
  expect_error(.covNotUsableMsg(NULL, "a reason", "no fallback"), "Assertion on 'request' failed", fixed = TRUE)
  expect_error(.covNotUsableMsg("analytic", "a reason", NULL), "Assertion on 'tail' failed", fixed = TRUE)
})

test_that(".covNotUsableMsg() keeps the warning under 75 characters", {
  expect_identical(
    .covNotUsableMsg("r,s", "R not PD", "installed \"s\""),
    "\"r,s\" not usable (R not PD); installed \"s\""
  )
  .w <- .covNotUsableMsg("analytic", strrep("x", 80), "installed \"r,s (full)\"")
  expect_identical(nchar(.w), 74L)
  expect_match(.w, "^\"analytic\" not usable \\(x+\\.\\.\\.\\); installed \"r,s \\(full\\)\"$")
  # a request and tail too long to leave the reason ten characters clip the line
  .w <- .covNotUsableMsg(strrep("m", 40), strrep("x", 80), strrep("t", 40))
  expect_identical(nchar(.w), 74L)
  expect_identical(
    .w,
    paste0("\"", strrep("m", 40), "\" not usable (", strrep("x", 7), "...); ", strrep("t", 3), "...")
  )
})

test_that("a declined analytic covariance heads covTried in full and is named in the warning", {
  .e <- .covSelectEnv()
  .full <- "an observed information that would not invert (Lapack routine dgesv: system is exactly singular: U[3,3] = 0)"
  .short <- "an observed information that would not invert"
  .e$.analyticReason <- .full
  .e$.analyticReasonShort <- .short
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 1L, 1L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.r$value, list(slot = 1L, label = "r,s"))
  expect_identical(.e$covTried, data.frame(method = c("analytic", "r,s"), outcome = c(.full, "used")))
  expect_identical(.r$warnings, "\"analytic\" not usable (an observed information that w...); installed \"r,s\"")
  expect_lt(nchar(.r$warnings), 75L)
  # with no covariance at all, the analytic step and the matrices' states share the line
  .e <- .covSelectEnv()
  .e$.analyticReason <- .full
  .e$.analyticReasonShort <- .short
  .r <- .covSelectWarnings(.covSelectFocei(.e, 1L, 2L, 2L, "r", "s", FALSE, FALSE, 1e-5))
  expect_identical(.e$covTried$outcome, c(.full, "R not PD", "S not PD"))
  # the finite-difference fallback's R is named for itself, not for the analytic step
  expect_identical(.e$covTried$method, c("analytic", "r,s", "s"))
  expect_identical(
    .r$warnings,
    c("\"analytic\" not usable (an observed information that wou...); no covariance", "covariance step failed")
  )
  expect_true(all(nchar(.r$warnings) < 75L))
})

test_that(".covSelectFocei() names an analytic R that is not usable \"analytic\", and says why", {
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(
    .covSelectFocei(.e, 2L, 2L, 1L, "r", "|s|", FALSE, FALSE, 1e-5, fallback = c("r,s", "r", "s"), analyticR = TRUE)
  )
  expect_identical(.r$value$label, "|s|")
  expect_identical(.e$covTried, data.frame(method = c("analytic", "s"), outcome = c("R not PD", "used")))
  expect_identical(.r$warnings, "\"analytic\" not usable (R not PD); installed \"|s|\"")
  # an analytic R in a sandwich request
  .e <- .covSelectEnv()
  .r <- .covSelectWarnings(
    .covSelectFocei(.e, 1L, 2L, 1L, "r", "s", FALSE, FALSE, 1e-5, fallback = c("r,s", "r", "s"), analyticR = TRUE)
  )
  expect_identical(.e$covTried$method, c("analytic", "s"))
  expect_identical(.r$warnings, "\"analytic\" not usable (R not PD); installed \"s\"")
  # a usable analytic R is "r", like any R, used or left with no variance
  .e <- .covSelectEnv()
  .covSelectFocei(.e, 2L, 1L, 0L, "r", "s", FALSE, FALSE, 1e-5, analyticR = TRUE)
  expect_identical(.e$covTried, data.frame(method = "r", outcome = "used"))
  .e <- .covSelectEnv(covR = diag(c(1e-8, 1e-9)))
  .r <- .covSelectWarnings(
    .covSelectFocei(.e, 1L, 1L, 2L, "r", "s", FALSE, FALSE, 1e-5, fallback = c("r", "s"), analyticR = TRUE)
  )
  expect_identical(.e$covTried$method, c("r,s", "r"))
  expect_identical(.r$warnings[1L], "\"r,s\" not usable (S not PD; all variances < 1e-7); no covariance")
  # a finite-difference R keeps its name, also under covType = "analytic"
  .e <- .covSelectEnv()
  .e$control <- list(covType = "analytic")
  .r <- .covSelectWarnings(
    .covSelectFocei(.e, 2L, 2L, 1L, "r", "s", FALSE, FALSE, 1e-5, fallback = c("r,s", "r", "s"))
  )
  expect_identical(.e$covTried$method, c("r", "s"))
  expect_identical(.r$warnings, "\"r\" not usable (R not PD); installed \"s\"")
  # an analytic step that declined to an "r" fallback whose R fails: that R is the fallback's
  .e <- .covSelectEnv()
  .e$.analyticReason <- .e$.analyticReasonShort <- "an observed information that would not invert"
  .r <- .covSelectWarnings(.covSelectFocei(.e, 2L, 3L, 1L, "r", "s", FALSE, FALSE, 1e-5, fallback = "s"))
  expect_identical(.e$covTried$method, c("analytic", "r", "s"))
  expect_identical(.e$covTried$outcome[2L], "R failed")
  expect_true(all(nchar(.r$warnings) < 75L))
})
