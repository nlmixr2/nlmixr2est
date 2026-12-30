# $parEstScale on hand-made fit environments (no estimation)

.mixUi <- function(fix = FALSE) {
  .txt <- paste0(
    "ini({\n",
    "p2 <- ",
    if (fix) "fix(0.2)" else "0.2",
    "\n p1 <- 0.7\n",
    "tcl <- 1; eta.cl ~ 0.1; add.sd <- 0.7\n",
    "})\n",
    "model({\n",
    "cl <- exp(tcl + eta.cl) * mix(1, p1, 2, p2, 3)\n",
    "d/dt(central) <- -cl * central\n",
    "central ~ add(add.sd)\n",
    "})"
  )
  .fn <- eval(str2lang(paste0("function() {", .txt, "}")))
  suppressMessages(rxode2::rxode2(.fn))
}

.mixCovT <- function(nm) {
  .n <- length(nm)
  .m <- diag(seq(0.2, 0.5, length.out = .n), .n) + 0.05
  dimnames(.m) <- list(nm, nm)
  .m
}

test_that("a mixture's mlogit covariance is recovered from $cov", {
  .ui <- .mixUi()
  .env <- new.env()
  .env$ui <- .ui
  .env$mixProbabilities <- c(0.7, 0.2, 0.1)
  # $cov rows are in ini() order, the probabilities in component order
  .covT <- .mixCovT(c("p2", "p1", "tcl"))
  .env$cov <- .mixCovToProbScale(.covT, c("p1", "p2"), c(0.7, 0.2))
  .r <- .parEstScale(.env)
  expect_equal(.r$name, c("p1", "p2"))
  expect_equal(.r$type, c("mix", "mix"))
  expect_equal(.r$scale, c("mlogit", "mlogit"))
  expect_equal(rxode2::mexpit(.r$est), c(0.7, 0.2))
  expect_equal(.r$se, unname(sqrt(diag(.covT)[c("p1", "p2")])))

  # saem estimates the probabilities themselves
  .env$mixProbNatural <- TRUE
  .r <- .parEstScale(.env)
  expect_equal(.r$scale, c("prob", "prob"))
  expect_equal(.r$est, c(0.7, 0.2))
  expect_equal(.r$se, unname(sqrt(diag(.env$cov)[c("p1", "p2")])))
})

test_that("a fixed proportion gets no row and is held fixed in the others", {
  .env <- new.env()
  .env$ui <- .mixUi(fix = TRUE)
  .env$mixProbabilities <- c(0.7, 0.2, 0.1)
  .covT <- .mixCovT(c("p1", "tcl"))
  .env$cov <- .mixCovToProbScale(.covT, c("p1", "p2"), c(0.7, 0.2))
  .r <- .parEstScale(.env)
  expect_equal(.r$name, "p1")
  expect_equal(.r$est, log(0.7 / 0.1))
  expect_equal(.r$se, sqrt(.covT["p1", "p1"]))
})

test_that("without a covariance the estimate stays and the SE is NA", {
  .env <- new.env()
  .env$ui <- .mixUi()
  .env$mixProbabilities <- c(0.7, 0.2, 0.1)
  .r <- .parEstScale(.env)
  expect_equal(.r$est, log(c(0.7, 0.2) / 0.1))
  expect_true(all(is.na(.r$se)))
})

test_that("each iovXform names its scale; a negative magnitude is positive", {
  .user <- function() {
    ini({
      tcl <- 1
      eta.cl ~ 0.1
      iov.cl ~ 0.09 | occ
      add.sd <- 0.7
    })
    model({
      cl <- exp(tcl + eta.cl + iov.cl)
      d/dt(central) <- -cl * central
      central ~ add(add.sd)
    })
  }
  .user <- suppressMessages(rxode2::rxode2(.user))
  .old <- as.list(.uiIovEnv, all.names = TRUE)
  on.exit(.uiIovEnvRestore(.old))
  .want <- c(sd = 0.3, var = 0.09, logsd = log(0.3), logvar = log(0.09))
  for (.x in names(.want)) {
    .ctl <- foceiControl(iovXform = .x)
    .rw <- .uiApplyIov(.user, "focei", data.frame(occ = 1:2), .ctl)$ui
    .env <- new.env()
    .env$ui <- .user
    .sign <- if (.x %in% c("sd", "var")) -1 else 1
    .env$iovTables <- list(ui = .rw, fixef = c(iov.cl = .sign * .want[[.x]]))
    .env$cov <- matrix(0.04, 1, 1, dimnames = list("iov.cl", "iov.cl"))
    .r <- .parEstScale(.env)
    expect_equal(.r$name, "iov.cl")
    expect_equal(.r$type, "iov")
    expect_equal(.r$scale, .x)
    expect_equal(.r$est, .want[[.x]])
    expect_equal(.r$se, 0.2)
  }
  # an older fit did not keep the estimated model: say so, do not guess "var"
  .env$iovTables <- NULL
  .r <- .parEstScale(.env)
  expect_equal(.r$name, "iov.cl")
  expect_true(is.na(.r$scale) && is.na(.r$est) && is.na(.r$se))
  dimnames(.env$cov) <- list("om.iov.cl", "om.iov.cl")
  .r <- .parEstScale(.env)
  expect_equal(.r$scale, "var")
  expect_equal(.r$est, 0.09)
  expect_equal(.r$se, 0.2)
  expect_null(.parEstScale(new.env()))
  # a fixed occasion variance is not estimated
  .fix <- suppressMessages(rxode2::ini(.user, iov.cl ~ fix(0.09)))
  .env <- new.env()
  .env$ui <- .fix
  expect_null(.parEstScale(.env))
})
