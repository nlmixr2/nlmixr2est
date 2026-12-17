test_that("collapsed and bound-pinned omegas are named", {
  .ini <- c(eta.cl = 0.1, eta.v = 300, eta.ka = 0.5)
  .final <- c(eta.cl = 0.08, eta.v = 0.0055, eta.ka = 0.005)
  expect_identical(
    .omegaCollapsed(.ini, .final, 1e-3),
    list(collapsed = "eta.v", bound = character(0), upper = character(0))
  )
  expect_identical(
    .omegaCollapsed(.ini, .final, 1e-3, 100),
    list(collapsed = "eta.v", bound = "eta.ka", upper = character(0))
  )
  # a legitimately small omega near its start is left alone
  expect_identical(
    .omegaCollapsed(c(eta.cl = 0.01), c(eta.cl = 0.008), 1e-3, 100),
    list(collapsed = character(0), bound = character(0), upper = character(0))
  )
  expect_identical(
    .omegaCollapsed(.ini, .final, NA_real_, 100),
    list(collapsed = character(0), bound = character(0), upper = character(0))
  )
  # etas missing from either side are ignored
  expect_identical(
    .omegaCollapsed(c(eta.q = 1), c(eta.cl = 1e-9), 1e-3, 100)$collapsed,
    character(0)
  )
})

test_that("only free, positive diagonal omegas have an initial value", {
  .iniDf <- data.frame(
    name = c("tcl", "eta.cl", "eta.v", "(eta.cl,eta.v)", "eta.ka", "eta.q"),
    neta1 = c(NA, 1, 2, 2, 3, 4),
    neta2 = c(NA, 1, 2, 1, 3, 4),
    est = c(1, 0.1, 0.2, 0.01, 0.3, 0),
    fix = c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE)
  )
  expect_identical(.omegaCollapseIni(.iniDf), c(eta.cl = 0.1, eta.v = 0.2))
  expect_identical(.omegaCollapseIni(NULL), setNames(numeric(0), character(0)))
})

test_that("the threshold and bound are read from the fit's control", {
  expect_identical(.omegaCollapseWarnLimit(list(control = list())), 1e-3)
  expect_identical(.omegaCollapseWarnLimit(list(control = list(omegaCollapseWarn = 0.01))), 0.01)
  expect_true(is.na(.omegaCollapseWarnLimit(list(control = list(omegaCollapseWarn = NA)))))
  expect_true(is.na(.omegaCollapseWarnLimit(list(control = list(omegaCollapseWarn = 0)))))
  expect_identical(.omegaCollapseBoundLower(list(control = list(diagOmegaBoundLower = 100))), 100)
  expect_true(is.na(.omegaCollapseBoundLower(list(control = list(diagOmegaBoundLower = 1)))))
  expect_true(is.na(.omegaCollapseBoundLower(list(control = list()))))
  expect_identical(foceiControl()$omegaCollapseWarn, 1e-3)
  expect_true(is.na(foceiControl(omegaCollapseWarn = NA)$omegaCollapseWarn))
  expect_error(foceiControl(omegaCollapseWarn = -1))
  expect_error(foceiControl(omegaCollapseWarn = 2))
})

test_that("the warning names the offending etas on one runInfo line", {
  .env <- new.env(parent = emptyenv())
  .env$ui <- list(
    iniDf = data.frame(
      name = c("eta.cl", "eta.v"),
      neta1 = c(1, 2),
      neta2 = c(1, 2),
      est = c(300, 300),
      fix = c(FALSE, FALSE)
    )
  )
  .fit <- list(
    control = list(omegaCollapseWarn = 1e-3, diagOmegaBoundLower = 100),
    omega = matrix(c(0.005, 0, 0, 3), 2, 2, dimnames = list(c("eta.cl", "eta.v"), c("eta.cl", "eta.v")))
  )
  expect_warning(
    expect_warning(.omegaCollapseWarn(.fit, .env), "omega collapsed \\(<0.001 x initial\\): eta.cl"),
    "omega at lower bound \\(initial/100\\): eta.v"
  )
  .fit$control$omegaCollapseWarn <- NA
  expect_no_warning(.omegaCollapseWarn(.fit, .env))
  .msg <- .omegaCollapseWarnMsg(paste0("eta.parameter.", 1:20), 1e-3)
  expect_lt(nchar(.msg), 75L)
  expect_match(.msg, "\\+[0-9]+ more$")
})

test_that("a random-slope omega that collapses is reported in runInfo (#1394)", {
  skip_on_cran()
  set.seed(1394)
  .d <- do.call(
    rbind,
    lapply(seq_len(30), function(i) {
      .b0 <- 250 + rnorm(1, 0, sqrt(600))
      .b1 <- 10 + rnorm(1, 0, sqrt(35))
      data.frame(ID = i, TIME = 0:9, DV = .b0 + .b1 * (0:9) + rnorm(10, 0, 25))
    })
  )
  .mod <- function() {
    ini({
      tint <- 200
      tsl <- 5
      eta.int ~ 400
      eta.sl ~ 300
      add.sd <- 100
    })
    model({
      b0 <- tint + eta.int
      b1 <- tsl + eta.sl
      y <- b0 + b1 * time
      y ~ add(add.sd)
    })
  }
  .ctl <- function(...) foceiControl(print = 0, covMethod = "", calcTables = FALSE, ...)
  # the default optimizer finds the interior maximum (slope variance 33.5, -2LL 2318.07); nlminb
  # without the default omega bound stops at a collapsed point (both variances, -2LL 2577)
  .fit <- suppressMessages(nlmixr2(.mod, .d, "focei", .ctl(diagOmegaBoundLower = 1e8, outerOpt = "nlminb")))
  expect_lt(.fit$omega["eta.sl", "eta.sl"], 0.3)
  expect_true(any(grepl("omega collapsed (<0.001 x initial): eta.int, eta.sl", .fit$runInfo, fixed = TRUE)))
  # with the default bound, a far too large start stops on the bound
  .modBig <- .mod |> ini(eta.sl ~ 30000)
  .fit <- suppressMessages(nlmixr2(.modBig, .d, "focei", .ctl()))
  expect_equal(.fit$omega["eta.sl", "eta.sl"], 300, tolerance = 0.01)
  expect_true(any(grepl("omega at lower bound (initial/100): eta.sl", .fit$runInfo, fixed = TRUE)))
  # an interior estimate does not warn
  .fit <- suppressMessages(nlmixr2(.mod, .d, "focei", .ctl()))
  expect_gt(.fit$omega["eta.sl", "eta.sl"], 10)
  expect_false(any(grepl("^omega (collapsed|at lower bound)", .fit$runInfo)))
})

test_that("a block omega is checked on the parameters FOCEi bounds", {
  .nm <- c("eta.a", "eta.b")
  .om0 <- matrix(c(1, 0.5, 0.5, 1), 2, 2, dimnames = list(.nm, .nm))
  # eta.a's bounded (inverse-Cholesky) parameter on the bound, while its
  # marginal variance stays well above 1/100 of the start
  .r <- chol(solve(.om0))
  .r[1, ] <- .r[1, ] * 10
  .om <- solve(crossprod(.r))
  dimnames(.om) <- list(.nm, .nm)
  expect_gt(.om["eta.a", "eta.a"], 0.2)
  expect_identical(.omegaCollapseAtBound(.om0, .om, 100)$at, "eta.a")
  expect_identical(
    .omegaCollapsed(diag(.om0), diag(.om), 1e-3, 100, .om0, .om),
    list(collapsed = character(0), bound = "eta.a", upper = character(0))
  )
  expect_identical(.omegaCollapsed(diag(.om0), diag(.om), 1e-3, 100)$bound, character(0))
  # an unrelated eta on a very different scale does not change the result
  .nm3 <- c(.nm, "eta.c")
  .big0 <- rbind(cbind(.om0, 0), c(0, 0, 1e-18))
  .big <- rbind(cbind(.om, 0), c(0, 0, 1e-18))
  dimnames(.big0) <- dimnames(.big) <- list(.nm3, .nm3)
  expect_identical(.omegaCollapseAtBound(.big0, .big, 100)$at, "eta.a")
  # for a diagonal omega the bounded parameter and the variance ratio agree
  .d0 <- diag(c(eta.a = 300, eta.b = 2))
  dimnames(.d0) <- list(.nm, .nm)
  .d1 <- diag(c(3, 1.9))
  dimnames(.d1) <- list(.nm, .nm)
  expect_identical(.omegaCollapseAtBound(.d0, .d1, 100)$at, "eta.a")
  expect_identical(
    .omegaCollapsed(diag(.d0), diag(.d1), 1e-3, 100)$bound,
    .omegaCollapsed(diag(.d0), diag(.d1), 1e-3, 100, .d0, .d1)$bound
  )
  # when the matrices cannot be compared, only etas outside a block use the
  # variance ratio
  .nm3 <- c(.nm, "eta.c")
  .blk0 <- rbind(cbind(.om0, 0), c(0, 0, 300))
  dimnames(.blk0) <- list(.nm3, .nm3)
  expect_identical(
    .omegaCollapsed(
      c(eta.a = 1, eta.b = 1, eta.c = 300),
      c(eta.a = 0.01, eta.b = 1, eta.c = 3),
      1e-3,
      100,
      .blk0,
      NULL
    )$bound,
    "eta.c"
  )
  expect_identical(.omegaCollapseUnblocked(.blk0), "eta.c")
  # mismatched or singular matrices fall back to the ratio rule
  expect_null(.omegaCollapseAtBound(.d0, .d1[2:1, 2:1], 100))
  expect_identical(
    .omegaCollapseAtBound(.d0, matrix(0, 2, 2, dimnames = list(.nm, .nm)), 100),
    list(at = character(0), unknown = .nm)
  )
  # a block that cannot be checked leaves an independent pinned block alone
  .nm4 <- c("eta.a", "eta.b", "eta.c", "eta.d")
  .sing <- matrix(1, 2, 2)
  .four0 <- rbind(cbind(.om0, matrix(0, 2, 2)), cbind(matrix(0, 2, 2), .sing))
  .four <- rbind(cbind(.om, matrix(0, 2, 2)), cbind(matrix(0, 2, 2), .sing))
  dimnames(.four0) <- dimnames(.four) <- list(.nm4, .nm4)
  expect_identical(
    .omegaCollapseAtBound(.four0, .four, 100),
    list(at = "eta.a", unknown = c("eta.c", "eta.d"))
  )
  expect_identical(.omegaNzBlocks(.four0 != 0), list(1:2, 3:4))
  .il <- diag(3) != 0
  .il[1, 3] <- .il[3, 1] <- TRUE
  expect_identical(.omegaNzBlocks(.il), list(c(1L, 3L), 2L))
})

test_that("omegas pinned on the upper bound are named", {
  .ini <- c(eta.cl = 0.1, eta.v = 0.3, eta.ka = 0.5)
  .final <- c(eta.cl = 0.5, eta.v = 0.31, eta.ka = 2)
  expect_identical(.omegaCollapsed(.ini, .final, 1e-3, 100)$upper, character(0))
  expect_identical(.omegaCollapsed(.ini, .final, 1e-3, boundUpper = 5)$upper, "eta.cl")
  .om0 <- diag(c(eta.cl = 0.1, eta.v = 0.3))
  dimnames(.om0) <- list(c("eta.cl", "eta.v"), c("eta.cl", "eta.v"))
  .om <- .om0
  .om[1, 1] <- 0.5
  expect_identical(.omegaCollapseAtBound(.om0, .om, 5, upper = TRUE)$at, "eta.cl")
  expect_identical(
    .omegaCollapsed(diag(.om0), diag(.om), 1e-3, omega0 = .om0, omega = .om, boundUpper = 5)$upper,
    "eta.cl"
  )
  .msg <- .omegaCollapseWarnMsg("eta.cl", 5, bound = TRUE, upper = TRUE)
  expect_match(.msg, "omega at upper bound (initial x 5", fixed = TRUE)
  expect_lt(nchar(.msg), 75L)
  expect_lt(nchar(.omegaCollapseWarnMsg(c("eta.cl", "eta.v", "eta.ka", "eta.q"), 5, bound = TRUE, upper = TRUE)), 75L)
  expect_lt(nchar(.omegaCollapseWarnMsg("eta.baseline.tumor.size", 5, bound = TRUE, upper = TRUE)), 75L)
  # far past either bound: not enforced there (EM step or unbounded optimizer), so not "at" it
  expect_identical(
    .omegaCollapsed(.ini, c(eta.cl = 2, eta.v = 0.3, eta.ka = 0.5), 1e-3, boundUpper = 5)$upper,
    character(0)
  )
  expect_identical(.omegaCollapsed(.ini, c(eta.cl = 1e-3, eta.v = 0.3, eta.ka = 0.5), 1e-3, 10)$bound, character(0))
  .om[1, 1] <- 2
  expect_identical(.omegaCollapseAtBound(.om0, .om, 5, upper = TRUE)$at, character(0))
})

test_that("a block omega is checked against the upper bound on the bounded parameter", {
  .nm <- c("eta.a", "eta.b")
  .om0 <- matrix(c(1, 0.5, 0.5, 1), 2, 2, dimnames = list(.nm, .nm))
  # eta.a's bounded (inverse-Cholesky) parameter at start * 5, while its
  # marginal variance does not reach 5 x the start
  .r <- chol(solve(.om0))
  .r[1, ] <- .r[1, ] / sqrt(5)
  .om <- solve(crossprod(.r))
  dimnames(.om) <- list(.nm, .nm)
  expect_lt(.om["eta.a", "eta.a"], 4.5)
  expect_identical(.omegaCollapseAtBound(.om0, .om, 5, upper = TRUE)$at, "eta.a")
  expect_identical(
    .omegaCollapsed(diag(.om0), diag(.om), 1e-3, omega0 = .om0, omega = .om, boundUpper = 5)$upper,
    "eta.a"
  )
  expect_identical(.omegaCollapsed(diag(.om0), diag(.om), 1e-3, boundUpper = 5)$upper, character(0))
  # a block that cannot be checked falls back to the marginal ratio only for unblocked etas
  .bad <- .om
  .bad[2, 2] <- NA_real_
  expect_identical(.omegaCollapseAtBound(.om0, .bad, 5, upper = TRUE)$unknown, .nm)
})

test_that("the omega bounds are only taken from a bounded outer optimizer", {
  .fit <- list(control = list(diagOmegaBoundUpper = 5, diagOmegaBoundLower = 100, outerOptBounded = TRUE))
  expect_identical(.omegaCollapseBoundUpper(.fit), 5)
  expect_identical(.omegaCollapseBoundLower(.fit), 100)
  .fit$control$outerOptBounded <- FALSE
  expect_identical(.omegaCollapseBoundUpper(.fit), NA_real_)
  expect_identical(.omegaCollapseBoundLower(.fit), NA_real_)
  expect_identical(.omegaCollapseBoundUpper(list(control = list(diagOmegaBoundUpper = 1))), NA_real_)
  expect_identical(.omegaCollapseBoundUpper(list(control = NULL)), NA_real_)
})

test_that("a fit whose omega ends on the upper bound names it in runInfo", {
  skip_on_cran()
  .d <- rxode2::rxWithSeed(1394, {
    do.call(
      rbind,
      lapply(seq_len(30), function(i) {
        .b0 <- 250 + rxode2::rxnorm(0, sqrt(600), 1)
        .b1 <- 10 + rxode2::rxnorm(0, sqrt(35), 1)
        data.frame(ID = i, TIME = 0:9, DV = .b0 + .b1 * (0:9) + rxode2::rxnorm(0, 25, 10))
      })
    )
  })
  .mod <- function() {
    ini({
      tint <- 200
      tsl <- 5
      eta.int ~ 400
      eta.sl ~ 2
      add.sd <- 100
    })
    model({
      b0 <- tint + eta.int
      b1 <- tsl + eta.sl
      y <- b0 + b1 * time
      y ~ add(add.sd)
    })
  }
  .ctl <- function(...) foceiControl(print = 0, covMethod = "", calcTables = FALSE, ...)
  .fit <- suppressMessages(nlmixr2(.mod, .d, "focei", .ctl()))
  expect_equal(.fit$omega["eta.sl", "eta.sl"], 10, tolerance = 0.01)
  expect_true(any(grepl("omega at upper bound (initial x 5", .fit$runInfo, fixed = TRUE)))
  expect_true(any(grepl("eta.sl", grep("upper bound", .fit$runInfo, value = TRUE), fixed = TRUE)))
  # no upper bound: no message
  .fit <- suppressMessages(nlmixr2(.mod, .d, "focei", .ctl(diagOmegaBoundUpper = 1)))
  expect_gt(.fit$omega["eta.sl", "eta.sl"], 10.5)
  expect_false(any(grepl("upper bound", .fit$runInfo)))
  # an outer optimizer that ignores bounds: the default bound was never enforced
  .fit <- suppressMessages(nlmixr2(.mod, .d, "focei", .ctl(outerOpt = "newuoa")))
  expect_false(.fit$control$outerOptBounded)
  expect_false(any(grepl("upper bound", .fit$runInfo)))
})
