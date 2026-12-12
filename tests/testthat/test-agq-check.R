test_that(".agqCheckMsg() reports only a change above the tolerance", {
  expect_null(.agqCheckMsg(0.05, 2L, 0.1))
  expect_null(.agqCheckMsg(-0.1, 2L, 0.1))
  expect_identical(
    .agqCheckMsg(1.234, 2L, 0.1),
    "OFV moves 1.23 from nAGQ=2 to 4; consider a larger nAGQ"
  )
  expect_identical(.agqCheckMsg(NA_real_, 1L, 0.1), "OFV not finite with nAGQ=3")
  expect_lt(nchar(.agqCheckMsg(-123456.789, 99L, 0.1)), 75)
})

test_that(".agqCheckSkip() skips stieltjes and oversized grids", {
  expect_null(.agqCheckSkip(list(nAGQ = 2L, agqRule = "hermite"), 3L))
  expect_match(.agqCheckSkip(list(nAGQ = 2L, agqRule = "stieltjes"), 1L), "stieltjes")
  # 4^7 = 16384 > 1e4
  .m <- .agqCheckSkip(list(nAGQ = 2L, agqRule = "hermite"), 7L)
  expect_identical(.m, "agqCheck skipped: 4^7 node grid is too large")
  expect_lt(nchar(.m), 75)
})

test_that("foceiControl()/agqControl() validate agqCheck/agqCheckTol", {
  expect_false(foceiControl()$agqCheck)
  expect_identical(foceiControl()$agqCheckTol, 0.1)
  .c <- agqControl(agqCheck = TRUE, agqCheckTol = 0.5)
  expect_true(.c$agqCheck)
  expect_identical(.c$agqCheckTol, 0.5)
  expect_error(agqControl(agqCheck = NA))
  expect_error(agqControl(agqCheckTol = -1))
})

test_that(".agqCheckNeta() counts the etas of a matrix or per-level omega", {
  expect_identical(.agqCheckNeta(list(omega = diag(2))), 2L)
  expect_identical(.agqCheckNeta(list(omega = list(id = diag(2), occ = diag(1)))), 3L)
  expect_identical(.agqCheckNeta(list(etaMat = matrix(0, 4, 5), omega = diag(2))), 5L)
})

test_that("no re-evaluation when the check is off, not agq, or the grid is too big", {
  local_mocked_bindings(.agqCheckObjf = function(fit, nAGQ) stop("re-evaluated"))
  .fit <- function(ctl, est = "agq", neta = 1L) {
    .e <- new.env()
    .e$est <- est
    list(foceiControl = ctl, env = .e, omega = diag(neta))
  }
  expect_null(.agqCheck(.fit(list(agqCheck = FALSE, nAGQ = 2L))))
  expect_null(.agqCheck(.fit(list(nAGQ = 2L))))
  expect_null(.agqCheck(.fit(list(agqCheck = TRUE, nAGQ = 2L), est = "focei")))
  expect_null(.agqCheck(.fit(list(agqCheck = TRUE, nAGQ = 0L))))
  expect_null(.agqCheck(.fit(list(agqCheck = TRUE, nAGQ = 2L, maxOuterIterations = 0L))))
  expect_warning(
    expect_null(.agqCheck(.fit(list(agqCheck = TRUE, nAGQ = 2L, agqRule = "hermite"), neta = 7L))),
    "too large"
  )
})

test_that(".agqCheck() stores the comparison and warns above the tolerance", {
  local_mocked_bindings(
    .agqCheckObjf = function(fit, nAGQ) {
      list(
        objective = if (nAGQ == 2L) 100 else 101.5,
        etaObf = data.frame(ID = 1:2, OBJI = if (nAGQ == 2L) c(40, 60) else c(40.5, 61))
      )
    }
  )
  .e <- new.env()
  .e$est <- "agq"
  .fit <- list(
    foceiControl = list(agqCheck = TRUE, agqCheckTol = 0.1, nAGQ = 2L, agqRule = "hermite"),
    env = .e,
    omega = diag(1)
  )
  expect_warning(.d <- .agqCheck(.fit), "OFV moves 1.5 from nAGQ=2 to 4", fixed = TRUE)
  expect_equal(.d, 1.5)
  expect_equal(.e$agqCheck$nAGQ, c(2L, 4L))
  expect_equal(.e$agqCheck$difference, c(0, 1.5))
  expect_equal(.e$agqCheckInd$difference, c(0.5, 1))
  .fit$foceiControl$agqCheckTol <- 2
  expect_no_warning(.agqCheck(.fit))
})

nmTest({
  test_that("a sparse binary fit moves with nAGQ and warns", {
    skip_on_cran()
    set.seed(42)
    .d <- do.call(
      rbind,
      lapply(1:40, function(i) {
        .e <- rnorm(1, 0, 2)
        data.frame(ID = i, TIME = 1:3, DV = rbinom(3, 1, plogis(0.5 + .e)))
      })
    )
    .f <- function() {
      ini({
        tint <- 0.5
        eta1 ~ 4
      })
      model({
        p <- expit(tint + eta1)
        n1 <- 1
        dv ~ dbinom(n1, p)
      })
    }
    .fit <- suppressMessages(nlmixr2(
      .f,
      .d,
      "agq",
      agqControl(nAGQ = 1, agqCheck = TRUE, print = 0, covMethod = "", calcTables = FALSE)
    ))
    .c <- .fit$agqCheck
    expect_equal(.c$nAGQ, c(1L, 3L))
    expect_equal(.c$objf[1], .fit$objective, tolerance = 1e-6)
    expect_gt(abs(.c$difference[2]), 0.5)
    expect_true(any(grepl("from nAGQ=1 to 3", .fit$runInfo, fixed = TRUE)))
    .i <- .fit$agqCheckInd
    expect_equal(nrow(.i), 40L)
    expect_equal(sum(.i$difference), .c$difference[2], tolerance = 1e-6)
  })

  test_that("a linear Gaussian fit does not move with nAGQ", {
    skip_on_cran()
    set.seed(42)
    .d <- do.call(
      rbind,
      lapply(1:20, function(i) {
        data.frame(ID = i, TIME = 1:4, DV = 2 + rnorm(1) + rnorm(4, 0, 0.5))
      })
    )
    .f <- function() {
      ini({
        tint <- 1
        eta1 ~ 1
        add.sd <- 0.5
      })
      model({
        y <- tint + eta1
        y ~ add(add.sd)
      })
    }
    .fit <- suppressMessages(nlmixr2(
      .f,
      .d,
      "agq",
      agqControl(nAGQ = 1, agqCheck = TRUE, print = 0, covMethod = "", calcTables = FALSE)
    ))
    expect_lt(abs(.fit$agqCheck$difference[2]), 1e-6)
    expect_false(any(grepl("nAGQ", .fit$runInfo)))
  })
})
