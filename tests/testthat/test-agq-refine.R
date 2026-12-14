test_that(".agqRefineNext() refines only an unconverged single-eta fit", {
  .ctl <- list(agqRefine = TRUE, agqCheckTol = 0.1, agqRefineMax = 9L)
  .chk <- function(n, d) data.frame(nAGQ = c(n, n + 2L), objf = c(0, d), difference = c(0, d))
  expect_identical(.agqRefineNext(.ctl, .chk(1L, 1), 1L), list(nAGQ = 3L, msg = NULL))
  expect_true(is.na(.agqRefineNext(.ctl, .chk(1L, 0.05), 1L)$nAGQ))
  expect_null(.agqRefineNext(.ctl, .chk(1L, 0.05), 1L)$msg)
  expect_true(is.na(.agqRefineNext(.ctl, NULL, 1L)$nAGQ))
  .ctl$agqRefine <- FALSE
  expect_true(is.na(.agqRefineNext(.ctl, .chk(1L, 1), 1L)$nAGQ))
  .ctl$agqRefine <- TRUE
  .m <- .agqRefineNext(.ctl, .chk(1L, 1), 2L)
  expect_true(is.na(.m$nAGQ))
  expect_match(.m$msg, "single-eta")
  .m <- .agqRefineNext(.ctl, .chk(9L, 1), 1L)
  expect_true(is.na(.m$nAGQ))
  expect_identical(.m$msg, "agqRefine stopped: nAGQ=11 exceeds agqRefineMax")
  expect_identical(.agqRefineNext(.ctl, .chk(7L, NA_real_), 1L)$nAGQ, 9L)
  for (.s in c(.agqRefineNext(.ctl, .chk(1L, 1), 2L)$msg, .agqRefineNext(.ctl, .chk(99L, 1), 1L)$msg)) {
    expect_lt(nchar(.s), 75)
  }
})

test_that("agqRefine implies agqCheck and validates agqRefineMax", {
  .c <- agqControl(agqRefine = TRUE)
  expect_true(.c$agqCheck)
  expect_identical(.c$agqRefineMax, 9L)
  expect_false(agqControl()$agqRefine)
  expect_error(agqControl(agqRefine = NA))
  expect_error(agqControl(agqRefineMax = 0))
})

test_that(".agqRefine() leaves other fits alone", {
  expect_identical(.agqRefine("x"), "x")
})

nmTest({
  test_that("agqRefine raises nAGQ on a sparse binary fit until the check passes", {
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
      agqControl(nAGQ = 1, agqRefine = TRUE, print = 0, covMethod = "", calcTables = FALSE)
    ))
    expect_gt(.fit$control$nAGQ, 1L)
    expect_identical(.fit$agqCheck$nAGQ[1], .fit$control$nAGQ)
    expect_lte(abs(.fit$agqCheck$difference[2]), 0.1)
    expect_true(any(grepl("agqRefine: nAGQ raised from 1 to 3", .fit$runInfo, fixed = TRUE)))
  })
})
