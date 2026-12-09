nmTest({
  # the threefry engines are allocated by rxode2's first draw (or solve); in a
  # fit the kernel always follows the shared VPC simulation
  rxode2::rxWithSeed(1, rxode2::rxnorm(n = 1))
  .tteCalc <- function(fl, fu, exact, wUp = rep(0.01, length(fl)), wDown = wUp, seed = 42L, nOther = 0L) {
    .Call(`_nlmixr2est_npdeTteCalc`, fl, fu, as.integer(exact), wUp, wDown, seed, nOther)
  }

  test_that("exact pd is jittered over the step above it", {
    .r <- .tteCalc(rep(0.3, 200), rep(0.3, 200), rep(1L, 200), wUp = rep(0.05, 200))
    expect_true(all(.r$pd >= 0.3 & .r$pd <= 0.35))
    expect_gt(length(unique(.r$pd)), 100)
    expect_equal(.r$npde, qnorm(.r$pd))
  })

  test_that("pd of 0 and 1 are spread over the first and last steps", {
    .r <- .tteCalc(
      c(rep(0, 50), rep(1, 50)),
      c(rep(0, 50), rep(1, 50)),
      rep(1L, 100),
      wUp = rep(0.02, 100),
      wDown = rep(0.03, 100)
    )
    expect_true(all(.r$pd[1:50] > 0 & .r$pd[1:50] <= 0.02))
    expect_true(all(.r$pd[51:100] >= 0.97 & .r$pd[51:100] < 1))
    expect_true(all(is.finite(.r$npde)))
  })

  test_that("censored pd is uniform on [F(TL), F(TR)]", {
    .n <- 2000
    .r <- .tteCalc(rep(0.4, .n), rep(1, .n), rep(0L, .n), wUp = rep(0, .n), wDown = rep(0, .n))
    expect_true(all(.r$pd >= 0.4 & .r$pd <= 1))
    expect_gt(suppressWarnings(ks.test((.r$pd - 0.4) / 0.6, "punif")$p.value), 0.01)
    .i <- .tteCalc(rep(0.2, .n), rep(0.5, .n), rep(0L, .n))
    expect_true(all(.i$pd >= 0.2 & .i$pd <= 0.5))
  })

  test_that("smooth pd (no steps) is only kept off 0 and 1", {
    .r <- .tteCalc(c(0.25, 0, 1), c(0.25, 0, 1), c(1L, 1L, 1L), wUp = c(0, 0, 0), wDown = c(0, 0, 0))
    expect_equal(.r$pd[1], 0.25)
    expect_true(.r$pd[2] > 0 && .r$pd[3] < 1)
  })

  test_that("missing F gives NA and draws follow the seed", {
    .r <- .tteCalc(c(NA, 0.5), c(0.5, 0.5), c(1L, 1L))
    expect_true(is.na(.r$npde[1]))
    expect_false(is.na(.r$npde[2]))
    .a <- .tteCalc(rep(0.3, 5), rep(0.6, 5), rep(0L, 5), seed = 7L)
    expect_equal(.a, .tteCalc(rep(0.3, 5), rep(0.6, 5), rep(0L, 5), seed = 7L))
    expect_false(isTRUE(all.equal(.a, .tteCalc(rep(0.3, 5), rep(0.6, 5), rep(0L, 5), seed = 8L))))
    # the seeds come after the ones the other endpoints' NPDE reserves
    expect_false(isTRUE(all.equal(.a, .tteCalc(rep(0.3, 5), rep(0.6, 5), rep(0L, 5), seed = 7L, nOther = 3L))))
  })

  test_that("mismatched lengths are refused", {
    expect_error(.tteCalc(c(0.1, 0.2), 0.3, c(1L, 1L)))
  })

  test_that("one subject's records give the scored event times", {
    .ep <- list(interval = FALSE, origin = FALSE, history = FALSE, maxEvent = 10)
    .s <- .npdeTteSubject(c(0, 2, 5, 9), c(0, 1, 1, 0), 11:14, .ep)
    expect_equal(.s$row, c(12, 13, 14))
    expect_equal(.s$tl, c(2, 5, 9))
    expect_equal(.s$tr, c(2, 5, Inf))
    # each score is conditioned on the previous event (or the window start)
    expect_equal(.s$rowTau, c(11, 12, 13))
    expect_equal(.s$j, 1:3)
    .ep$maxEvent <- 2
    expect_equal(nrow(.npdeTteSubject(c(0, 2, 5, 9), c(0, 1, 1, 0), 11:14, .ep)), 2L)
    # a hazard using the event history scores the first event only
    .ep$history <- TRUE
    expect_equal(nrow(.npdeTteSubject(c(0, 2, 5, 9), c(0, 1, 1, 0), 11:14, .ep)), 1L)
  })

  test_that("interval-censored events lie between records", {
    .ep <- list(interval = TRUE, origin = FALSE, history = FALSE, maxEvent = 1)
    .s <- .npdeTteSubject(c(0, 4, 8), c(0, 0, 1), 1:3, .ep)
    expect_equal(.s$tl, 4)
    expect_equal(.s$tr, 8)
    expect_equal(.s$rowL, 2)
    expect_equal(.s$rowTau, 1)
    .c <- .npdeTteSubject(c(0, 4, 8), c(0, 0, 0), 1:3, .ep)
    expect_equal(.c$tl, 8)
    expect_equal(.c$tr, Inf)
  })

  test_that("a subject with only its window start has no score", {
    .ep <- list(interval = FALSE, origin = FALSE, history = FALSE, maxEvent = 1)
    expect_null(.npdeTteSubject(0, 0, 1, .ep))
    .ep$origin <- TRUE
    expect_equal(nrow(.npdeTteSubject(0, 0, 1, .ep)), 1L)
  })

  test_that("origin = TRUE scores the first record from the subject's start", {
    .ep <- list(interval = FALSE, origin = TRUE, history = FALSE, maxEvent = 10)
    .s <- .npdeTteSubject(c(3, 7), c(1, 0), c(5, 6), .ep)
    expect_equal(.s$row, c(5, 6))
    expect_equal(.s$tr, c(3, Inf))
    # the start has no record: rowTau NA means H = 0 there
    expect_true(is.na(.s$rowTau[1]))
    expect_equal(.s$rowTau[2], 5)
    .ep$interval <- TRUE
    .i <- .npdeTteSubject(4, 1, 9, .ep)
    expect_equal(.i$tl, -Inf)
    expect_true(is.na(.i$rowL))
    .rec <- data.frame(id = c("1", "1"), row = 1:2, prev = c(NA, 1), dv = c(1, 0))
    .ll <- .npdeTteHistory(.rec, matrix(c(1, 3), 1), matrix(c(0.5, 1), 1), FALSE, origin = TRUE)
    expect_equal(as.vector(.ll), c(log(0.5) - 1, log(0.5) - 3))
  })

  test_that("zero-weight studies make no step", {
    .c <- .npdeTteCdf(c(1, 2.5, 3), rep(0, 3), rep(FALSE, 3), c(0.5, 0, 0.5), 2)
    expect_equal(.c$up, 0.5)
    expect_equal(.c$down, 0.5)
  })

  test_that("weighted CDF has the steps around t", {
    .g <- c(1, 2, 3, Inf)
    .w <- rep(0.25, 4)
    .c <- .npdeTteCdf(.g, rep(0, 4), rep(FALSE, 4), .w, 2)
    expect_equal(.c$f, 0.5)
    expect_equal(.c$up, 0.25)
    expect_equal(.c$down, 0.25)
    # past the window the next step is unseen: one study's share above t
    .c <- .npdeTteCdf(c(1, Inf, Inf, Inf), rep(0, 4), rep(FALSE, 4), .w, 2)
    expect_equal(.c$f, 0.25)
    expect_equal(.c$up, 0.25)
    # a zero-weight study without a value does not make F missing
    .c <- .npdeTteCdf(c(1, 3), c(NA, 0.5), c(TRUE, TRUE), c(0, 1), 2)
    expect_equal(.c$f, 0.5)
  })

  test_that("next simulated event follows the conditioning time", {
    .e <- rbind(c(1, 4, Inf), c(Inf, Inf, Inf), c(2, 3, 5))
    .n <- .npdeTteNext(.e, 2)
    expect_equal(.n$g, c(4, Inf, 3))
    expect_equal(.n$n, c(1, 0, 1))
  })

  test_that("history log-likelihood accumulates per subject", {
    .rec <- data.frame(id = c("1", "1", "1", "2", "2"), row = 1:5, prev = c(NA, 1, 2, NA, 4), dv = c(0, 1, 0, 0, 1))
    .h <- matrix(c(0, 1, 3, 0, 2), 1)
    .hz <- matrix(c(1, 0.5, 2, 1, 4), 1)
    .ll <- .npdeTteHistory(.rec, .h, .hz, FALSE)
    expect_equal(as.vector(.ll), c(0, log(0.5) - 1, log(0.5) - 3, 0, log(4) - 2))
    .lli <- .npdeTteHistory(.rec, .h, .hz, TRUE)
    expect_equal(as.vector(.lli), c(0, log1p(-exp(-1)), log1p(-exp(-1)) - 2, 0, log1p(-exp(-2))))
  })
})
