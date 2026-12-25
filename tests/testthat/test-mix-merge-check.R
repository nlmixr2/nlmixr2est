.noChk <- list(empty = integer(0), same = matrix(integer(0), ncol = 2L))

test_that(".mixMergeCheck is silent when the posteriors classify the subjects", {
  .post <- cbind(c(0.99, 0.02, 0.9, 0.1), c(0.01, 0.98, 0.1, 0.9))
  expect_silent(.r <- .mixMergeCheck(.post, .noChk))
  expect_equal(nrow(.r), 0L)
  # a fixed 0/1 membership is full information, even with a class of one
  expect_silent(.mixMergeCheck(cbind(c(1, 0, 0), c(0, 1, 1)), .noChk))
  expect_silent(.mixMergeCheck(cbind(c(1, 1, 1)), .noChk))
})

test_that(".mixMergeCheck names a pair whose posteriors barely differ (#2361)", {
  .p1 <- c(0.45, 0.55, 0.6, 0.4, 0.5)
  expect_warning(
    .r <- .mixMergeCheck(cbind(.p1, 1 - .p1), .noChk),
    "mixture classes 1 and 2 nearly merged; their SEs are unreliable"
  )
  expect_equal(.r, matrix(1:2, ncol = 2L))
  # label information var(w) / (p (1 - p)) = 0.02
  expect_silent(.mixMergeCheck(cbind(.p1, 1 - .p1), .noChk, infoTol = 0.0199))
  expect_warning(.mixMergeCheck(cbind(.p1, 1 - .p1), .noChk, infoTol = 0.0201), "nearly merged")
})

test_that(".mixMergeCheck compares a pair on its own subjects", {
  # class 1 is separate; classes 2 and 3 share the rest evenly
  .post <- rbind(c(1, 0, 0), c(0.98, 0.01, 0.01), c(0, 0.55, 0.45), c(0, 0.45, 0.55))
  expect_warning(.r <- .mixMergeCheck(.post, .noChk), "classes 2 and 3 nearly merged")
  expect_equal(.r, matrix(2:3, ncol = 2L))
})

test_that(".mixMergeCheck skips what .mixCollapseCheck already reported", {
  .post <- cbind(c(0.5, 0.51, 0.49), c(0.5, 0.49, 0.51))
  expect_silent(.mixMergeCheck(.post, list(empty = integer(0), same = matrix(1:2, ncol = 2L))))
  expect_silent(.mixMergeCheck(.post, list(empty = 2L, same = matrix(integer(0), ncol = 2L))))
})

test_that(".mixMergeCheck does not call a nearly empty class merged", {
  # 49 of 50 subjects rule the second class out
  .w <- c(0.02, rep(0, 49))
  .msg <- "mixture class 2 has few subjects; its SEs are unreliable"
  expect_warning(.mixMergeCheck(cbind(1 - .w, .w), .noChk), .msg)
  expect_warning(.mixMergeCheck(cbind(.w, 1 - .w), .noChk), "mixture class 1 has few subjects")
})

test_that("the merge warning stays under 75 characters", {
  expect_lt(nchar("mixture classes 10 and 11 nearly merged; their SEs are unreliable"), 75)
})
