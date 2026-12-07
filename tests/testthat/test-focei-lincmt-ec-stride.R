nmTest({
  test_that("the eta-carry stride is the direction count rounded up to a power of two", {
    local_mocked_bindings(.foceiEcStrideCapable = function() TRUE)
    expect_equal(
      vapply(c(1L, 2L, 3L, 5L, 9L, 16L), .foceiEcStride, integer(1)),
      c(2L, 2L, 4L, 8L, 16L, 16L)
    )
  })
  test_that("the carry lines set the stride before the first direction input", {
    local_mocked_bindings(.foceiEcStrideCapable = function() TRUE)
    .txt <- c(
      "t",
      "1",
      "2",
      "2",
      "1",
      "-1",
      "0",
      "1",
      "p1",
      "v1",
      "p2",
      "p3",
      "p4",
      "p5",
      "ka"
    )
    .l <- .foceiEcCarryLines("rx_ecG1_1_~linCmtB(x)", .txt, 2L, 4L)
    expect_match(.l[1], "^rx_ecStr_~linCmtB\\(.*,-39,4,", perl = TRUE)
    expect_equal(.l[2], "rx_ecG1_1_~linCmtB(x)")
  })
  test_that("a kernel without the stride sentinel keeps stride 16 and no -39 line", {
    local_mocked_bindings(.foceiEcStrideCapable = function() FALSE)
    expect_equal(.foceiEcStride(3L), 16L)
    .l <- .foceiEcCarryLines("rx_ecG1_1_~linCmtB(x)", rep("1", 15), 2L, 16L)
    expect_equal(.l[1], "rx_ecG1_1_~linCmtB(x)")
    expect_false(any(grepl(",-39,", .l, fixed = TRUE)))
  })
})
