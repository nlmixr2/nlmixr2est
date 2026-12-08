nmTest({
  # a kernel that lets the model set the stride (rxode2lincmt's which1 = -39)
  # needs no stride tests here
  .skipIfStrideCapable <- function() {
    skip_if(.foceiEcStrideCapable(), "rxode2lincmt lets the model set the stride")
  }
  test_that("the eta-carry stride is the direction count rounded up to a power of two", {
    .skipIfStrideCapable()
    local_mocked_bindings(.foceiEcStrideCapable = function() TRUE, .foceiEcDirMax = function() 1024L)
    expect_equal(
      vapply(c(1L, 2L, 3L, 5L, 9L, 16L, 17L, 40L, 1024L), .foceiEcStride, integer(1)),
      c(2L, 2L, 4L, 8L, 16L, 16L, 32L, 64L, 1024L)
    )
    # a cap that is not a power of two still holds every direction
    local_mocked_bindings(.foceiEcDirMax = function() 40L)
    expect_equal(.foceiEcStride(40L), 40L)
  })
  test_that("the carry lines set the stride before the first direction input", {
    .skipIfStrideCapable()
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
    .skipIfStrideCapable()
    local_mocked_bindings(.foceiEcStrideCapable = function() FALSE)
    expect_equal(.foceiEcStride(3L), 16L)
    expect_equal(.foceiEcDirMax(), 16L)
    .l <- .foceiEcCarryLines("rx_ecG1_1_~linCmtB(x)", rep("1", 15), 2L, 16L)
    expect_equal(.l[1], "rx_ecG1_1_~linCmtB(x)")
    expect_false(any(grepl(",-39,", .l, fixed = TRUE)))
  })
})
