nmTest({
  test_that(".foceiShareDefs() finds the shared definitions the kept lines read, through other definitions", {
    .l <- c(
      "rx_expr_s1_1__~exp(THETA_1_)",
      "rx_expr_s1_2__~rx_expr_s1_1__*x1",
      "rx_expr_s1_3__~exp(THETA_2_)",
      "rx_expr_s1_10__~2*x1",
      "d/dt(x1)=-rx_expr_s1_2__",
      "rx_predf_=rx_expr_s1_3__*x1"
    )
    expect_equal(.foceiShareDefs(.l, .l[5]), c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
    expect_equal(.foceiShareDefs(.l, .l[5:6]), c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))
    # names match as whole tokens: rx_expr_s1_10__ is not rx_expr_s1_1__
    expect_equal(.foceiShareDefs(.l, "y=rx_expr_s1_10__"), c(FALSE, FALSE, FALSE, TRUE, FALSE, FALSE))
    # a root that only contains a definition's name as a prefix of a longer token reads nothing
    expect_false(any(.foceiShareDefs(.l, "y=rx_expr_s1_1__b+rx_expr_s1_3__x")))
    expect_false(any(.foceiShareDefs(.l[5:6], .l[5])))
  })
})
