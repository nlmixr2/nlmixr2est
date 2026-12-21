test_that("the scale check evaluates a guard step but refuses a step on the bare state", {
  skip_if_not_installed("symengine")
  .S <- symengine::S
  .guard <- .S("-log(rxLeq(1e30*s*h,0) + (1-rxLeq(1e30*s*h,0))*s*h*p) - (y-s*h)^2")
  expect_true(.foceiLapScaleInv(.guard, "s", "h"))
  .bare <- .S("-(y - s*h)^2 + rxGt(s, 100)*log(s)")
  expect_false(.foceiLapScaleInv(.bare, "s", "h"))
})
