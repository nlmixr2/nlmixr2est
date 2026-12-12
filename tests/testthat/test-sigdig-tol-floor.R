test_that("sigdig-derived tolerances floor sigdig at 2", {
  expect_equal(.sigdigTol(1), 2)
  expect_equal(.sigdigTol(3), 3)
  expect_true(is.na(.sigdigTol(NA_real_)))
  expect_null(.sigdigTol(NULL))
  expect_equal(.sigdigOptTol(1), 1e-2)
  expect_equal(.sigdigScale(1e-5, 1), .sigdigScale(1e-5, 2))
  expect_equal(.sigdigFactr(1), .sigdigFactr(2))
  .rx <- .rxControlScaleSigdig(rxode2::rxControl(), 1)
  expect_equal(max(.rx$rtol), 1e-4)
  expect_equal(max(.rx$atol), 1e-6)
})

test_that("foceiControl() solves and optimizes a small sigdig as sigdig = 2", {
  .c1 <- foceiControl(sigdig = 1)
  .c2 <- foceiControl(sigdig = 2)
  for (.v in c("epsilon", "abstol", "reltol", "rhoend", "boundTol", "lbfgsFactr", "rel.tol", "x.tol")) {
    expect_equal(.c1[[.v]], .c2[[.v]], info = .v)
  }
  expect_equal(max(.c1$rxControl$rtol), 1e-4)
  # the stored sigdig is what was asked for
  expect_equal(.c1$sigdig, 1)
})

test_that("trustControl() derives fterm from the floored sigdig", {
  expect_equal(trustControl(sigdig = 1)$fterm, trustControl(sigdig = 2)$fterm)
})
