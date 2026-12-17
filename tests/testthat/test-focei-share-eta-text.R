test_that("the closed-form llik route writes eta-derivative text on one shared graph", {
  skip_if_not_installed("symengine")
  skip_if_not(.rxHasSeShare(), "rxode2 without .rxSeShare()")
  .g <- nlmixr2global
  .o <- .g$rxPredLlik
  on.exit(.g$rxPredLlik <- .o)
  a <- symengine::S("a")
  b <- symengine::S("b")
  .u <- exp(-(a + b)) * (a + b + 1)
  .ex <- list(.u^2 + symengine::D(.u, a), sqrt(.u^2 + 3) * a, .u^2 * b + 1)
  .lines <- paste0(
    "y",
    seq_along(.ex),
    "=",
    vapply(.ex, function(.e) .foceiShareTok(NULL, .e, NULL, "y"), "")
  )
  # outside the llik route: every line on its own
  .g$rxPredLlik <- FALSE
  expect_null(.foceiShareNew("rx_expr_e"))
  expect_identical(.foceiShareDone(NULL, .lines), .lines)
  # in it: temporaries first, then the lines, equal in value to the unshared ones
  .g$rxPredLlik <- TRUE
  .st <- .foceiShareNew("rx_expr_e")
  expect_true(is.environment(.st))
  .tok <- vapply(.ex, function(.e) .foceiShareTok(.st, .e, NULL, "y"), "")
  .sh <- .foceiShareDone(.st, paste0("y", seq_along(.ex), "=", .tok))
  expect_true(any(grepl("^rx_expr_e[0-9]+__~", .sh)))
  expect_false(any(grepl("@@ES", .sh)))
  .val <- function(.l) {
    .e <- new.env()
    .e$a <- 0.3
    .e$b <- 0.7
    .e$Rx_pow_di <- function(x, n) x^n
    for (.x in .l) {
      eval(parse(text = sub("~", "=", .x, fixed = TRUE)), .e)
    }
    vapply(paste0("y", seq_along(.ex)), get, 1, envir = .e)
  }
  expect_equal(
    .val(.sh),
    .val(paste0("y", seq_along(.ex), "=", vapply(.ex, function(.e) rxode2::rxFromSE(.e), ""))),
    tolerance = 1e-14
  )
})

test_that("an rxode2 without .rxSeShare() writes every eta-derivative line on its own", {
  .g <- nlmixr2global
  .o <- .g$rxPredLlik
  on.exit(.g$rxPredLlik <- .o)
  .g$rxPredLlik <- TRUE
  local_mocked_bindings(.rxHasSeShare = function() FALSE)
  expect_null(.foceiShareNew("rx_expr_e"))
})
