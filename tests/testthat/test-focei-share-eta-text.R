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

test_that("a dt() model's shared eta-derivative lines solve to the per-line values", {
  skip_on_cran()
  skip_if_not(.rxHasSeShare(), "rxode2 without .rxSeShare()")
  f <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      prop.sd <- 0.1
      nu <- 4
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + prop(prop.sd) + dt(nu)
    })
  }
  ui <- rxode2::rxode2(f)
  .lines <- function(share) {
    local_mocked_bindings(.rxHasSeShare = function() share)
    .foceiWithLlik({
      .s <- rxUiGet.foceiHdEta(list(ui))
      c(.s$..HdEta, .foceiREtaLines(.s))
    })
  }
  .old <- .lines(FALSE)
  .new <- .lines(TRUE)
  expect_false(any(grepl("rx_expr_[er]", .old)))
  expect_true(any(grepl("^rx_expr_e[0-9]+__~", .new)))
  expect_false(any(grepl("@@ES", .new)))
  expect_lt(sum(nchar(.new)), sum(nchar(.old)))
  # the same lhs, in value, from both texts (inputs drawn once, by name)
  .mOld <- rxode2::rxode2(paste(.old, collapse = "\n"))
  .mNew <- rxode2::rxode2(paste(.new, collapse = "\n"))
  .in <- union(rxode2::rxModelVars(.mOld)$params, rxode2::rxModelVars(.mNew)$params)
  .in <- setdiff(.in, "DV")
  .p <- rxode2::rxWithSeed(42, setNames(rxode2::rxunif(0.2, 1.5, length(.in)), .in))
  .p[grepl("THETA\\[6\\]", names(.p))] <- 4
  .ev <- data.frame(id = 1, time = 0:2, evid = 0, DV = c(1.3, 0.4, 2))
  .sOld <- as.data.frame(rxode2::rxSolve(.mOld, .p, .ev))
  .lhs <- grep("^rx__sens_", rxode2::rxModelVars(.mOld)$lhs, value = TRUE)
  expect_true(length(.lhs) >= 6L)
  .sNew <- as.data.frame(rxode2::rxSolve(.mNew, .p, .ev))
  expect_equal(.sNew[, .lhs], .sOld[, .lhs], tolerance = 1e-12)
})
