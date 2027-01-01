nmTest({
  # the forward outer model is long straight-line C: it compiles at -O1, which halves gcc's
  # time and solves as fast (#1872); an rxode2.compile.O the session sets still wins
  # a distinct model per call: the augmented model is cached by its text
  .mod <- function(v0) {
    .f <- function() {
      ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      add.sd <- 0.7
    })
      model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv) * V0
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
    }
    body(.f) <- eval(substitute(substitute(b, list(V0 = v0)), list(b = body(.f))))
    .f
  }
  .outerO <- function(opt, v0) {
    .seen <- character(0)
    .orig <- .nlmixr2estRxode2
    local_mocked_bindings(.nlmixr2estRxode2 = function(model, role = NULL, ...) {
      if (identical(role, "rxOuter")) {
        .seen <<- c(.seen, as.character(getOption("rxode2.compile.O", "")))
      }
      .orig(model, role, ...)
    })
    withr::with_options(list(rxode2.compile.O = opt), {
      for (.third in c(FALSE, TRUE)) {
        .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod(v0)))
        rxode2::rxAssignControlValue(.ui, "fast", TRUE)
        .dirs <- (if (.third) .foceiOuterDirsLL(.ui) else .foceiOuterDirs(.ui, "focei"))$dirs
        .am <- suppressMessages(.foceiAnalyticAugModelDirs(.ui, .dirs, third = .third))
        expect_true(inherits(.am$augMod, "rxode2"))
      }
      .after <- getOption("rxode2.compile.O")
    })
    list(seen = .seen, after = .after)
  }

  test_that("the forward outer model (2nd and 3rd order) compiles at -O1 (#1872)", {
    .r <- .outerO(NULL, 1.25)
    expect_identical(.r$seen, c("1", "1"))
    # the option is only scoped to the build
    expect_null(.r$after)
  })

  test_that("a session rxode2.compile.O still wins for the outer model (#1872)", {
    .r <- .outerO("2", 1.5)
    expect_identical(.r$seen, c("2", "2"))
    expect_identical(.r$after, "2")
  })
})
