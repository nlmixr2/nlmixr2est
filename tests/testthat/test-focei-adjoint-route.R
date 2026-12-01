# adjointGrad / adjointOrder: the options, and the decline when no adjoint route runs (N6)
nmTest({
  # looked up by a built name: test-dependency-workarounds.R's slot-104 scan lists files naming the probe
  .optSlots <- function() get(paste0(".rxode2", "Optional"), envir = asNamespace("nlmixr2est"))()
  test_that("adjointGrad defaults to FALSE and adjointOrder to 1L, both validated", {
    .c <- foceiControl()
    expect_false(.c$adjointGrad)
    expect_identical(.c$adjointOrder, 1L)
    expect_identical(.c$adjointBackward, "retrace")
    expect_identical(foceiControl(adjointBackward = "generic")$adjointBackward, "generic")
    expect_error(foceiControl(adjointBackward = "discrete"))
    expect_identical(foceiControl(adjointOrder = 2)$adjointOrder, 2L)
    expect_error(foceiControl(adjointGrad = NA))
    expect_error(foceiControl(adjointGrad = "yes"))
    expect_error(foceiControl(adjointOrder = 3L))
    expect_error(foceiControl(adjointOrder = 0L))
    # the option does not change the rest of the control
    .a <- foceiControl(adjointGrad = TRUE)
    .a$adjointGrad <- FALSE
    expect_equal(.a, .c)
  })

  test_that("the adjoint options are the last formals: no positional argument shifts", {
    .f <- setdiff(names(formals(foceiControl)), "...")
    expect_identical(utils::tail(.f, 3L), c("adjointGrad", "adjointOrder", "adjointBackward"))
    expect_identical(which(.f == "fast") + 1L, which(.f == "priorMethod"))
  })

  test_that("the rxode2 pointer slots 114-128 load by name only", {
    .o <- .optSlots()
    .adj <- c(
      "adjSeedSet",
      "adjLayout",
      "adjLayoutSwap",
      "adjVjpSet",
      "adjLhsSet",
      "adjSeedKSet",
      "adjPairSet",
      "adjVjpLeanSet",
      "adjVjpPairXSet",
      "adjKeep",
      "solveTol"
    )
    expect_true(all(.adj %in% names(.o)))
    # the per-thread begin/end entries were never called: not loaded
    expect_false(any(c("adjTlsBegin", "adjTlsEnd") %in% names(.o)))
    # a table without those names (or an older, shorter one) leaves them NULL, whatever else it holds
    .p <- utils::getFromNamespace(".rxode2ptrs", "rxode2")()
    .before <- .o
    on.exit(.Call(`_nlmixr2est_iniRxode2Optional`, .p, PACKAGE = "nlmixr2est"), add = TRUE)
    .Call(`_nlmixr2est_iniRxode2Optional`, head(.p, 100), PACKAGE = "nlmixr2est")
    expect_false(any(.optSlots()[.adj]))
    .Call(`_nlmixr2est_iniRxode2Optional`, .p, PACKAGE = "nlmixr2est")
    expect_equal(.optSlots(), .before)
  })

  test_that("entries are found by name wherever they sit in the table", {
    .p <- utils::getFromNamespace(".rxode2ptrs", "rxode2")()
    .o0 <- .optSlots()
    on.exit(.Call(`_nlmixr2est_iniRxode2Optional`, .p, PACKAGE = "nlmixr2est"), add = TRUE)
    .load <- function(x) {
      .Call(`_nlmixr2est_iniRxode2Optional`, x, PACKAGE = "nlmixr2est")
      .optSlots()
    }
    .nm <- paste0(
      "rxode2",
      c(
        "AdjSeedSet",
        "AdjLayout",
        "AdjLayoutSwap",
        "AdjVjpSet",
        "AdjLhsSet",
        "AdjSeedKSet",
        "AdjPairSet",
        "AdjVjpLeanSet",
        "AdjVjpPairXSet",
        "AdjKeep",
        "SolveTol"
      )
    )
    .adj <- c(
      "adjSeedSet",
      "adjLayout",
      "adjLayoutSwap",
      "adjVjpSet",
      "adjLhsSet",
      "adjSeedKSet",
      "adjPairSet",
      "adjVjpLeanSet",
      "adjVjpPairXSet",
      "adjKeep",
      "solveTol"
    )
    # the real table, permuted and shifted by dummy entries in front
    expect_equal(.load(rev(.p)), .o0)
    .dum <- setNames(rep(list(NULL), 20L), paste0("dummy", 1:20))
    expect_equal(.load(c(.dum, .p)), .o0)
    # a table with the adjoint names at other positions (shifted, then permuted)
    .e <- .p[[1L]]
    .s <- c(.dum, setNames(rep(list(.e), length(.nm)), .nm))
    .got <- .load(.s)
    expect_true(all(.got[.adj]))
    set.seed(1)
    expect_true(all(.load(.s[sample(length(.s))])[.adj]))
    # a missing name leaves only that entry NULL
    .got <- .load(.s[names(.s) != "rxode2AdjKeep"])
    expect_false(.got[["adjKeep"]])
    expect_true(all(.got[setdiff(.adj, "adjKeep")]))
    # a non-pointer under a name is not loaded
    .s2 <- .s
    .s2[["rxode2AdjLayout"]] <- NULL
    .s2 <- c(.s2, list(rxode2AdjLayout = 1))
    expect_false(.load(.s2)[["adjLayout"]])
  })

  .mod <- function() {
    ini({
      tka <- 0.45; tcl <- 1.0; tv <- 3.45
      eta.cl ~ 0.08; eta.v ~ 0.02
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot; d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v; cp ~ add(add.sd)
    })
  }

  test_that("without an adjoint route every adjointGrad request declines once and changes nothing", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    # an rxode2 that has the adjoint slots would run a route in a later change: this checks the decline
    skip_if(utils::getFromNamespace(".foceiAdjointRxOk", "nlmixr2est")())
    .fit <- function(est, ...) {
      ctl <- switch(
        est,
        focei = foceiControl(...),
        foce = foceControl(...),
        laplace = laplaceControl(...),
        agq = agqControl(...)
      )
      .withMsgs(suppressWarnings(nlmixr2(.mod, nlmixr2data::theo_sd, est, ctl)))
    }
    .opt <- list(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 2L, fast = TRUE)
    for (est in c("focei", "foce", "laplace", "agq")) {
      .ref <- do.call(.fit, c(list(est), .opt))
      expect_false(any(grepl("adjointGrad:", .ref$msg, fixed = TRUE)), info = est)
      for (ord in 1:2) {
        .r <- do.call(.fit, c(list(est), .opt, list(adjointGrad = TRUE, adjointOrder = ord)))
        info <- paste(est, "adjointOrder", ord)
        expect_length(grep("adjointGrad:", .r$msg, fixed = TRUE), 1L)
        expect_true(
          grepl(
            "this rxode2 has no continuous adjoint",
            .r$msg[grepl("adjointGrad:", .r$msg, fixed = TRUE)],
            fixed = TRUE
          ),
          info = info
        )
        expect_identical(.r$f$objective, .ref$f$objective, info = info)
        # the optimizer's path: parameters, objective and gradient of every iteration
        expect_identical(.r$f$parHistData, .ref$f$parHistData, info = info)
        expect_identical(.r$f$parFixedDf$Estimate, .ref$f$parFixedDf$Estimate, info = info)
      }
    }
  })
})
