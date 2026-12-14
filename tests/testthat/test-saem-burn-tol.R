test_that(".saemBurnTolFactor scales from the rxControl rtol", {
  expect_equal(.saemBurnTolFactor(1e-4, list(rtol = 1e-6)), 100)
  expect_equal(.saemBurnTolFactor(1e-4, list(rtol = c(1e-6, 1e-5))), 10)
  expect_equal(.saemBurnTolFactor(NULL, list(rtol = 1e-6)), 1)
  # never tightens
  expect_equal(.saemBurnTolFactor(1e-4, list(rtol = 1e-3)), 1)
  expect_equal(.saemBurnTolFactor(1e-4, list()), 1)
})

test_that("saemControl(burnRtol=) is validated and stored", {
  expect_equal(saemControl()$burnRtol, 1e-4)
  expect_null(saemControl(burnRtol = NULL)$burnRtol)
  expect_error(saemControl(burnRtol = 0), "burnRtol")
  expect_error(saemControl(burnRtol = 1), "burnRtol")
})

test_that("saemControl(burnRtol=) follows sigdig by default", {
  expect_equal(saemControl(sigdig = 3)$burnRtol, 1e-4)
  expect_equal(saemControl(sigdig = 2)$burnRtol, 1e-3)
  expect_equal(saemControl(sigdig = 5)$burnRtol, 1e-6)
  # a small sigdig is floored at 2 digits
  expect_equal(saemControl(sigdig = 1)$burnRtol, 1e-3)
  expect_equal(saemControl(sigdig = 1.5)$burnRtol, 1e-3)
  # a large sigdig stays a valid burn-in tolerance
  expect_gte(saemControl(sigdig = 15)$burnRtol, .Machine$double.eps)
  # the burn-in stays looser than the sigdig-scaled rxControl rtol
  .ctl <- saemControl(sigdig = 5)
  expect_equal(.saemBurnTolFactor(.ctl$burnRtol, .ctl$rxControl), 1e4)
  # an explicit value or NULL wins over sigdig
  expect_equal(saemControl(sigdig = 5, burnRtol = 1e-3)$burnRtol, 1e-3)
  expect_null(saemControl(sigdig = 5, burnRtol = NULL)$burnRtol)
})

test_that("the burn-in always solves looser than the main ODE rtol", {
  for (.s in c(1, 1.5, 2, 2.5, 3, 4, 6, 8)) {
    .ctl <- saemControl(sigdig = .s)
    expect_gte(.ctl$burnRtol, 10 * max(.ctl$rxControl$rtol))
  }
  # the main solve is floored at sigdig = 2 too
  expect_equal(max(saemControl(sigdig = 1)$rxControl$rtol), 1e-4)
  # an explicit value at or below the main rtol is raised
  expect_equal(saemControl(burnRtol = 1e-7)$burnRtol, 1e-5)
  .loose <- saemControl(rxControl = rxode2::rxControl(rtol = 1e-3, atol = 1e-4))
  expect_equal(.loose$burnRtol, 1e-2)
  expect_equal(.saemBurnTolFactor(.loose$burnRtol, .loose$rxControl), 10)
})

nmTest({
  test_that("only the burn-in solves at the loosened tolerance", {
    one.cmt <- function() {
      ini({
        tka <- 0.45
        tcl <- 1
        tv <- 3.45
        eta.ka ~ 0.6
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(depot) <- -ka * depot
        d / dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .fit <- function(nEm, covMethod = "", ...) {
      suppressMessages(suppressWarnings(nlmixr2(
        one.cmt,
        theo_sd,
        "saem",
        saemControl(
          nBurn = 10,
          nEm = nEm,
          seed = 7,
          print = 0,
          covMethod = covMethod,
          calcTables = FALSE,
          ...
        )
      )))
    }
    f10 <- .fit(10)
    f20 <- .fit(20)
    expect_gt(f10$saem$burnTolSolveN, 0)
    # a longer EM phase adds no loosened solves
    expect_equal(f20$saem$burnTolSolveN, f10$saem$burnTolSolveN)
    # every subject is back at the full tolerance once the burn-in ends
    expect_true(all(f10$saem$tolFactor == 1))
    # the current state is re-solved entering and leaving the burn-in
    expect_equal(f10$saem$burnTolRefreshN, 2)
    # a stop inside the burn-in runs the SA covariance phase at full tolerance
    fStop <- .fit(10, maxTime = 0, covMethod = "sa", nSaCov = 5L)
    fStopNoCov <- .fit(10, maxTime = 0)
    expect_gt(fStop$saem$burnTolSolveN, 0)
    expect_equal(fStop$saem$burnTolSolveN, fStopNoCov$saem$burnTolSolveN)
    fOff <- .fit(10, burnRtol = NULL)
    expect_equal(fOff$saem$burnTolSolveN, 0)
    expect_equal(fOff$saem$burnTolRefreshN, 0)
    # a loose main solve still gets a looser burn-in
    fLoose <- .fit(10, rxControl = rxode2::rxControl(rtol = 1e-3, atol = 1e-4))
    expect_gt(fLoose$saem$burnTolSolveN, 0)
    expect_true(all(is.finite(fixef(f10))))
  })
})
