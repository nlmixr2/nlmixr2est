nmTest({
  # #1797: a finite bound on a mu-referenced typical value was transformed, which
  # hid the theta from saem's mu-referenced regression (OFV 253 against 122).
  # saem now keeps it in the closed-form M-step and holds it inside its bounds.
  .d <- nlmixr2data::theo_sd
  .base <- function() {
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
      linCmt() ~ add(add.sd)
    })
  }
  .ctl <- saemControl(nBurn = 60, nEm = 60, seed = 99, print = 0, covMethod = "", calcTables = FALSE)
  .fit <- function(ui) {
    suppressMessages(suppressWarnings(nlmixr2(ui, .d, est = "saem", control = .ctl)))
  }

  test_that("a bounded mu-referenced typical value is not transformed", {
    .ui <- rxode2::rxode2(.base) |> ini(tka = c(0, 0.45, Inf), tcl = c(-Inf, 1, 5))
    expect_setequal(.saemLambda1BoundNames(.ui), c("tka", "tcl"))
    expect_length(.getBoundedParams(.ui, "saem", saemControl()), 0L)
  })

  test_that("far bounds give the unbounded fit, an active bound is held", {
    .f0 <- .fit(rxode2::rxode2(.base))
    .th <- .f0$theta
    for (.b in list(
      list(tka = c(0, 0.45, Inf), tcl = c(0, 1, Inf), tv = c(0, 3.45, Inf)),
      list(tka = c(-Inf, 0.45, 5), tcl = c(-Inf, 1, 5), tv = c(-Inf, 3.45, 9)),
      list(tka = c(0, 0.45, 5), tcl = c(0, 1, 5), tv = c(0, 3.45, 9))
    )) {
      .f <- .fit(do.call(ini, c(list(rxode2::rxode2(.base)), .b)))
      expect_equal(unname(.f$theta[c("tka", "tcl", "tv")]), unname(.th[c("tka", "tcl", "tv")]), tolerance = 0.05)
      expect_lt(.f$objf, .f0$objf + 3)
    }
    .fa <- .fit(rxode2::rxode2(.base) |> ini(tka = c(0.8, 0.9, 5)))
    expect_equal(unname(.fa$theta["tka"]), 0.8, tolerance = 1e-6)
  })
})
