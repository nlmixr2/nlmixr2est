# The symbolic second-order (and outer) model of linCmt() has no derivative of a dose parameter that
# linCmtB() does not take: it reads 0 there, where an rxode2lincmt without that second derivative read NA
# and fell back. .foceiLinCmtNoSecondOrder() is the one answer for every route.

.dose2Model <- function(dose, linear = TRUE) {
  .lines <- c(
    "ka <- exp(tka + eta.ka)",
    "cl <- exp(tcl)",
    "v <- exp(tv + eta.v)",
    if (!linear) {
      c(
        "d/dt(depot) <- -ka * depot",
        "d/dt(central) <- ka * depot - cl / v * central"
      )
    },
    dose,
    if (linear) "cp <- linCmt()" else "cp <- central / v",
    "cp ~ add(add.sd) + prop(prop.sd)"
  )
  eval(parse(
    text = paste0(
      "function() {\n ini({\n tka <- log(1.2); tcl <- log(4.2); tv <- log(38); tlag <- log(0.55)\n",
      " add.sd <- 0.1; prop.sd <- 0.15\n eta.ka ~ 0.04; eta.v ~ 0.04\n",
      if (any(grepl("eta.d", dose, fixed = TRUE))) " eta.d ~ 0.04\n",
      " })\n model({\n",
      paste(.lines, collapse = "\n"),
      "\n })\n}"
    )
  ))
}

test_that("an estimated dose parameter of linCmt() has no symbolic second order", {
  skip_if_not_installed("rxode2lincmt")
  .blind <- function(dose) {
    .foceiLinCmtNoSecondOrder(rxode2::rxode2(.dose2Model(dose)))
  }
  for (.p in c("eta.d", "0")) {
    for (.d in c("f(depot)", "rate(depot)", "dur(depot)")) {
      expect_true(
        .blind(paste0(.d, " <- exp(tlag + ", .p, ")")),
        info = paste(.d, .p)
      )
    }
    # a lag that is constant within a subject has a derivative when rxode2 carries it
    expect_equal(
      .blind(paste0("alag(depot) <- exp(tlag + ", .p, ")")),
      !.foceiLinCmtHasSecondOrder() || !.foceiLinCmtHasLagChain(),
      info = paste("alag", .p)
    )
  }
})

test_that("every spelling of time in a lag counts as a change within a subject", {
  skip_if_not_installed("rxode2lincmt")
  # as an rxode2 that differentiates the lag, where the spelling decides
  local_mocked_bindings(.foceiLinCmtHasLagChain = function() TRUE)
  .why <- function(dose) .foceiLinCmtLag(rxode2::rxode2(.dose2Model(dose)))$why
  expect_null(.why("alag(depot) <- exp(tlag + eta.d)"))
  for (.t in c("t", "time", "Time", "TIME", "tIME")) {
    expect_match(
      .why(paste0("alag(depot) <- exp(tlag + eta.d) * (1 + ", .t, " / 100)")),
      "may change within a subject",
      info = .t
    )
  }
})

test_that("Laplace with fast = TRUE and an estimated lag has the objective of the ODE model", {
  skip_on_cran()
  skip_if_not_installed("rxode2lincmt")
  .obs <- c(0.25, 0.75, 1.5, 3, 5, 8, 11.5)
  .d <- do.call(
    rbind,
    lapply(1:2, function(i) {
      .t <- pmax(.obs - 0.55, 0)
      .dv <- 100 / 38 * 1.2 / (1.2 - 0.11) * (exp(-0.11 * .t) - exp(-1.2 * .t))
      rbind(
        data.frame(ID = i, TIME = 0, EVID = 1, AMT = 100, CMT = 1, DV = NA),
        data.frame(
          ID = i,
          TIME = .obs,
          EVID = 0,
          AMT = 0,
          CMT = 2,
          DV = .dv * (1 + 0.1 * sin(i + seq_along(.obs))) + 0.05
        )
      )
    })
  )
  .obj <- function(linear) {
    .fit <- suppressWarnings(suppressMessages(nlmixr2(
      .dose2Model("alag(depot) <- exp(tlag + eta.d)", linear),
      .d,
      "laplace",
      control = laplaceControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        maxOuterIterations = 0L,
        maxInnerIterations = 1000L
      )
    )))
    sum(.fit$etaObf$OBJI)
  }
  expect_equal(.obj(TRUE), .obj(FALSE), tolerance = 1e-3)
})
