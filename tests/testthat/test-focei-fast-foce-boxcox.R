nmTest({
  # #2060: a "nonmem" FOCE fit whose variance does not depend on the prediction (additive error on a
  # fixed boxCox scale) took no objective-Lagrangian multiplier, so with etaPolish = "none" its objective
  # carried the first-order mode error the analytic gradient does not, and the two disagreed.
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      lam <- fix(0.5)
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
      cp ~ add(add.sd) + boxCox(lam)
    })
  }
  .d <- nlmixr2data::theo_sd
  .d <- .d[!(.d$EVID == 0 & .d$TIME == 0), ]
  .ctl <- function(interaction, adj) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      interaction = interaction,
      maxOuterIterations = 0L,
      etaPolish = "none",
      rxControl = rxode2::rxControl(rtol = 1e-10, atol = 1e-10)
    )
  }
  .fit <- function(ui, interaction, adj) {
    suppressMessages(suppressWarnings(nlmixr2(ui, .d, "focei", .ctl(interaction, adj))))
  }

  for (.adj in c(FALSE, TRUE)) {
    test_that(
      paste0(
        "fast FOCE with a fixed boxCox: the analytic gradient matches central differences (adjointGrad = ",
        .adj,
        ")"
      ),
      {
        skip_on_cran()
        if (.adj) {
          skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
        }
        .ui <- nlmixr2(.mod)
        .foce <- .fit(.ui, FALSE, .adj)
        .focei <- .fit(.ui, TRUE, .adj)
        if (.adj) {
          # the adjoint route ran: a declined fit says so and is refit without it
          expect_false(any(grepl("adjointGrad:", .foce$runInfo, fixed = TRUE)))
          expect_true(isTRUE(.foce$control$adjointGrad))
        }
        # R is constant on the transformed scale, so FOCE and FOCEI are the same objective
        expect_equal(.foce$objf, .focei$objf, tolerance = 1e-6)
        .g <- .foceiGradDirect(.foce)
        expect_false(is.null(.g))
        .th <- c("tka", "tcl", "tv")
        .h <- 1e-4
        .cd <- vapply(
          .th,
          function(nm) {
            .v <- .ui$iniDf$est[.ui$iniDf$name == nm]
            .at <- function(x) {
              suppressMessages(do.call(rxode2::ini, c(list(.ui), stats::setNames(list(x), nm))))
            }
            (.fit(.at(.v + .h), FALSE, .adj)$objf - .fit(.at(.v - .h), FALSE, .adj)$objf) / (2 * .h)
          },
          numeric(1)
        )
        expect_equal(unname(.g[.th]), unname(.cd), tolerance = 1e-4)
      }
    )
  }
})
