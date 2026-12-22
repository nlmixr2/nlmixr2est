nmTest({
  # The theta-sensitivity columns (est = "impmap"/"advi") leave out a term of an ll() row that rxode2's
  # protected arithmetic freezes, and keep the terms beside it (#2253).
  .mod <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tlh <- -1.2
      eta.cl ~ 0.2
    })
    model({
      cl <- exp(tcl + eta.cl)
      d / dt(depot) <- -exp(tka) * depot
      d / dt(center) <- exp(tka) * depot - cl / exp(tv) * center
      haz <- exp(tlh) * center / exp(tv) * ON
      d / dt(cumhaz) <- haz
      ll(err) ~ DV * log(haz) - cumhaz
    })
  }
  # the same log-density with the frozen log() written as the constant it is
  .ref <- eval(parse(
    text = sub(
      "DV * log(haz)",
      "DV * (log(haz + FZ) - 36.04365338911715 * FZ)",
      paste(deparse(.mod), collapse = "\n"),
      fixed = TRUE
    )
  ))
  .dat <- nlmixr2data::theo_sd
  .dat <- .dat[.dat$ID <= 6, ]
  .i <- seq_len(nrow(.dat))
  # events (DV = 1) at zero hazard: the switch is off, or no drug yet
  .dat$ON <- as.integer(.i %% 4 != 0)
  .dat$DV <- as.integer(.dat$EVID == 0 & .i %% 2 == 0)
  .dat$FZ <- as.integer(.dat$ON == 0 | .dat$TIME == 0)
  .col <- paste0("rx__sens_rx_pred__BY_THETA_", c(1L, 3L, 4L), "___")

  test_that("the theta-sensitivity model leaves out a frozen term beside a moving one", {
    skip_on_cran()
    .sens <- function(m) {
      .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(m))
      .s <- suppressMessages(.impmapThetaSensModel(.ui))
      .p <- c("THETA[1]" = 0.45, "THETA[2]" = 1, "THETA[3]" = 3.45, "THETA[4]" = -1.2, "ETA[1]" = 0.1)
      as.data.frame(rxode2::rxSolve(.s, .p, .dat, returnType = "data.frame", atol = 1e-10, rtol = 1e-10))[
        c("rx_pred_", .col)
      ]
    }
    .a <- .sens(.mod)
    .b <- .sens(.ref)
    expect_gt(sum(.dat$DV * .dat$FZ), 0)
    expect_true(all(colSums(abs(.a)) > 0))
    expect_equal(.a, .b, tolerance = 1e-6)
  })

  test_that("so does it for a lag()ged variable", {
    skip_on_cran()
    .txt <- function(term) {
      eval(parse(
        text = sprintf(
          "function() {
            ini({
              tl <- 0.5
              tb <- -1
              eta.l ~ 0.2
            })
            model({
              haz <- exp(tl + eta.l + tb * WT / 70) * ON
              w <- %s - exp(tb)
              ll(err) ~ w - exp(tl + eta.l) + 0.3 * lag0(w, 1)
            })
          }",
          term
        )
      ))
    }
    .sens <- function(m) {
      .ui <- rxode2::rxUiDecompress(rxode2::assertRxUi(m))
      .s <- suppressMessages(.impmapThetaSensModel(.ui))
      .d <- .dat[.dat$EVID == 0, ]
      .d$FZ <- 1L - .d$ON
      .r <- rxode2::rxSolve(.s, c("THETA[1]" = 0.5, "THETA[2]" = -1, "ETA[1]" = 0.1), .d, returnType = "data.frame")
      .r[startsWith(names(.r), "rx__sens_rx_pred__BY_THETA_")]
    }
    .a <- .sens(.txt("DV * log(haz)"))
    expect_true(ncol(.a) > 0L && any(.a != 0))
    expect_equal(.a, .sens(.txt("DV * (log(haz + FZ) - 36.04365338911715 * FZ)")), tolerance = 1e-8)
  })

  test_that("impmap M-steps are those of the protected log-density, with separate and combined sensitivities", {
    skip_on_cran()
    for (.cs in c(FALSE, TRUE)) {
      .ctl <- impmapControl(print = 0L, covMethod = "", calcTables = FALSE, combSens = .cs, nIter = 5L, seed = 42L)
      .th <- lapply(list(.mod, .ref), function(m) {
        suppressMessages(suppressWarnings(nlmixr2(m, .dat, "impmap", .ctl)))$theta
      })
      expect_false(isTRUE(all.equal(unname(.th[[2]]), c(0.45, 1, 3.45, -1.2), tolerance = 1e-3)))
      expect_equal(.th[[1]], .th[[2]], tolerance = 1e-2, info = paste("combSens =", .cs))
    }
  })
})
