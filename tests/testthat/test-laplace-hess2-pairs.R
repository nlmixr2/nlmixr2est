# The second-order inner model of an ll() / est = "laplace" fit integrates each pair of etas once (i <= j): its Hessian
# columns against central differences of its own first-order columns, also with an eta in a dosing modifier (whose
# second-order jumps address the pairs).
nmTest({
  test_that("the second-order inner model keeps one state per pair and gives the exact inner Hessian", {
    skip_on_cran()
    skip_if_not("symmetric" %in% names(formals(rxode2::.rxSens)))
    .mod <- function(line) {
      .f <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          tf <- 0.1
          eta.ka ~ 0.2
          eta.cl ~ 0.3
          eta.f ~ 0.1
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d/dt(depot) <- -ka * depot
          LINE
          d/dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          ll(err) ~ -log(add.sd) - 0.5 * ((DV - cp) / add.sd)^2
        })
      }
      body(.f) <- do.call(substitute, list(body(.f), list(LINE = line)))
      .f
    }
    .par <- c(0.45, 1, 3.45, 0.1, 0.7, 0.2, -0.1, 0.15)
    names(.par) <- c(paste0("THETA[", 1:5, "]"), paste0("ETA[", 1:3, "]"))
    .ev <- data.frame(
      ID = 1,
      TIME = c(0, 0.6, 1, 2, 4, 12, 13, 15, 24),
      EVID = c(1, 0, 0, 0, 0, 1, 0, 0, 0),
      AMT = c(320, 0, 0, 0, 0, 320, 0, 0, 0),
      CMT = 1,
      DV = c(0, 3, 6, 8, 7, 0, 9, 10, 5)
    )
    .lines <- list(
      quote(v <- v * exp(tf + eta.f)),
      quote(f(depot) <- exp(tf + eta.f)),
      quote(alag(depot) <- exp(tf + eta.f - 1))
    )
    for (.l in .lines) {
      .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.mod(.l)))
      assign("control", foceiControl(fast = TRUE, sensPrune = FALSE, print = 0L), envir = .ui)
      .h <- suppressMessages(.ui$foceiModel)$innerHess2
      # 2 states: themselves, 3 etas, 6 pairs (9 ordered ones)
      expect_length(rxode2::rxState(.h), 2 * (1 + 3 + 6))
      .s <- function(.p) rxode2::rxSolve(.h, .p, .ev, atol = 1e-11, rtol = 1e-11, returnType = "data.frame")
      .g <- paste0("rx__sens_rx_pred__BY_ETA_", 1:3, "___")
      .s0 <- .s(.par)
      for (.j in 1:3) {
        .d <- replace(numeric(8), 5 + .j, 1e-4)
        .fd <- colSums(.s(.par + .d)[.g] - .s(.par - .d)[.g]) / 2e-4
        .ex <- vapply(seq_len(.j), function(.i) sum(.s0[[sprintf("rx__d2pred_%d_%d__", .i, .j)]]), 0)
        expect_equal(.ex, unname(.fd[seq_len(.j)]), tolerance = 1e-6)
      }
    }
  })
})
