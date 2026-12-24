# The inner exact Hessian and the full second-order outer grid solve each unordered sensitivity pair once;
# mocking .foceiSymDoseOk() gives the full ordered grid of the inner Hessian to compare with.
nmTest({
  .shDose <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- 0.5
      tlag <- -1
      lsd <- -0.3
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.f ~ 0.1
      eta.lag ~ 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center
      f(depot) <- 1 / (1 + exp(-(tf + eta.f)))
      alag(depot) <- exp(tlag + eta.lag)
      cp <- center / v
      ll(err) ~ -lsd - 0.5 * ((DV - cp) / exp(lsd))^2
    })
  }
  .shMtime <- function() {
    ini({
      tcl <- 1
      tv <- 3.45
      tsw <- 1
      lsd <- -0.3
      eta.cl ~ 0.3
      eta.v ~ 0.1
      eta.sw ~ 0.1
    })
    model({
      mtime(t1) <- exp(tsw + eta.sw)
      cl <- exp(tcl + eta.cl) * (1 + (t >= t1))
      v <- exp(tv + eta.v)
      d / dt(depot) <- -depot
      d / dt(center) <- depot - cl / v * center
      cp <- center / v
      ll(err) ~ -lsd - 0.5 * ((DV - cp) / exp(lsd))^2
    })
  }
  # doses, a steady-state dose, replace, multiply and a compartment turn-off
  .shEv <- list(
    dose = rxode2::et(amt = 320, cmt = "depot", ii = 12, addl = 2),
    ss = rxode2::et(amt = 320, cmt = "depot", ii = 12, ss = 1),
    replace = rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(amt = 50, cmt = "center", time = 3, evid = 5),
    multiply = rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(amt = 0.5, cmt = "center", time = 3, evid = 6),
    off = rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(amt = 1, cmt = "-depot", time = 3, evid = 2)
  )
  .shModel <- function(.m, .data) {
    .ui <- rxode2::rxUiDecompress(rxode2::rxode2(.m))
    assign("control", laplaceControl(fast = TRUE, dropZeroSens = .data), envir = .ui)
    .e <- suppressMessages(rxUiGet.foceEnv(list(.ui)))
    rxode2::rxode2(.e$..innerHess2, eventSens = "jump")
  }
  .shSolve <- function(.mod, .ev) {
    .p <- rxode2::rxModelVars(.mod)$params
    .v <- setNames(rep(0.1, length(.p)), .p)
    .v[.p == "THETA[1]"] <- 0.45
    .v[.p == "THETA[2]"] <- 1
    .v[.p == "THETA[3]"] <- 1
    .s <- rxode2::rxSolve(
      .mod,
      .v,
      .ev |> rxode2::et(c(0.5, 1, 2, 4, 8, 12, 16)),
      atol = 1e-12,
      rtol = 1e-12,
      returnType = "data.frame"
    )
    .s[, grep("^rx__d2pred_", names(.s)), drop = FALSE]
  }

  test_that("the symmetric inner Hessian equals the full grid across dosing events", {
    skip_if_not_installed("symengine")
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    for (.m in list(.shDose, .shMtime)) {
      # replace / multiply / turn-off records are fit unpruned
      for (.prune in c(TRUE, FALSE)) {
        .sym <- .shModel(.m, .prune)
        .full <- testthat::with_mocked_bindings(.shModel(.m, .prune), .foceiSymDoseOk = function() FALSE)
        expect_lt(length(rxode2::rxState(.sym)), length(rxode2::rxState(.full)))
        for (.n in names(.shEv)) {
          if (.prune && .n %in% c("replace", "multiply", "off")) {
            next
          }
          expect_equal(.shSolve(.sym, .shEv[[.n]]), .shSolve(.full, .shEv[[.n]]), tolerance = 1e-9, info = .n)
        }
      }
    }
  })

  test_that("the full second-order outer grid of a dosed model stores each pair once", {
    skip_if_not_installed("symengine")
    skip_if_not(.foceiSymDoseOk(), "rxode2 without symmetric dose sensitivities")
    .m <- function() {
      ini({
        tcl <- 1
        tv <- 3.45
        tdur <- 0.7
        eta.cl ~ 0.3
        eta.v ~ 0.1
        eta.dur ~ 0.1
        add.sd <- 0.7
      })
      model({
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d / dt(center) <- -cl / v * center
        dur(center) <- exp(tdur + eta.dur)
        cp <- center / v
        cp ~ add(add.sd)
      })
    }
    .build <- function(.sym) {
      .ui <- suppressWarnings(nlmixr2(.m))
      suppressMessages(suppressWarnings(
        .foceiAnalyticAugModelDirs(.ui, .foceiOuterDirs(.ui)$dirs, sym = .sym)
      ))
    }
    .a <- .build(TRUE)
    .b <- .build(FALSE)
    expect_lt(length(rxode2::rxState(.a$augMod)), length(rxode2::rxState(.b$augMod)))
    .cols <- function(.am) {
      .p <- rxode2::rxModelVars(.am$augMod)$params
      .v <- setNames(rep(0.4, length(.p)), .p)
      .v[grepl("^ETA_", .p)] <- 0.1
      .s <- rxode2::rxSolve(
        .am$augMod,
        .v,
        rxode2::et(amt = 320, rate = -2, cmt = "center") |> rxode2::et(c(0.5, 1, 2, 4, 8, 12)),
        atol = 1e-12,
        rtol = 1e-12,
        returnType = "data.frame"
      )
      .s[, grep("^rx_(f|rvar)[12]_", names(.s)), drop = FALSE]
    }
    .x <- .cols(.a)
    .y <- .cols(.b)
    expect_equal(.x, .y[names(.x)], tolerance = 1e-9)
  })
})
