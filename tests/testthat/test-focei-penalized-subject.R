nmTest({
  # subject 3 is far too stiff for dop853 within maxsteps; the others are not
  .d <- do.call(
    rbind,
    lapply(1:4, function(i) {
      .t <- c(0.5, 1, 2, 4, 8, 12)
      data.frame(
        ID = i,
        TIME = c(0, .t),
        AMT = c(100, 0 * .t),
        EVID = c(1L, 0L * .t),
        DV = c(0, 3 * exp(-0.1 * .t) * (1 + 0.05 * i)),
        ke0 = if (i == 3L) 1e6 else 1
      )
    })
  )
  .m <- function() {
    ini({
      tcl <- log(3)
      tv <- log(30)
      eta.cl ~ 0.1
      add.sd <- 0.5
    })
    model({
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      d/dt(center) <- -cl / v * center
      d/dt(ce) <- ke0 * (center / v - ce)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  .fit <- function(data) {
    suppressMessages(suppressWarnings(nlmixr2(
      .m,
      data,
      "focei",
      foceiControl(
        print = 0,
        covMethod = "",
        maxOuterIterations = 0L,
        rxControl = rxode2::rxControl(method = "dop853", maxsteps = 500L)
      )
    )))
  }

  test_that("runInfo names the subject the objective has no likelihood for", {
    .f <- .fit(.d)
    .msg <- grep("badSolveObjfAdj", .f$runInfo, value = TRUE)
    expect_length(.msg, 1L)
    expect_match(.msg, "1 subject(s) at the final estimates (ID 3)", fixed = TRUE)
    expect_identical(.f$env$penalSubj, 3L)
  })

  test_that("nothing is said when every subject solves", {
    .f <- .fit(.d[.d$ID != 3, ])
    expect_length(grep("badSolveObjfAdj", .f$runInfo), 0L)
    expect_length(.f$env$penalSubj, 0L)
  })

  # a fast equilibration that liblsoda cannot finish within 42 steps once eta moves away from 0
  test_that("runInfo names the subjects evaluated at eta = 0 because their inner problem failed", {
    .stiff <- function() {
      ini({
        tka <- log(1.5)
        tcl <- log(2.7)
        tv <- log(31.5)
        eta.cl ~ 0.3
        eta.v ~ 0.1
        add.sd <- 0.7
        prop.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        ke0 <- 2000
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        d/dt(ce) <- ke0 * (center / v - ce)
        ce ~ add(add.sd) + prop(prop.sd)
      })
    }
    .ts <- c(0.25, 0.5, 1, 2, 4, 6, 8, 12.5, 14, 16, 20, 24)
    .s <- do.call(
      rbind,
      lapply(1:8, function(i) {
        rbind(
          data.frame(ID = i, TIME = c(0, 12), AMT = 320 * (1 + 0.02 * i), EVID = 1L, CMT = "depot", DV = 0),
          data.frame(ID = i, TIME = .ts, AMT = 0, EVID = 0L, CMT = "depot", DV = 4 * exp(-0.1 * .ts) * (1 + 0.05 * i))
        )
      })
    )
    .f <- suppressMessages(suppressWarnings(nlmixr2(
      .stiff,
      .s[order(.s$ID, .s$TIME, -.s$EVID), ],
      "focei",
      foceiControl(
        print = 0,
        covMethod = "",
        maxOuterIterations = 0L,
        maxInnerIterations = 300L,
        fast = TRUE,
        etaPolish = "none",
        sigdig = 3,
        rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-5, rtol = 1e-5, maxsteps = 42L, cores = 1L)
      )
    )))
    .bad <- .f$env$etaFailSubj
    expect_gt(length(.bad), 0L)
    expect_true(all(.f$eta[.bad, -1] == 0))
    expect_match(
      grep("the inner problem failed", .f$runInfo, value = TRUE),
      paste0("(ID ", paste(.bad, collapse = ", "), ")"),
      fixed = TRUE
    )
  })
})
