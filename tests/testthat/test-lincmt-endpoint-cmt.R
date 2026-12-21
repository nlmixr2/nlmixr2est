test_that("an endpoint CMT that collides with a linCmt() peripheral is renumbered", {
  .state <- c("depot", "central", "peripheral1", "rx__sens_central_BY_p1", "rx__sens_depot_BY_ka")
  .model <- list(state = .state, stateExtra = c("cp", "e2"))
  .predDf <- data.frame(cond = c("cp", "e2"), cmt = 3:4)
  # e2 (4) is past the three compartments, so the solve reports it as 4 + 2 sensitivities
  expect_equal(.endpointSolveCmt(.predDf, .state), c(3L, 6L))
  .df <- data.frame(CMT = c(1L, 3L, 3L, 6L), evid = c(1L, 1L, 0L, 2L))
  # the dose rows keep their compartment
  expect_equal(.residEndpointCmt(.df, .predDf, .model)$CMT, c(1L, 3L, 6L, 7L))
  # without an evid column every row is an observation
  expect_equal(.residEndpointCmt(data.frame(CMT = c(3L, 6L)), .predDf, .model)$CMT, 6:7)
  # addDosing adds a cmt column with the dose records' compartment only
  .df <- data.frame(cmt = c(1L, NA, NA), CMT = c(1L, 3L, 6L), evid = c(1L, 0L, 0L))
  .new <- .residEndpointCmt(.df, .predDf, .model)
  expect_equal(.new$cmt, .df$cmt)
  expect_equal(.new$CMT, c(1L, 6L, 7L))

  # with two peripherals both endpoints collide and neither is shifted
  .three <- list(state = append(.state, "peripheral2", 3), stateExtra = c("cp", "e2"))
  expect_equal(.endpointSolveCmt(.predDf, .three$state), 3:4)
  expect_equal(.residEndpointCmt(data.frame(CMT = 3:4), .predDf, .three)$CMT, 7:8)

  # endpoints numbered after every compartment, and models with ODE states, are unchanged
  .one <- list(state = .state[-3], stateExtra = c("cp", "e2"))
  .df <- data.frame(CMT = 5:6)
  expect_identical(.residEndpointCmt(.df, .predDf, .one), .df)
  .ode <- list(state = c("depot", "central", "R"), stateExtra = c("cp", "e2"))
  .df <- data.frame(CMT = 3:4)
  expect_identical(.residEndpointCmt(.df, .predDf, .ode), .df)
})

test_that("npag/npb look for an endpoint where the inner solve reports it", {
  .predDf <- data.frame(cond = c("cp", "e2"), var = c("cp", "e2"), cmt = 3:4)
  .extra <- c("cp", "e2")
  .inner <- list(state = c("depot", "central", "peripheral1", "rx__sens_central_BY_p1"), stateExtra = .extra)
  expect_equal(.npEndpointCmt(.predDf, .inner), c(3L, 5L))
  .inner$state <- c("depot", "central", "rx__sens_central_BY_p1")
  expect_equal(.npEndpointCmt(.predDf, .inner), 4:5)
  .inner$state <- c("depot", "center", "rx__sens_depot_BY_ETA_1___")
  expect_equal(.npEndpointCmt(.predDf, .inner), 4:5)
})

nmTest({
  .fitLinCmt2 <- function(
    oral,
    table = tableControl(),
    est = "focei",
    control = foceiControl(print = 0, maxOuterIterations = 0, covMethod = "")
  ) {
    .model <- function() {
      ini({
        tka <- log(1)
        tcl <- log(3)
        tv <- log(20)
        tq <- log(2)
        tvp <- log(30)
        eta.cl ~ 0.1
        prop.sd <- 0.1
        add.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        q <- exp(tq)
        vp <- exp(tvp)
        cp <- linCmt()
        cp ~ prop(prop.sd)
        e2 <- 2 * cp
        e2 ~ add(add.sd)
      })
    }
    if (!oral) {
      .model <- suppressMessages(rxode2::model(.model, -ka))
    }
    .obs <- expand.grid(cmt = c("cp", "e2"), time = c(1, 2, 4, 8, 12, 24), id = 1:3)
    .conc <- 3 * exp(-0.1 * .obs$time)
    .data <- rbind(
      data.frame(id = 1:3, time = 0, dv = NA, cmt = if (oral) "depot" else "central", amt = 100, evid = 1),
      data.frame(
        id = .obs$id,
        time = .obs$time,
        dv = ifelse(.obs$cmt == "e2", 2, 1) * .conc,
        cmt = as.character(.obs$cmt),
        amt = NA,
        evid = 0
      )
    )
    .data <- .data[order(.data$id, .data$time, -.data$evid), ]
    .fit <- .nlmixr(
      .model,
      .data,
      est = est,
      control = control,
      table = table
    )
    list(fit = .fit, cmt = .data$cmt[.data$evid == 0])
  }

  test_that("a 2-compartment linCmt() fit labels each row with its endpoint (#2343)", {
    for (.oral in c(TRUE, FALSE)) {
      for (.cwres in c(TRUE, FALSE)) {
        .r <- .fitLinCmt2(.oral, tableControl(cwres = .cwres))
        # the collision this guards against is there: the first endpoint is
        # numbered as peripheral1 is
        .m <- .r$fit$predOnlyModel
        expect_equal(.m$state[.r$fit$ui$predDf$cmt[1]], "peripheral1")
        expect_equal(as.character(.r$fit$CMT), .r$cmt)
        # the label goes with the endpoint's prediction
        .e2 <- .r$fit$CMT == "e2"
        expect_equal(.r$fit$IPRED[.e2], 2 * .r$fit$IPRED[!.e2])
      }
    }
  })

  test_that("npag matches every observation of a 2-compartment linCmt() fit to its endpoint", {
    .r <- .fitLinCmt2(
      TRUE,
      est = "npag",
      control = npagControl(print = 0, points = 50L, cycles = 3L, gammaOptimize = TRUE)
    )
    expect_equal(.r$fit$control$npEndpointCmt[1], 3L)
    expect_false(any(grepl("match no endpoint", .r$fit$runInfo)))
    expect_equal(as.character(.r$fit$CMT), .r$cmt)
  })
})
