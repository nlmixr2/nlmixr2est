.modelAverageFits <- local({
  .fits <- NULL
  function() {
    if (is.null(.fits)) {
      ode <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          eta.ka ~ 0.6
          eta.cl ~ 0.3
          add.sd <- 0.7
        })
        model({
          ka <- exp(tka + eta.ka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          d / dt(depot) <- -ka * depot
          d / dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          cp ~ add(add.sd)
        })
      }
      lin <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          eta.cl ~ 0.3
          prop.sd <- 0.1
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv)
          linCmt() ~ prop(prop.sd)
        })
      }
      d <- nlmixr2data::theo_sd
      ctl <- foceiControl(print = 0)
      .fits <<- list(
        ode = suppressMessages(nlmixr2(ode, d, est = "focei", control = ctl)),
        lin = suppressMessages(nlmixr2(lin, d, est = "focei", control = ctl))
      )
    }
    .fits
  }
})

test_that("nlmixr2ModelAverageModel switches between the candidate models", {
  skip_on_cran()
  fits <- .modelAverageFits()
  expect_message(m <- nlmixr2ModelAverageModel(fits), "dose by compartment name")
  expect_s3_class(m, "nlmixr2ModelAverageModel")
  expect_identical(m$modelNames, c("ode", "lin"))
  expect_equal(m$theta[["tcl_m1"]], fits$ode$theta[["tcl"]])
  expect_equal(m$theta[["tcl_m2"]], fits$lin$theta[["tcl"]])
  expect_identical(rownames(m$omega), c("eta.ka_m1", "eta.cl_m1", "eta.cl_m2"))
  expect_equal(m$omega["eta.cl_m2", "eta.cl_m2"], fits$lin$omega[["eta.cl", "eta.cl"]])
  expect_equal(m$omega["eta.ka_m1", "eta.cl_m2"], 0)
  expect_true(all(c("nlmixr2Model", rownames(m$sigma)) %in% rxode2::rxModelVars(m$model)$params))

  ev <- rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(c(0.5, 1, 2, 4, 8, 24))
  zero <- c(
    stats::setNames(rep(0, nrow(m$omega)), rownames(m$omega)),
    stats::setNames(rep(0, nrow(m$sigma)), rownames(m$sigma))
  )
  for (k in 1:2) {
    s <- rxode2::rxSolve(m$model, ev, params = c(m$theta, zero, nlmixr2Model = k), returnType = "data.frame")
    ref <- rxode2::rxSolve(rxode2::zeroRe(fits[[k]]$finalUi), ev, returnType = "data.frame")
    expect_equal(s$ipredSim, ref$ipredSim, tolerance = 1e-4)
    expect_equal(s$sim, s$ipredSim)
    expect_true(all(s$rx_model_ == k))
  }
  expect_error(nlmixr2ModelAverageModel(list(fits$ode, as.data.frame(fits$lin))), "model 2 is not")
  expect_error(nlmixr2ModelAverageModel(fits["ode"]), "two or more")
  # duplicate labels are made unique
  md <- suppressMessages(nlmixr2ModelAverageModel(list(pk = fits$ode, pk = fits$lin)))
  expect_identical(md$modelNames, c("pk", "pk.1"))
  # a renamed parameter never takes a name already in use
  p <- .modelAverageModelPart(fits$ode, 1, used = c("tcl_m1", "tcl_m1_"))
  expect_true("tcl_m1__" %in% names(p$theta))
  expect_true("tcl_m1__" %in% p$params)
  expect_true("tka_m1" %in% names(p$theta))
})

test_that(".modelAverageBlockDiag stacks blocks and drops repeated names on request", {
  a <- matrix(c(1, 0.5, 0.5, 2), 2, dimnames = list(c("a", "b"), c("a", "b")))
  b <- matrix(3, 1, 1, dimnames = list("c", "c"))
  r <- .modelAverageBlockDiag(list(a, NULL, b))
  expect_identical(rownames(r), c("a", "b", "c"))
  expect_equal(r[1:2, 1:2], a)
  expect_equal(r["c", c("a", "b", "c")], c(a = 0, b = 0, c = 3))
  e <- diag(1, 1, 1)
  dimnames(e) <- list("rxerr.cp", "rxerr.cp")
  expect_identical(rownames(.modelAverageBlockDiag(list(e, e), unique = TRUE)), "rxerr.cp")
  expect_null(.modelAverageBlockDiag(list(NULL)))
})

test_that("nlmixr2ModelAverageSim simulates each subject under its selected model", {
  skip_on_cran()
  fits <- .modelAverageFits()
  ev <- rxode2::et(amt = 320, cmt = "depot") |> rxode2::et(c(0.5, 1, 2, 4, 8, 24))
  s <- suppressMessages(nlmixr2ModelAverageSim(fits, ev, weights = c(1, 3), nSub = 200, seed = 7))
  expect_true(all(c("sim.id", "time", "model", "pred", "ipred", "sim") %in% names(s)))
  expect_identical(levels(s$model), c("ode", "lin"))
  expect_equal(attr(s, "weights"), c(ode = 0.25, lin = 0.75))
  # one model per subject
  expect_true(all(tapply(as.integer(s$model), s$sim.id, function(x) length(unique(x))) == 1L))
  frac <- mean(s$model[!duplicated(s$sim.id)] == "lin")
  expect_gt(frac, 0.6)
  expect_lt(frac, 0.9)
  # pred is the selected model with every ETA at zero
  for (k in names(fits)) {
    ref <- rxode2::rxSolve(rxode2::zeroRe(fits[[k]]$finalUi), ev, returnType = "data.frame")
    sk <- s[s$model == k, ]
    expect_equal(sk$pred, rep(ref$ipredSim, length(unique(sk$sim.id))), tolerance = 1e-4)
  }
  # ipred is the selected branch's own prediction
  expect_equal(s$ipred[s$model == "ode"], s$cp[s$model == "ode"])
  expect_equal(s$ipred[s$model == "lin"], s$rxLinCmtOde[s$model == "lin"])
  expect_false(isTRUE(all.equal(s$ipred, s$pred)))
  expect_false(isTRUE(all.equal(s$sim, s$ipred)))

  s2 <- suppressMessages(nlmixr2ModelAverageSim(fits, ev, weights = c(1, 3), nSub = 200, seed = 7))
  expect_identical(s, s2)
  # model selection draws from threefry, never R's own RNG (checked before rxWithSeed restores it)
  rngSame <- rxode2::rxWithSeed(11, rxseed = 11, code = {
    rng0 <- get0(".Random.seed", envir = globalenv())
    suppressMessages(nlmixr2ModelAverageSim(fits, ev, weights = c(1, 3), nSub = 20))
    identical(get0(".Random.seed", envir = globalenv()), rng0)
  })
  expect_true(rngSame)
  s0 <- suppressMessages(nlmixr2ModelAverageSim(fits, ev, weights = c(0, 1), nSub = 5, seed = 1))
  expect_true(all(s0$model == "lin"))

  sa <- suppressMessages(nlmixr2ModelAverageSim(fits, ev, nSub = 2, seed = 1))
  w <- exp(-0.5 * (c(AIC(fits$ode), AIC(fits$lin)) - min(AIC(fits$ode), AIC(fits$lin))))
  expect_equal(unname(attr(sa, "weights")), w / sum(w))

  # an event table with IDs simulates one subject per ID and keeps them
  ev2 <- rxode2::et(amt = 320, cmt = "depot", id = c(5, 9, 11)) |> rxode2::et(c(1, 4))
  m <- suppressMessages(nlmixr2ModelAverageModel(fits))
  s3 <- nlmixr2ModelAverageSim(m, ev2, weights = c(1, 1), seed = 2)
  expect_setequal(unique(s3$id), c(5, 9, 11))
  expect_false("rx_model_" %in% names(s3))
  # a dose-only subject has no rows; the others keep their own model
  ev3 <- rbind(as.data.frame(ev2), data.frame(id = 7, time = 0, amt = 320, cmt = "depot", evid = 1))
  s4 <- nlmixr2ModelAverageSim(m, ev3[, c("id", "time", "amt", "cmt", "evid")], weights = c(1, 1), seed = 4)
  expect_false(7 %in% s4$id)
  expect_equal(s4$ipred[s4$model == "ode"], s4$cp[s4$model == "ode"])
  expect_equal(s4$ipred[s4$model == "lin"], s4$rxLinCmtOde[s4$model == "lin"])
  expect_error(nlmixr2ModelAverageSim(m, ev2, weights = c(1, 1), nSub = 2), "3 IDs")
  expect_error(nlmixr2ModelAverageSim(m, ev, weights = "aic"), "must be numeric")
  expect_error(nlmixr2ModelAverageSim(m, ev, weights = c(1, 1, 1)), "length 2")
  expect_error(nlmixr2ModelAverageSim(m, ev, weights = c(0, 0)), "not all zero")
  expect_error(nlmixr2ModelAverageSim(fits, ev, weights = "obji"), "should be one of")
  expect_error(nlmixr2ModelAverageSim(m, ev, weights = c(1, 1), thetaMat = m$omega), "'thetaMat' is set")
  evd <- as.data.frame(ev)
  evd$dvid <- 1
  expect_error(nlmixr2ModelAverageSim(m, evd, weights = c(1, 1)), "DVID column")
  # a single subject (no ID column in the solve)
  s1 <- nlmixr2ModelAverageSim(m, ev, weights = c(0, 1), seed = 3)
  expect_true(all(s1$model == "lin"))
  expect_equal(nrow(s1), 6L)
})
