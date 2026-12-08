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
