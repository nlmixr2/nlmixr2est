test_that("nlmixr2ModelAverage weights tables by a model vector", {
  d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), DV = c(1.5, 2.5, 3.5, 4.5))
  m1 <- cbind(d, PRED = c(1, 2, 3, 4), IPRED = c(2, 3, 4, 5))
  m2 <- cbind(d, PRED = c(3, 4, 5, 6), IPRED = c(6, 7, 8, 9))
  m3 <- cbind(d, PRED = c(5, 5, 5, 5), IPRED = c(1, 1, 1, 1))
  avg <- nlmixr2ModelAverage(list(m1, m2, m3), weights = c(2, 1, 1))
  expect_equal(avg$PRED, 0.5 * m1$PRED + 0.25 * m2$PRED + 0.25 * m3$PRED)
  expect_equal(avg$IPRED, 0.5 * m1$IPRED + 0.25 * m2$IPRED + 0.25 * m3$IPRED)
  expect_identical(avg$DV, d$DV)
  expect_identical(names(avg), c("ID", "TIME", "DV", "PRED", "IPRED"))
  w <- attr(avg, "weights")
  expect_equal(unname(rowSums(w)), c(1, 1))
  expect_identical(colnames(w), c("model1", "model2", "model3"))
})

test_that("nlmixr2ModelAverage applies per-ID matrix weights", {
  d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2))
  m1 <- cbind(d, IPRED = c(1, 2, 3, 4))
  m2 <- cbind(d, IPRED = c(5, 6, 7, 8))
  # rows named by ID, out of order, and not summing to 1
  w <- matrix(c(0, 2, 2, 6), nrow = 2, dimnames = list(c("2", "1"), NULL))
  avg <- nlmixr2ModelAverage(list(a = m1, b = m2), weights = w)
  expect_equal(avg$IPRED, c(0.25 * 1 + 0.75 * 5, 0.25 * 2 + 0.75 * 6, 7, 8))
  expect_equal(attr(avg, "weights"), matrix(c(0.25, 0, 0.75, 1), nrow = 2, dimnames = list(c("1", "2"), c("a", "b"))))
  # unnamed rows follow ID order of appearance
  avg2 <- nlmixr2ModelAverage(list(m1, m2), weights = matrix(c(1, 0, 1, 1), nrow = 2))
  expect_equal(avg2$IPRED, c(3, 4, 7, 8))
})

test_that("nlmixr2ModelAverage handles non-numeric columns", {
  d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2))
  m1 <- cbind(d, IPRED = 1:4, lab = "a", grp = c("x", "x", "y", "y"))
  m2 <- cbind(d, IPRED = 5:8, lab = "b", grp = c("x", "x", "y", "y"))
  expect_message(
    avg <- nlmixr2ModelAverage(list(m1, m2), weights = c(1, 1)),
    "lab"
  )
  expect_false("lab" %in% names(avg))
  expect_identical(avg$grp, m1$grp)
  expect_equal(avg$IPRED, c(3, 4, 5, 6))
  # a column missing from one table is dropped too
  m2$extra <- 1
  expect_message(nlmixr2ModelAverage(list(m1, m2), weights = c(1, 1)), "extra")
})

test_that("nlmixr2ModelAverage refuses misaligned tables and bad weights", {
  d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), IPRED = 1:4)
  expect_error(nlmixr2ModelAverage(list(d, d[1:3, ]), c(1, 1)), "3 rows")
  d2 <- d
  d2$ID <- c(1, 1, 3, 3)
  expect_error(nlmixr2ModelAverage(list(d, d2), c(1, 1)), "'ID'.*row 3")
  d3 <- d
  d3$TIME[2] <- 4
  expect_error(nlmixr2ModelAverage(list(d, d3), c(1, 1)), "'TIME'.*row 2")
  expect_error(nlmixr2ModelAverage(list(d, d[, -2]), c(1, 1)), "lacks the 'time'")
  expect_error(nlmixr2ModelAverage(list(d), 1), "two or more")
  expect_error(nlmixr2ModelAverage(list(d, d), c(1, 1, 1)), "length 2")
  expect_error(nlmixr2ModelAverage(list(d, d), c(-1, 1)), "non-negative")
  expect_error(nlmixr2ModelAverage(list(d, d), matrix(c(1, 0, 1, 0), 2)), "positive sum")
  expect_error(nlmixr2ModelAverage(list(d, d), matrix(1, 3, 2)), "3 rows")
  expect_error(
    nlmixr2ModelAverage(list(d, d), matrix(1, 2, 2, dimnames = list(c("1", "9"), NULL))),
    "no row for ID: 2"
  )
})

test_that("nlmixr2ModelAverage key checks do not depend on table order", {
  d <- data.frame(ID = c(1, 1, 2, 2), TIME = c(1, 2, 1, 2), IPRED = 1:4)
  dc <- cbind(d, CMT = 1)
  expect_error(nlmixr2ModelAverage(list(d, dc), c(1, 1)), "table 1 lacks the 'cmt'")
  expect_error(nlmixr2ModelAverage(list(dc, d), c(1, 1)), "table 2 lacks the 'cmt'")
  # keys spelled differently match and are not reported as dropped
  dl <- d
  names(dl) <- c("id", "time", "IPRED")
  dl$IPRED <- 5:8
  expect_silent(avg <- nlmixr2ModelAverage(list(d, dl), c(1, 1)))
  expect_identical(names(avg), c("ID", "TIME", "IPRED"))
  expect_equal(avg$IPRED, c(3, 4, 5, 6))
  # numeric keys differing below print precision give a row number
  d2 <- d
  d2$TIME[3] <- d2$TIME[3] + 1e-15
  expect_error(nlmixr2ModelAverage(list(d, d2), c(1, 1)), "'TIME' \\(first at row 3\\)")
})

test_that("nlmixr2ModelAverage treats tables without ID as one subject", {
  d <- data.frame(TIME = 1:3, IPRED = 1:3)
  d2 <- data.frame(TIME = 1:3, IPRED = 4:6)
  avg <- nlmixr2ModelAverage(list(d, d2), c(1, 2))
  expect_equal(avg$IPRED, (1:3 + 2 * 4:6) / 3)
  expect_equal(dim(attr(avg, "weights")), c(1L, 2L))
})

test_that("nlmixr2ModelAverage averages rxSolve output", {
  mod <- rxode2::rxode2({
    ka <- tka
    cl <- tcl
    v <- tv
    d / dt(depot) <- -ka * depot
    d / dt(central) <- ka * depot - cl / v * central
    cp <- central / v
  })
  ev <- rxode2::et(amt = 100, id = 1:2) |> rxode2::et(seq(1, 12, by = 2))
  s1 <- rxode2::rxSolve(mod, ev, params = c(tka = 1, tcl = 2, tv = 10), returnType = "data.frame")
  s2 <- rxode2::rxSolve(mod, ev, params = c(tka = 1, tcl = 4, tv = 10), returnType = "data.frame")
  avg <- nlmixr2ModelAverage(list(s1, s2), weights = c(3, 1))
  expect_equal(avg$cp, 0.75 * s1$cp + 0.25 * s2$cp)
  expect_identical(avg$ka, s1$ka)
  expect_true(all(c("id", "time") %in% names(avg)))
})

test_that(".modelAverageNames fills missing labels and makes them unique", {
  expect_identical(.modelAverageNames(list(1, 2)), c("model1", "model2"))
  x <- list(1, 2, 3)
  names(x)[1] <- "a"
  expect_identical(.modelAverageNames(x), c("a", "model2", "model3"))
  expect_identical(.modelAverageNames(list(a = 1, a = 2)), c("a", "a.1"))
})

test_that("nlmixr2ModelAverage derives weights from fits", {
  skip_on_cran()
  m1 <- function() {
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
      linCmt() ~ add(add.sd)
    })
  }
  m2 <- m1 |> model(linCmt() ~ prop(prop.sd)) |> ini(prop.sd = 0.1)
  d <- nlmixr2data::theo_sd
  f1 <- nlmixr2(m1, d, est = "focei", control = foceiControl(print = 0))
  f2 <- nlmixr2(m2, d, est = "focei", control = foceiControl(print = 0))
  ic <- function(x) exp(-0.5 * (x - min(x)))

  avg <- suppressMessages(nlmixr2ModelAverage(list(add = f1, prop = f2), "aic"))
  w <- ic(c(AIC(f1), AIC(f2)))
  w <- w / sum(w)
  expect_equal(avg$IPRED, w[1] * f1$IPRED + w[2] * f2$IPRED)
  expect_equal(avg$PRED, w[1] * f1$PRED + w[2] * f2$PRED)
  expect_identical(avg$DV, f1$DV)

  avg <- suppressMessages(nlmixr2ModelAverage(list(f1, f2), "bic"))
  w <- ic(c(BIC(f1), BIC(f2)))
  expect_equal(unname(attr(avg, "weights")[1, ]), w / sum(w))

  avg <- suppressMessages(nlmixr2ModelAverage(list(f1, f2), "obji"))
  o <- cbind(f1$etaObf$OBJI, f2$etaObf$OBJI)
  w <- t(apply(o, 1, ic))
  w <- w / rowSums(w)
  expect_equal(unname(attr(avg, "weights")), w)
  wRow <- w[match(as.character(f1$ID), as.character(f1$etaObf$ID)), ]
  expect_equal(avg$IPRED, wRow[, 1] * f1$IPRED + wRow[, 2] * f2$IPRED)

  expect_error(nlmixr2ModelAverage(list(f1, as.data.frame(f2)), "aic"), "model 2")
  # as for SAEM fits, which carry no OBJI (mutates f2's environment)
  eo <- f2$etaObf
  eo$OBJI <- NA_real_
  assign("etaObf", eo, envir = f2$env)
  expect_error(nlmixr2ModelAverage(list(f1, f2), "obji"), "model 2 has no individual")
})
