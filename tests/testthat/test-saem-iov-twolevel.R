# Unit tests for the two-level (Panhard & Samson) IOV handling in saem.  No
# fits here -- the fit-based tests live in test-saem-iov-twolevel-fit.R.

.twoLevelData <- function() {
  .d <- nlmixr2data::theo_md
  .d$occ <- 1
  .d$occ[.d$TIME >= 144] <- 2
  .d
}

# nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks:
# every assignment here is model specification, consumed by rxode2, not a
# local variable lintr can see used.
.twoLevelModel <- function() {
  ini({
    tka <- 0.45
    tcl <- 1
    tv <- 3.45
    add.sd <- 0.7
    eta.ka ~ 0.6
    eta.cl ~ 0.3
    eta.v ~ 0.1
    iov.cl ~ 0.1 | occ
  })
  model({
    ka <- exp(tka + eta.ka)
    cl <- exp(tcl + eta.cl + iov.cl)
    v <- exp(tv + eta.v)
    linCmt() ~ add(add.sd)
  })
}
# nolint end

test_that(".saemIovInfo describes the two-level structure", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .i <- .saemIovInfo(.ui, .twoLevelData())
  expect_true(is.list(.i))
  expect_equal(.i$occVar, "occ")
  expect_equal(.i$levels, c(1, 2))
  expect_equal(.i$pars$iov, "iov.cl")
  # the occasion term rides tcl, in the same additive position as eta.cl --
  # that is what makes it mu + b_i + c_ik
  expect_equal(.i$pars$theta, "tcl")
  expect_equal(.i$pars$eta, "eta.cl")
  expect_equal(.i$etaNames$iov.cl, c("rx.iov.cl.1", "rx.iov.cl.2"))

  # a model with no IOV at all
  # nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks:
  # every assignment here is model specification, consumed by rxode2, not a
  # local variable lintr can see used.
  .noIov <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  # nolint end
  expect_null(.saemIovInfo(rxode2::rxUiDecompress(.noIov()), .twoLevelData()))
})

test_that(".saemIovInfo declines what the two-level handling cannot take", {
  .d <- .twoLevelData()
  .d$occ2 <- ifelse(.d$TIME %% 2 < 1, 1, 2)
  # nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks:
  # every assignment here is model specification, consumed by rxode2, not a
  # local variable lintr can see used.
  .two <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ 0.1
      iov.cl ~ 0.1 | occ
      iov.v ~ 0.1 | occ2
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + iov.cl)
      v <- exp(tv + eta.v + iov.v)
      linCmt() ~ add(add.sd)
    })
  }
  # nolint end
  .why <- .saemIovInfo(rxode2::rxUiDecompress(.two()), .d)
  expect_true(is.character(.why))
  # the reason is collected into the fit's $runInfo, so it has to fit on a line
  expect_lt(nchar(.why), 75L)

  # a decline is what makes the shared rewrite run after all
  expect_equal(.iovNativeDecline(rxode2::rxUiDecompress(.two()), "saem", .d, saemControl(iovMethod = "twoLevel")), .why)
  # ... and no method without the attribute ever declines
  expect_null(.iovNativeDecline(rxode2::rxUiDecompress(.two()), "focei", .d, foceiControl()))
})

test_that(".saemIovExpandUi writes the occasion term as a variance component", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .exp <- .saemIovExpandUi(.ui, .saemIovInfo(.ui, .twoLevelData()))
  .ini <- .exp$iniDf

  # no magnitude theta: the thetas are exactly the user's
  expect_equal(.ini$name[is.na(.ini$neta1)], c("tka", "tcl", "tv", "add.sd"))
  # one zero-mean eta per occasion level, carrying the declared variance
  expect_true(all(c("rx.iov.cl.1", "rx.iov.cl.2") %in% .ini$name))
  expect_equal(.ini$est[.ini$name == "rx.iov.cl.1"], 0.1)
  expect_equal(.ini$est[.ini$name == "rx.iov.cl.2"], 0.1)
  expect_true(all(.ini$condition[.ini$name %in% c("rx.iov.cl.1", "rx.iov.cl.2")] == "id"))
  expect_false("iov.cl" %in% .ini$name)

  # eta.cl stays mu-referenced to tcl -- the whole point of the additive form
  expect_true("eta.cl" %in% .exp$muRefDataFrame$eta)
  expect_equal(.exp$muRefDataFrame$theta[.exp$muRefDataFrame$eta == "eta.cl"], "tcl")
  # and the occasion etas get their own phi columns with means pinned at 0
  expect_equal(.exp$nonMuEtas, c("rx.iov.cl.1", "rx.iov.cl.2"))
  expect_true(all(.exp$saemFixed[c("rx.iov.cl.1", "rx.iov.cl.2")]))

  # the combination is on its own line: rxode2 refuses theta + eta1 + eta2
  expect_true(any(vapply(
    .exp$lstExpr,
    function(l) identical(deparse1(l), "rx.iov.cl <- (occ == 1) * rx.iov.cl.1 + (occ == 2) * rx.iov.cl.2"),
    logical(1)
  )))
})

test_that("saemOmegaPool groups the occasion etas, and only those", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .exp <- .saemIovExpandUi(.ui, .saemIovInfo(.ui, .twoLevelData()))
  # saemEtaNames order is Gamma2_phi1 order, which is what the kernel indexes
  expect_equal(.exp$saemEtaNames, c("eta.ka", "eta.cl", "eta.v", "rx.iov.cl.1", "rx.iov.cl.2"))
  expect_equal(rxUiGet.saemOmegaPool(list(.exp)), c(0L, 0L, 0L, 1L, 1L))

  # the shared rewrite pools them too for saem (#1319) ...
  .legacy <- .uiApplyIov(.ui, "saem", .twoLevelData(), saemControl(iovMethod = "theta"))$ui
  expect_equal(rxUiGet.saemOmegaPool(list(.legacy)), c(0L, 0L, 0L, 1L, 1L))
  # ... but its focei line is a PRODUCT (magnitude * sum), never a pool
  .focei <- suppressMessages(.uiApplyIov(.ui, "focei", .twoLevelData(), foceiControl(iovMethod = "theta")))$ui
  expect_true(all(rxUiGet.saemOmegaPool(list(.focei)) == 0L))
})

test_that("saem's shared rewrite pools a model the two-level handling declines (#1319)", {
  # nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks.
  .nonMu <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      iov.cl ~ fix(0.1) | occ
      iov.v ~ 0.2 | occ2
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- tcl * exp(eta.cl + iov.cl)
      v <- exp(tv + iov.v)
      linCmt() ~ add(add.sd)
    })
  }
  # nolint end
  .d <- .twoLevelData()
  .d$occ2 <- ifelse(.d$TIME %% 2 < 1, 1, 2)
  .ui <- rxode2::rxUiDecompress(.nonMu())
  expect_true(is.character(.saemIovInfo(.ui, .d)))
  .rw <- suppressWarnings(.uiApplyIov(.ui, "saem", .d, saemControl(iovMethod = "twoLevel")))$ui
  .ini <- .rw$iniDf
  # no magnitude theta: the declared variances start the per-occasion etas
  expect_false(any(c("iov.cl", "iov.v") %in% .ini$name))
  expect_equal(.ini$est[.ini$name %in% c("rx.iov.cl.1", "rx.iov.cl.2")], c(0.1, 0.1))
  expect_true(all(.ini$fix[.ini$name %in% c("rx.iov.cl.1", "rx.iov.cl.2")]))
  expect_equal(.ini$est[.ini$name %in% c("rx.iov.v.1", "rx.iov.v.2")], c(0.2, 0.2))
  # one pool per occasion parameter, so each gets a closed-form variance
  .pool <- rxUiGet.saemOmegaPool(list(.rw))
  .nm <- .rw$saemEtaNames
  expect_equal(.pool[.nm %in% c("rx.iov.cl.1", "rx.iov.cl.2")], c(1L, 1L))
  expect_equal(.pool[.nm %in% c("rx.iov.v.1", "rx.iov.v.2")], c(2L, 2L))
  expect_true(all(.pool[!grepl("^rx[.]iov", .nm)] == 0L))
  expect_equal(
    .uiIovEnv$iovTwoLevel,
    list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2"), iov.v = c("rx.iov.v.1", "rx.iov.v.2"))
  )
})

test_that(".saemIovCollapseCov restricts the information to one pooled variance", {
  .nm <- c("tka", "om.rx.iov.cl.1", "om.rx.iov.cl.2")
  # unbalanced occasions: 100 observations' worth of information on one, 10 on
  # the other.  Pooled, the information adds; averaging the inverse would not.
  .cv <- diag(c(0.5, 8 / 100, 8 / 10))
  dimnames(.cv) <- list(.nm, .nm)
  .out <- .saemIovCollapseCov(.cv, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))
  expect_equal(rownames(.out), c("tka", "om.iov.cl"))
  expect_equal(.out["om.iov.cl", "om.iov.cl"], 1 / (100 / 8 + 10 / 8))
  expect_equal(.out["tka", "tka"], 0.5)
  # balanced, correlated with a theta: the general (B' C^-1 B)^-1
  .cv <- matrix(c(2, 0.3, 0.3, 0.3, 1, 0.2, 0.3, 0.2, 1), 3, dimnames = list(.nm, .nm))
  .b <- cbind(c(1, 0, 0), c(0, 1, 1))
  .want <- solve(t(.b) %*% solve(.cv) %*% .b)
  .out <- .saemIovCollapseCov(.cv, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))
  expect_equal(unname(.out), unname(.want))
  expect_equal(.out, t(.out))
})

test_that(".saemIovCollapseCov ties the pooled occasion columns", {
  # the K per-occasion columns estimate ONE variance, so the covariance matrix
  # carries one row for them: the inverse of the tied information J' I J
  .nm <- c("tka", "om.eta.ka", "om.rx.iov.cl.1", "om.rx.iov.cl.2")
  .cv <- matrix(c(4, 1, 2, 3, 1, 5, 6, 7, 2, 6, 10, -4, 3, 7, -4, 8), nrow = 4, byrow = TRUE, dimnames = list(.nm, .nm))
  .out <- .saemIovCollapseCov(.cv, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))

  expect_equal(rownames(.out), c("tka", "om.eta.ka", "om.iov.cl"))
  expect_equal(colnames(.out), c("tka", "om.eta.ka", "om.iov.cl"))
  .j <- matrix(c(1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 1), nrow = 4)
  .exp <- solve(t(.j) %*% solve(.cv) %*% .j)
  expect_equal(unname(.out), .exp)
  expect_equal(.out, t(.out))

  # with no correlation to the rest, tying K equal-information copies divides
  # their variance by K and leaves the other parameters alone
  .cv2 <- diag(c(4, 5, 6, 6, 6))
  .nm2 <- c("tka", "om.eta.ka", "om.rx.iov.cl.1", "om.rx.iov.cl.2", "om.rx.iov.cl.3")
  dimnames(.cv2) <- list(.nm2, .nm2)
  .out2 <- .saemIovCollapseCov(.cv2, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2", "rx.iov.cl.3")))
  expect_equal(diag(.out2), c(tka = 4, om.eta.ka = 5, om.iov.cl = 2))

  # a singular matrix falls back to averaging the copies
  .cv3 <- .cv
  .cv3[3:4, ] <- .cv3[c(3, 3), ]
  .cv3[, 3:4] <- .cv3[, c(3, 3)]
  .out3 <- .saemIovCollapseCov(.cv3, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))
  expect_equal(.out3["om.iov.cl", "om.iov.cl"], 10)
  expect_equal(.out3["tka", "om.iov.cl"], 2)

  # an unidentified (NA) theta stays NA and leaves the rest finite
  .cv4 <- .cv2
  .cv4[1, ] <- NA_real_
  .cv4[, 1] <- NA_real_
  .out4 <- .saemIovCollapseCov(.cv4, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2", "rx.iov.cl.3")))
  expect_true(all(is.na(.out4["tka", ])))
  expect_equal(.out4[-1, -1], .out2[-1, -1])

  # a matrix with nothing to pool, and an empty group list, are both untouched
  expect_identical(.saemIovCollapseCov(.cv, list()), .cv)
  expect_identical(.saemIovCollapseCov(.cv, list(iov.v = "rx.iov.v.1")), .cv)

  # a single observed level is still renamed off its internal name
  .one <- .saemIovCollapseCov(.cv[1:3, 1:3], list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))
  expect_equal(rownames(.one), c("tka", "om.eta.ka", "om.iov.cl"))
  expect_equal(unname(.one), unname(.cv[1:3, 1:3]))
})

test_that(".saemIovCollapseParHist keeps one column per pooled variance", {
  .ph <- data.frame(
    iter = 1:2,
    tka = c(1, 2),
    `V(eta.ka)` = c(3, 4),
    `V(rx.iov.cl.1)` = c(5, 6),
    `V(rx.iov.cl.2)` = c(5, 6),
    type = "Unscaled",
    check.names = FALSE
  )
  .out <- .saemIovCollapseParHist(.ph, list(iov.cl = c("rx.iov.cl.1", "rx.iov.cl.2")))
  expect_equal(names(.out), c("iter", "tka", "V(eta.ka)", "V(iov.cl)", "type"))
  expect_equal(.out[["V(iov.cl)"]], c(5, 6))
  # nothing pooled, nothing changed
  expect_identical(.saemIovCollapseParHist(.ph, NULL), .ph)
})

test_that("two-level IOV parameter-table rows report a CV or an SD by transform", {
  .ui <- rxode2::rxode2(function() {
    ini({
      tcl <- 1
      tv <- 3
      add.sd <- 0.7
      iov.cl ~ 0.09 | occ
      iov.v ~ 0.04 | occ
    })
    model({
      cl <- exp(tcl + iov.cl)
      v <- tv + iov.v
      linCmt() ~ add(add.sd)
    })
  })
  .env <- new.env(parent = emptyenv())
  .env$ui <- .ui
  .df <- data.frame(Estimate = 1, SE = 0.1, "Back-transformed" = 2.7, check.names = FALSE, row.names = "tcl")
  .chr <- data.frame(
    Est. = "1",
    SE = "0.1",
    "Back-transformed(95%CI)" = "2.7",
    "BSV(CV% or SD)" = "",
    check.names = FALSE,
    row.names = "tcl"
  )
  .r <- .iovTwoLevelParFixed(.df, .chr, .env, c("iov.cl", "iov.v"), .ui)
  expect_equal(rownames(.r$df), c("tcl", "iov.cl", "iov.v"))
  expect_equal(.r$df["iov.cl", "Back-transformed"], nlmixr2iovSdCv(0.3))
  expect_equal(.r$df["iov.v", "Back-transformed"], 0.2)
  expect_true(all(is.na(.r$df[c("iov.cl", "iov.v"), "SE"])))

  # the SE comes from the installed $cov; a non-positive variance gives none
  .env$parFixedDf <- .r$df
  .env$parFixed <- .r$chr
  .env$cov <- diag(c(0.01, 0.0016, -1))
  dimnames(.env$cov) <- rep(list(c("tcl", "om.iov.cl", "om.iov.v")), 2)
  .iovTwoLevelSe(.env)
  expect_equal(.env$parFixedDf["iov.cl", "SE"], 0.04 / (2 * 0.3))
  expect_true(is.na(.env$parFixedDf["iov.v", "SE"]))
  expect_equal(.env$parFixed["iov.v", "BSV(CV% or SD)"], "0.200")
  expect_equal(.env$parFixed["iov.v", "SE"], "")

  # a parameter missing from $cov (e.g. a fixed one) does not hide the others
  .env$cov <- .env$cov[1:2, 1:2]
  .iovTwoLevelSe(.env)
  expect_equal(.env$parFixedDf["iov.cl", "SE"], 0.04 / (2 * 0.3))
  expect_true(is.na(.env$parFixedDf["iov.v", "SE"]))
})

test_that(".saemGqNodes keeps the -2LL grid affordable", {
  # the grid is nnodes^nphi1 whole-population solves, and nphi1 grows by one per
  # occasion level per IOV parameter
  expect_equal(.saemGqNodes(3, 3), 3) # 27
  expect_equal(.saemGqNodes(3, 5), 3) # 243
  expect_equal(.saemGqNodes(3, 9), 3) # 19683, still inside the budget
  expect_equal(.saemGqNodes(3, 12), 2) # 531441 -> 4096
  expect_equal(.saemGqNodes(3, 16), 1) # 43e6 -> Laplace
  # never raises the requested count, and never returns less than 1
  expect_equal(.saemGqNodes(8, 3), 8)
  expect_equal(.saemGqNodes(1, 40), 1)
  expect_equal(.saemGqNodes(3, 0), 3)
  expect_true(.saemGqNodes(3, 100) >= 1)
  # the budget is settable
  expect_equal(.saemGqNodes(3, 5, maxNodes = 10), 1)
  expect_equal(.saemGqNodes(3, 2, maxNodes = 10), 3)
})

test_that("the collapsed expansion writes phi_ik = mu + b_i + c_ik", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .i <- .saemIovInfo(.ui, .twoLevelData())
  .exp <- .saemIovExpandUiCollapsed(.ui, .i)
  .ini <- .exp$iniDf

  # one theta and one eta per occasion, and the user's own pair is gone
  expect_true(all(c("rx.tcl.1", "rx.tcl.2") %in% .ini$name))
  expect_true(all(c("rx.eta.cl.1", "rx.eta.cl.2") %in% .ini$name))
  expect_false("tcl" %in% .ini$name)
  expect_false("eta.cl" %in% .ini$name)
  expect_false("iov.cl" %in% .ini$name)
  # both thetas start from the user's single tcl
  expect_equal(.ini$est[.ini$name == "rx.tcl.1"], 1)
  expect_equal(.ini$est[.ini$name == "rx.tcl.2"], 1)

  # one mu-reference per LINE, which is what makes BOTH occasions
  # mu-referenced -- rxode2 only detects the first additive group in a line
  expect_equal(nrow(.exp$muRefDataFrame), 4L)
  expect_true(all(c("rx.tcl.1", "rx.tcl.2") %in% .exp$muRefDataFrame$theta))
  expect_null(.exp$nonMuEtas)

  # the joint prior over occasions: Omega + Psi on the diagonal, Omega off it
  expect_equal(.ini$est[.ini$name == "rx.eta.cl.1"], 0.3 + 0.1)
  expect_equal(.ini$est[.ini$name == "(rx.eta.cl.1,rx.eta.cl.2)"], 0.3)
  # covstruct must carry that off-diagonal, or the block cannot be CS
  .om <- .exp$saemModelOmega
  .w <- which(.exp$saemParamsToEstimate %in% c("rx.tcl.1", "rx.tcl.2"))
  expect_equal(length(.w), 2L)
  expect_equal(.om[.w[1], .w[2]], 1)

  # and the pool group is recovered from the model text, as for two-level
  expect_equal(rxUiGet.saemOmegaPool(list(.exp)), c(0L, 0L, 1L, 1L))
})

test_that("collapsed IOV with one observed occasion falls back to two-level (#2005)", {
  .ctl <- saemControl(iovMethod = "collapsed")
  .check <- function(.d) {
    .ui <- rxode2::rxUiDecompress(.twoLevelModel())
    expect_warning(
      .r <- .uiApplyIovTwoLevel(.ui, "saem", .d, .ctl),
      "collapsed IOV needs 2+ observed occasions",
      fixed = TRUE
    )
    .ini <- .r$ui$iniDf
    # the two-level expansion: the user's tcl/eta.cl kept, no per-occasion thetas
    expect_true(all(c("tcl", "eta.cl", "rx.iov.cl.1") %in% .ini$name))
    expect_false(any(grepl("^rx[.]tcl[.]", .ini$name)))
    # so the M-step does not pool the occasion means as the collapsed form does
    expect_equal(.r$control$iovMethod, "twoLevel")
  }
  # one occasion level in the data
  .d <- .twoLevelData()
  .d$occ <- 1
  .check(.d)
  # two levels, but the second only on dose records
  .d$occ[.d$EVID != 0] <- 2
  .check(.d)
  # a missing occasion is the one carried forward, not a second level
  .d$occ <- 1
  .d$occ[which(.d$EVID == 0)[1:5]] <- NA
  .check(.d)
  # nor is a level only on records without a DV
  .d <- .twoLevelData()
  .d$occ <- 1
  .d$occ[.d$EVID == 0][1:3] <- 2
  .d$DV[.d$EVID == 0][1:3] <- NA
  .check(.d)
  # two observed levels keep the collapsed expansion, with no warning
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  expect_no_warning(.r <- .uiApplyIovTwoLevel(.ui, "saem", .twoLevelData(), .ctl))
  expect_true("rx.tcl.1" %in% .r$ui$iniDf$name)
})

test_that(".saemIovObsLevels reads occasions as locf() carries them", {
  .d <- data.frame(
    ID = c(1, 1, 1, 1, 2, 2, 2),
    TIME = c(0, 1, 2, 3, 0, 1, 2),
    EVID = c(1, 0, 1, 0, 0, 0, 0),
    DV = c(NA, 1, NA, 2, 3, 4, NA),
    occ = c(1, NA, 2, NA, NA, 1, 3)
  )
  # subject 1 carries 1 then 2; subject 2's leading NA takes its first value
  # and its occasion 3 has no DV
  expect_equal(sort(.saemIovObsLevels(.d, "occ")), c(1, 2))
  .d$occ[3] <- NA
  expect_equal(.saemIovObsLevels(.d, "occ"), 1)
  # the fill follows TIME, not row order
  .d <- data.frame(
    ID = 1,
    TIME = c(0, 10, 1),
    EVID = c(0, 1, 0),
    DV = c(5, NA, 6),
    AMT = c(0, 100, 0),
    occ = c(1, 2, NA)
  )
  expect_equal(.saemIovObsLevels(.d, "occ"), 1)
  .d <- data.frame(
    ID = 1,
    TIME = c(0, 10, 5),
    EVID = c(0, 0, 1),
    DV = c(5, 6, NA),
    AMT = c(0, 0, 100),
    occ = c(1, NA, 2)
  )
  expect_equal(sort(.saemIovObsLevels(.d, "occ")), c(1, 2))
  # at a tie the dose comes first, so the later observation carries the
  # earlier observation's occasion
  .d <- data.frame(
    ID = 1,
    TIME = c(5, 5, 5),
    EVID = c(0, 1, 0),
    DV = c(5, NA, 6),
    AMT = c(0, 100, 0),
    occ = c(1, 2, NA)
  )
  expect_equal(.saemIovObsLevels(.d, "occ"), 1)
  # a lower-case covariate does not stand in for the EVID column
  .d <- data.frame(
    ID = 1,
    TIME = 0:3,
    EVID = 0,
    DV = 1:4,
    evid = c(0, 0, 1, 1),
    occ = c(1, 1, 2, 2)
  )
  expect_equal(sort(.saemIovObsLevels(.d, "occ")), c(1, 2))
})

test_that("the collapsed copies keep the theta's bounds for the M-step (#2006)", {
  .old <- as.list(.uiIovEnv, all.names = TRUE)
  withr::defer(.uiIovEnvRestore(.old))
  .ui <- rxode2::rxUiDecompress(.twoLevelModel() |> rxode2::ini(tcl = c(0.6, 0.8, 0.9)))
  .i <- .saemIovInfo(.ui, .twoLevelData())
  .exp <- .saemIovExpandUiCollapsed(.ui, .i)
  .ini <- .exp$iniDf
  .w <- match(c("rx.tcl.1", "rx.tcl.2"), .ini$name)
  expect_equal(.ini$lower[.w], c(0.6, 0.6))
  expect_equal(.ini$upper[.w], c(0.9, 0.9))

  # the M-step clamps them, so the bounded transform leaves them mu-referenced
  expect_setequal(.saemLambda1BoundNames(.exp), c("rx.tcl.1", "rx.tcl.2"))
  .tr <- vapply(.getBoundedParams(.exp, "saem", saemControl()), function(t) t$name, character(1))
  expect_false(any(c("rx.tcl.1", "rx.tcl.2") %in% .tr))

  # an unbounded theta gives unbounded copies and nothing to clamp
  .ui0 <- rxode2::rxUiDecompress(.twoLevelModel())
  .exp0 <- .saemIovExpandUiCollapsed(.ui0, .saemIovInfo(.ui0, .twoLevelData()))
  expect_length(.saemIovCollapsedBoundCopies(.exp0), 0L)

  # a one-sided bound is carried and clamped too
  .ui1 <- rxode2::rxUiDecompress(.twoLevelModel() |> rxode2::ini(tcl = c(0.6, 0.8)))
  .exp1 <- .saemIovExpandUiCollapsed(.ui1, .saemIovInfo(.ui1, .twoLevelData()))
  .ini1 <- .exp1$iniDf
  .w1 <- match(c("rx.tcl.1", "rx.tcl.2"), .ini1$name)
  expect_equal(.ini1$lower[.w1], c(0.6, 0.6))
  expect_equal(.ini1$upper[.w1], c(Inf, Inf))
  expect_setequal(.saemLambda1BoundNames(.exp1), c("rx.tcl.1", "rx.tcl.2"))
})

test_that(".saemIovCollapsedSe is the SE of the mean over K copies, per theta (#2007)", {
  .nm <- c("rx.tcl.1", "rx.tcl.2", "rx.tcl.3", "rx.tv.1", "rx.tv.2", "rx.tv.3")
  .cov <- matrix(0.001, 6, 6, dimnames = list(.nm, .nm))
  diag(.cov) <- c(0.004, 0.005, 0.006, 0.01, 0.02, 0.03)
  .copies <- list(tcl = .nm[1:3], tv = .nm[4:6], tka = "rx.tka.1")
  .se <- .saemIovCollapsedSe(.copies, .cov)
  expect_equal(.se[["tcl"]], sqrt(0.015 + 6 * 0.001) / 3)
  expect_equal(.se[["tv"]], sqrt(0.06 + 6 * 0.001) / 3)
  # a copy the covariance lacks gives no SE rather than a partial one
  expect_true(is.na(.se[["tka"]]))
  expect_true(is.na(.saemIovCollapsedSe(.copies["tcl"], NULL)[["tcl"]]))
})

test_that("the collapsed copies carry their own theta's backTransform (#2007)", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .ini <- .ui$iniDf
  .ini$backTransform[.ini$name == "tka"] <- "exp"
  .ui$iniDf <- .ini
  .exp <- .saemIovExpandUiCollapsed(.ui, .saemIovInfo(.ui, .twoLevelData()))
  .bt <- .exp$iniDf$backTransform[.exp$iniDf$name %in% c("rx.tcl.1", "rx.tcl.2")]
  expect_equal(.bt, c(NA_character_, NA_character_))
})

test_that(".saemIovCollapsedParts splits the CS block into Omega and Psi", {
  .nm <- c("rx.eta.cl.1", "rx.eta.cl.2")
  .om <- matrix(c(0.4, 0.3, 0.3, 0.4), 2, dimnames = list(.nm, .nm))
  .th <- c(rx.tcl.1 = 1.2, rx.tcl.2 = 1.2)
  .info <- list(
    levels = c(1, 2),
    pars = data.frame(iov = "iov.cl", theta = "tcl", eta = "eta.cl", stringsAsFactors = FALSE)
  )
  .p <- .saemIovCollapsedParts(.om, .th, .info)
  expect_equal(.p$theta[["iov.cl"]], 1.2)
  expect_equal(.p$omega[["iov.cl"]], 0.3) # the off-diagonal IS Omega
  expect_equal(.p$psi[["iov.cl"]], 0.4 - 0.3) # diagonal minus off-diagonal
})

test_that(".saemIovRestoreParFixed reports the copies as the user's theta (#2007)", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .ui$iniDf <- local({
    .ini <- .ui$iniDf
    .ini$est[.ini$name == "eta.cl"] <- 0.04
    .ini
  })
  .rows <- c("tka", "tv", "add.sd", "rx.tcl.1", "rx.tcl.2")
  .pf <- data.frame(
    Estimate = c(0.3, 3.4, 1, 1.05, 1.05),
    SE = c(0.1, 0.05, 0.05, 0.07, 0.08),
    `%RSE` = NA_real_,
    `Back-transformed` = c(exp(0.3), exp(3.4), 1, exp(1.05), exp(1.05)),
    `CI Lower` = NA_real_,
    `CI Upper` = NA_real_,
    `BSV(CV%)` = c(40, 13, NA, 22, 22),
    `Shrink(SD)%` = c(1, 16, NA, -1.5, 5.4),
    row.names = .rows,
    check.names = FALSE
  )
  .cov <- diag(c(0.01, 0.0025, 0.0025, 0.0049, 0.0064))
  dimnames(.cov) <- list(.rows, .rows)
  .cov["rx.tcl.1", "rx.tcl.2"] <- .cov["rx.tcl.2", "rx.tcl.1"] <- 0.003
  .env <- new.env(parent = emptyenv())
  .env$ui <- .ui
  .env$parFixedDf <- .pf
  .env$parFixed <- .updateParFixedApplySig(.pf, digits = 3L, ci = 0.95, fixedNames = character(0))
  .env$cov <- .cov
  .env$control <- list(ci = 0.95, sigdigTable = 3L)
  .info <- list(
    levels = c(1, 2),
    origIniDf = .ui$iniDf,
    pars = data.frame(iov = "iov.cl", theta = "tcl", eta = "eta.cl", stringsAsFactors = FALSE)
  )
  .env$shrink <- list(id = data.frame(eta.cl = c(0, 12.5), row.names = c("var", "sd shrinkage (%)")))
  .parts <- list(theta = c(iov.cl = 1.05))
  .saemIovRestoreParFixed(.env, .info, .parts)

  .df <- .env$parFixedDf
  # one row on the user's name, in the user's theta order
  expect_equal(rownames(.df), c("tka", "tcl", "tv", "add.sd"))
  expect_equal(rownames(.env$parFixed), rownames(.df))
  expect_equal(.df["tcl", "Estimate"], 1.05)
  # the SE of the copies' shared mean, by the delta method
  .se <- sqrt(0.0049 + 0.0064 + 2 * 0.003) / 2
  expect_equal(.df["tcl", "SE"], .se)
  expect_equal(.df["tcl", "%RSE"], .se / 1.05 * 100)
  expect_equal(.df["tcl", "Back-transformed"], exp(1.05))
  expect_equal(.df["tcl", "CI Lower"], exp(1.05 - stats::qnorm(0.975) * .se))
  expect_equal(.df["tcl", "CI Upper"], exp(1.05 + stats::qnorm(0.975) * .se))
  # BSV from the restored between-subject eta, not an occasion copy's
  expect_equal(.df["tcl", "BSV(CV%)"], sqrt(exp(0.04) - 1) * 100)
  # shrinkage of the restored eta, from the restored $shrink
  expect_equal(.df["tcl", "Shrink(SD)%"], 12.5)
  # the other rows are untouched
  expect_equal(.df[c("tka", "tv", "add.sd"), ], .pf[c("tka", "tv", "add.sd"), ])
  # a later setCov() refresh reaches the restored row too
  .updateParFixedRefreshSeFromCov(.env, .cov * 4)
  expect_equal(.env$parFixedDf["tcl", "SE"], 2 * .se)
  expect_equal(.env$parFixedDf["tka", "SE"], 0.2)
  expect_equal(.env$parFixedDf["tcl", "CI Upper"], exp(1.05 + stats::qnorm(0.975) * 2 * .se))
})

test_that(".saemIovRestoreParFixed keeps the label and FIXED marks, and skips a missing mean (#2007)", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .ini <- .ui$iniDf
  .ini$label[.ini$name == "tcl"] <- "Clearance"
  .rows <- c("tka", "rx.tcl.1", "rx.tcl.2")
  .pf <- data.frame(
    Parameter = NA_character_,
    Estimate = c(0.3, 1.05, 1.05),
    SE = c(0.1, NA, NA),
    `%RSE` = NA_real_,
    `Back-transformed` = c(exp(0.3), exp(1.05), exp(1.05)),
    `CI Lower` = NA_real_,
    `CI Upper` = NA_real_,
    row.names = .rows,
    check.names = FALSE
  )
  .mk <- function() {
    .env <- new.env(parent = emptyenv())
    .env$ui <- .ui
    .env$parFixedDf <- .pf
    .env$parFixed <- .updateParFixedApplySig(.pf, digits = 3L, ci = 0.95, fixedNames = c("rx.tcl.1", "rx.tcl.2"))
    .env$control <- list(ci = 0.95, sigdigTable = 3L)
    .env
  }
  .info <- list(
    levels = c(1, 2),
    origIniDf = .ini,
    pars = data.frame(iov = "iov.cl", theta = "tcl", eta = "eta.cl", stringsAsFactors = FALSE)
  )
  .env <- .mk()
  .saemIovRestoreParFixed(.env, .info, list(theta = c(iov.cl = 1.05)))
  expect_equal(rownames(.env$parFixedDf), c("tka", "tcl"))
  expect_equal(.env$parFixedDf["tcl", "Parameter"], "Clearance")
  expect_equal(.env$parFixed["tcl", "SE"], "FIXED")
  expect_equal(.env$parFixed["tcl", "Parameter"], "Clearance")

  # no shared mean recovered: the copies stay rather than an NA estimate
  .env <- .mk()
  .saemIovRestoreParFixed(.env, .info, list(theta = c(iov.cl = NA_real_)))
  expect_equal(rownames(.env$parFixedDf), .rows)
})

test_that(".saemIovRestoreShrink reports the restored etas, not the copies (#2007)", {
  .ui <- rxode2::rxUiDecompress(.twoLevelModel())
  .re <- data.frame(
    ID = 1:6,
    eta.ka = c(0.1, -0.2, 0.3, 0, -0.1, 0.2),
    eta.v = c(0.05, -0.05, 0.02, 0, 0.01, -0.03),
    eta.cl = c(0.2, -0.1, 0.05, -0.15, 0.1, -0.05)
  )
  .dev <- c(0.02, -0.03, 0.01, 0.04, -0.02, 0)
  .iov <- data.frame(ID = rep(1:6, 2), occ = rep(1:2, each = 6), iov.cl = c(.dev, -.dev))
  .rows <- c("mean", "var", "sd", "skewness", "kurtosis", "var shrinkage (%)", "sd shrinkage (%)")
  .sh <- data.frame(
    eta.ka = 1:7,
    eta.v = 1:7,
    rx.eta.cl.1 = 1:7,
    rx.eta.cl.2 = 1:7,
    IWRES = 7:1,
    row.names = .rows
  )
  .env <- new.env(parent = emptyenv())
  .env$ui <- .ui
  .env$ranef <- .re
  .env$shrink <- .sh
  .env$iov <- list(occ = .iov)
  .info <- list(
    levels = c(1, 2),
    occVar = "occ",
    etaOrder = c("eta.ka", "eta.cl", "eta.v"),
    pars = data.frame(iov = "iov.cl", theta = "tcl", eta = "eta.cl", stringsAsFactors = FALSE)
  )
  .saemIovRestoreShrink(.env, .info, list(psi = c(iov.cl = 0.1)))

  .s <- .env$shrink
  expect_equal(names(.s), c("id", "occ"))
  expect_equal(names(.s$id), c("eta.ka", "eta.cl", "eta.v", "IWRES"))
  expect_equal(rownames(.s$id), .rows)
  # untouched columns carried over
  expect_equal(.s$id$eta.ka, 1:7)
  expect_equal(.s$id$IWRES, 7:1)
  # the restored eta against the user's own variance
  expect_equal(.s$id["sd shrinkage (%)", "eta.cl"], (1 - stats::sd(.re$eta.cl) / sqrt(0.3)) * 100)
  # the occasion deviations against the restored occasion variance
  expect_equal(names(.s$occ), "iov.cl")
  expect_equal(.s$occ["sd shrinkage (%)", "iov.cl"], (1 - stats::sd(.iov$iov.cl) / sqrt(0.1)) * 100)
})

test_that("temporary etas are dropped from an IOV fit's per-level $shrink (#2007)", {
  .env <- new.env(parent = emptyenv())
  .env$shrink <- list(
    id = data.frame(eta.cl = 1, rx.eta.lam = 2, IWRES = 3),
    occ = data.frame(iov.cl = 4)
  )
  .env$ranef <- data.frame(ID = 1, eta.cl = 0, rx.eta.lam = 0)
  .saemPseudoEtaDropSlots(.env, "rx.eta.lam")
  expect_equal(names(.env$shrink$id), c("eta.cl", "IWRES"))
  expect_equal(names(.env$shrink$occ), "iov.cl")
  expect_equal(names(.env$ranef), c("ID", "eta.cl"))
})

test_that(".saemIovInfo takes the occasion level from the base condition", {
  # eta.v repeats eta.cl's block at the id level (condition "id:same:eta.cl")
  # nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks:
  # every assignment here is model specification, consumed by rxode2, not a
  # local variable lintr can see used.
  .same <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ same()
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  .sameIov <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      eta.v ~ same()
      iov.cl ~ 0.1 | occ
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + iov.cl)
      v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  # nolint end
  expect_null(.saemIovInfo(rxode2::rxUiDecompress(.same()), .twoLevelData()))
  .i <- .saemIovInfo(rxode2::rxUiDecompress(.sameIov()), .twoLevelData())
  expect_identical(.i$occVar, "occ")
  expect_identical(.i$pars$iov, "iov.cl")
  expect_identical(.i$etaNames$iov.cl, c("rx.iov.cl.1", "rx.iov.cl.2"))
})

test_that("saem carries a prior on an occasion variance through the IOV rewrite (#1319, #1988)", {
  # nolint start: object_usage_linter. rxode2 ini()/model() are NSE blocks.
  .pr <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      add.sd <- 0.7
      eta.ka ~ 0.6
      eta.cl ~ 0.3
      iov.cl ~ 0.1 | occ
      prior(iov.cl) ~ dcauchy(0, 1)
    })
    model({
      ka <- exp(tka + eta.ka)
      cl <- exp(tcl + eta.cl + iov.cl)
      v <- exp(tv)
      linCmt() ~ add(add.sd)
    })
  }
  # nolint end
  .h <- preProcessHooks()
  expect_true(
    which(.h == ".nlmixr0preProcessAssertNoPriors") < min(which(.h %in% c(".uiApplyIov", ".uiApplyIovTwoLevel")))
  )
  .ui <- rxode2::rxUiDecompress(.pr())
  # saem reads the prior off the original ui (.likPenaltyPriorUi())
  expect_null(.nlmixr0preProcessAssertNoPriors(.ui, "saem", .twoLevelData(), saemControl()))
  # except under the collapsed rewrite, which splits the mu thetas per occasion
  expect_error(
    .nlmixr0preProcessAssertNoPriors(.ui, "saem", .twoLevelData(), saemControl(iovMethod = "collapsed")),
    "collapsed"
  )
  expect_null(
    .nlmixr0preProcessAssertNoPriors(
      .ui,
      "saem",
      .twoLevelData(),
      saemControl(iovMethod = "collapsed", priorMethod = "none")
    )
  )
  # a method that takes theta priors may keep the rewrite's magnitude theta
  expect_null(.nlmixr0preProcessAssertNoPriors(.ui, "focei", .twoLevelData(), foceiControl()))
  # simulating a model is not estimating it
  expect_null(.nlmixr0preProcessAssertNoPriors(.ui, "rxSolve", .twoLevelData(), NULL))
  # a method that takes no priors still refuses before the rewrite drops it
  expect_error(.nlmixr0preProcessAssertNoPriors(.ui, "nlme", .twoLevelData(), NULL), "iov.cl")
})
