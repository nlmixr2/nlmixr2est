.mrIni <- function(tcl = "tcl <- log(2.7)", tv = "tv <- log(30)", extra = character(0)) {
  c(
    "tka <- log(1.5)",
    tcl,
    tv,
    extra,
    "eta.ka ~ 0.1",
    "eta.cl ~ 0.1",
    "eta.v ~ 0.1",
    "add.sd <- 0.7"
  )
}

.mrRun <- function(lines, ini, ...) {
  .muRwRun(.muRwModel(c("ka <- exp(tka + eta.ka)", lines, "linCmt() ~ add(add.sd)"), ini), ...)
}

test_that("mu5/mu6/mu7 read a parameter as symengine loads it, dropping its intermediates", {
  skip_on_cran()
  .cases <- list(
    list(
      lines = c("tvcl <- tcl * (WT/70)^b", "cl <- tvcl * exp(eta.cl)", "v <- exp(tv + eta.v)"),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = "b",
      new = "cl <- exp(rxBoundedTr.tcl + eta.cl + nlmixrMuDerCov1 * b)",
      gone = "tvcl"
    ),
    list(
      lines = c("cl <- exp(tcl + eta.cl)", "a <- tv", "bb <- a * (WT/70)^b", "v <- bb * exp(eta.v)"),
      ini = .mrIni(tv = "tv <- c(0, 30)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tv = "eta.v"),
      cov = "b",
      new = "v <- exp(rxBoundedTr.tv + eta.v + nlmixrMuDerCov1 * b)",
      gone = c("a", "bb")
    ),
    list(
      lines = c("cl <- exp(tcl + eta.cl)", "tvv <- tv * exp(eta.v)", "v <- tvv * (WT/70)^b"),
      ini = .mrIni(tv = "tv <- c(0, 30)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tv = "eta.v"),
      cov = "b",
      new = "v <- exp(rxBoundedTr.tv + eta.v + nlmixrMuDerCov1 * b)",
      gone = "tvv"
    ),
    list(
      lines = c("tvcl <- exp(tcl) * (WT/70)^b", "cl <- tvcl * exp(eta.cl)", "v <- exp(tv + eta.v)"),
      ini = .mrIni(extra = "b <- 0.5"),
      mu = c(tcl = "eta.cl"),
      cov = "b",
      new = "cl <- exp(eta.cl + tcl + nlmixrMuDerCov1 * b)",
      gone = "tvcl"
    ),
    list(
      lines = c("tvcl <- exp(tcl) * (1 + s*SEX)", "cl <- tvcl * exp(eta.cl)", "v <- exp(tv + eta.v)"),
      ini = .mrIni(extra = "s <- 0.1"),
      mu = c(tcl = "eta.cl"),
      cov = "rxBoundedTr.s",
      new = "cl <- exp(eta.cl + tcl + rxBoundedTr.s * SEX)",
      gone = "tvcl"
    ),
    list(
      lines = c("tvcl <- tcl * (WT/70)^b * (1 + s*SEX)", "cl <- tvcl * exp(eta.cl) / 2", "v <- exp(tv + eta.v)"),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)", extra = c("b <- 0.5", "s <- 0.1")),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = c("rxBoundedTr.s", "b"),
      new = "cl <- exp(rxBoundedTr.tcl + eta.cl + rxBoundedTr.s * SEX + nlmixrMuDerCov1 * b) * 0.5",
      gone = "tvcl"
    ),
    list(
      lines = c("cl <- exp(tcl + eta.cl)", "tvv <- tv / (WT/70)^b", "v <- tvv * exp(eta.v)"),
      ini = .mrIni(tv = "tv <- c(0, 30)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tv = "eta.v"),
      cov = "b",
      new = "v <- exp(rxBoundedTr.tv + eta.v + nlmixrMuDerCov1 * b)",
      gone = "tvv"
    ),
    # several intermediates, one of them the typical value alone
    list(
      lines = c("tvcl <- tcl", "fwt <- (WT/70)^b", "cl <- tvcl * fwt * exp(eta.cl)", "v <- exp(tv + eta.v)"),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = "b",
      new = "cl <- exp(rxBoundedTr.tcl + eta.cl + nlmixrMuDerCov1 * b)",
      gone = c("tvcl", "fwt")
    ),
    # a covariate intermediate assigned after the typical value
    list(
      lines = c("tvcl <- exp(tcl)", "wtr <- WT/70", "cl <- tvcl * wtr^b * exp(eta.cl)", "v <- exp(tv + eta.v)"),
      ini = .mrIni(extra = "b <- 0.5"),
      mu = c(tcl = "eta.cl"),
      cov = "b",
      new = "cl <- exp(eta.cl + tcl + nlmixrMuDerCov1 * b)",
      gone = c("tvcl", "wtr")
    ),
    # if/else read as symengine loads it, the factors every branch has taken
    # out (the rest is written as the installed rxode2 prunes it)
    list(
      lines = c(
        "if (SEX == 1) {\ntvcl <- tcl\n} else {\ntvcl <- tcl * 0.8\n}",
        "cl <- tvcl * exp(eta.cl)",
        "v <- exp(tv + eta.v)"
      ),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)"),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = character(0),
      new = character(0),
      gone = "tvcl"
    ),
    # mu5 written as an if/else (#1950), with a mu7 typical value
    list(
      lines = c(
        "if (SEX == 1) f1 <- 1 + s else f1 <- 1",
        "cl <- tcl * f1 * exp(eta.cl)",
        "v <- exp(tv + eta.v)"
      ),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)", extra = "s <- 0.1"),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = "rxBoundedTr.s",
      new = "cl <- exp(rxBoundedTr.tcl + eta.cl + rxBoundedTr.s * SEX)",
      gone = "f1"
    ),
    # no else: the value before the if is read too
    list(
      lines = c(
        "tvcl <- tcl",
        "if (SEX == 1) {\ntvcl <- tcl * 0.8\n}",
        "cl <- tvcl * exp(eta.cl)",
        "v <- exp(tv + eta.v)"
      ),
      ini = .mrIni(tcl = "tcl <- c(0, 2.7)"),
      mu = c(rxBoundedTr.tcl = "eta.cl"),
      cov = character(0),
      new = character(0),
      gone = "tvcl"
    ),
    list(
      lines = c(
        "cl <- exp(tcl + eta.cl)",
        "if (SEX == 1) {\ntvv <- tv * (WT/70)^b\n} else if (SEX == 2) {\ntvv <- 0.9 * tv * (WT/70)^b\n} else {\ntvv <- (WT/70)^b * tv / 2\n}",
        "v <- tvv * exp(eta.v)"
      ),
      ini = .mrIni(tv = "tv <- c(0, 30)", extra = "b <- 0.5"),
      mu = c(rxBoundedTr.tv = "eta.v"),
      cov = "b",
      new = character(0),
      gone = "tvv"
    ),
    # the parameter line itself
    list(
      lines = c(
        "cl <- exp(tcl + eta.cl)",
        "if (SEX == 1) {\nv <- tv * exp(eta.v)\n} else {\nv <- tv * exp(eta.v) * fsex\n}"
      ),
      ini = .mrIni(tv = "tv <- c(0, 30)", extra = "fsex <- 0.8"),
      mu = c(rxBoundedTr.tv = "eta.v"),
      cov = character(0),
      new = character(0),
      # rxode2 notes that the model as written is not mu-referenced
      quiet = TRUE
    )
  )
  for (.c in .cases) {
    .r <- if (isTRUE(.c$quiet)) suppressWarnings(.mrRun(.c$lines, .c$ini)) else .mrRun(.c$lines, .c$ini)
    .lab <- paste(.c$lines, collapse = "; ")
    for (.th in names(.c$mu)) {
      expect_identical(.r$mu[[.th]], .c$mu[[.th]], label = .lab)
    }
    expect_true(all(.c$cov %in% .r$cov), label = .lab)
    expect_true(all(.c$new %in% .r$lines), label = .lab)
    .lhs <- unlist(lapply(.r$ui$lstExpr, .muAssigned))
    expect_false(any(.c$gone %in% .lhs), label = .lab)
    expect_true(.r$restored, label = .lab)
  }
})

test_that("a parameter whose intermediates other lines need is left alone", {
  skip_on_cran()
  .same <- function(lines, ini) {
    .r <- .mrRun(lines, ini)
    .lab <- paste(lines, collapse = "; ")
    expect_true(all(vapply(lines, function(l) deparse1(str2lang(l)), "") %in% .r$lines), label = .lab)
    expect_length(.r$notes, 0L)
    expect_true(.r$restored, label = .lab)
  }
  .tv <- .mrIni(tv = "tv <- c(0, 30)", extra = "b <- 0.5")
  # used twice
  .same(c("cl <- exp(tcl + eta.cl)", "tvv <- tv * (WT/70)^b", "v <- tvv * exp(eta.v)", "vv <- tvv"), .tv)
  # divided by the intermediate
  .same(c("cl <- exp(tcl + eta.cl)", "tvv <- tv * (WT/70)^b", "v <- exp(eta.v) / tvv"), .tv)
  # an intermediate with the typical value read twice: it would be in two places
  .same(
    c("tvcl <- exp(tcl) * (WT/70)^b", "cl <- tvcl * exp(eta.cl)", "clr <- tvcl * 0.1", "v <- exp(tv + eta.v)"),
    .mrIni(extra = "b <- 0.5")
  )
  .tcl <- .mrIni(tcl = "tcl <- c(0, 2.7)")
  .ifs <- c(
    # a theta in the condition
    "if (tcl > 1) {\ntvcl <- tcl\n} else {\ntvcl <- tcl * 0.8\n}",
    # a branch that also assigns a name other lines may read
    "if (SEX == 1) {\ntvcl <- tcl\nqq <- 1\n} else {\ntvcl <- tcl * 0.8\nqq <- 2\n}"
  )
  for (.if in .ifs) {
    .ln <- c(.if, "cl <- tvcl * exp(eta.cl)", "v <- exp(tv + eta.v)")
    .r <- .mrRun(.ln, .tcl)
    expect_false(any(grepl(" item: log(tcl)", .r$notes, fixed = TRUE)), label = .if)
    expect_true(.r$restored, label = .if)
  }
  # linCmt() reads cl without naming it
  .same(
    c("cl <- tcl * (WT/70)^b", "v <- cl * exp(eta.v)"),
    c("tka <- log(1.5)", "tcl <- c(0, 2.7)", "b <- 0.5", "eta.ka ~ 0.1", "eta.v ~ 0.1", "add.sd <- 0.7")
  )
})

test_that("a data column the model assigns over before the parameter is not read", {
  skip_on_cran()
  .ini <- .mrIni(tv = "tv <- c(0, 30)")
  .new <- function(..., ini = .ini) {
    .r <- .mrRun(c("cl <- exp(tcl + eta.cl)", ...), ini)
    expect_true(.r$restored)
    .r$lines
  }
  .rw <- "v <- exp(rxBoundedTr.tv + eta.v + 0.5 * WT)"
  expect_true(.rw %in% .new("z <- WT/2", "tvv <- tv", "v <- tvv * exp(eta.v + z)"))
  expect_true(.rw %in% .new("tvv <- tv", "z <- WT/2", "v <- tvv * exp(eta.v + z)"))
  # the value a reassigned intermediate has at the parameter line
  expect_true(.rw %in% .new("z <- 1", "tvv <- tv", "z <- WT/2", "v <- tvv * exp(eta.v + z)"))
  .l <- .new("tvv <- tv", "WT <- WT/70", "v <- tvv * exp(eta.v + WT)")
  expect_true("v <- tvv * exp(eta.v + WT)" %in% .l)
})

test_that("a rewrite that does not give the parameter's loaded value is refused", {
  .ctx <- list(etas = "eta.v", data = data.frame(WT = c(50, 70, 90)))
  .hits <- list(
    list(theta = "tv", internal = "rxBoundedTr.tv", type = "log", sign = 1),
    list(theta = "b")
  )
  .old <- quote(tv * (WT / 70)^b * exp(eta.v))
  expect_true(.muRewriteExact(.old, quote(exp(rxBoundedTr.tv + eta.v + b * log(WT / 70))), .hits, .ctx))
  expect_false(.muRewriteExact(.old, quote(exp(rxBoundedTr.tv + eta.v - b * log(WT / 70))), .hits, .ctx))
  # a mu5 rewrite holds only for a 0/1 covariate
  .old5 <- quote(exp(tcl + eta.cl) * (1 + s * SEX))
  .new5 <- quote(exp(tcl + eta.cl + rxBoundedTr.s * SEX))
  .h5 <- list(list(theta = "s", internal = "rxBoundedTr.s", type = "log1p"))
  expect_true(.muRewriteExact(.old5, .new5, .h5, list(etas = "eta.cl", data = data.frame(SEX = c(0, 1)))))
  expect_false(.muRewriteExact(.old5, .new5, .h5, list(etas = "eta.cl", data = data.frame(SEX = c(0, 2)))))
})

test_that("the factors every if/else branch shares are read out of it", {
  # rxode2 with ifelse() pruning, and the expanded blend of an older one
  .f <- .muFlat(quote(exp(eta.cl) * ifelse((SEX == 1), tcl, 0.8 * tcl)))
  expect_identical(lapply(.f, `[[`, "e"), list(quote(exp(eta.cl)), quote(tcl), quote(ifelse((SEX == 1), 1, 0.8))))
  .f <- .muFlat(quote(0.8 * tcl + 0.2 * (SEX == 1) * tcl))
  expect_identical(vapply(.f, function(f) deparse1(f$e), ""), c("tcl", "0.8 + 0.2 * (SEX == 1)"))
  .f <- .muFlat(quote(ifelse(c1, tv * w, ifelse(c2, 0.9 * tv * w, tv * w / 2))))
  expect_identical(lapply(.f, `[[`, "e")[1:2], list(quote(tv), quote(w)))
  expect_null(.muCommon(quote(1 + s * SEX)))
})

test_that("a divided power symengine writes as x^(-b) is a divided factor", {
  .f <- .muFlat(quote(tv * (0.5 * WT)^(-b)))
  expect_identical(.f[[2]], list(e = quote((0.5 * WT)^b), inv = TRUE))
})

test_that("a parameter read through intermediates fits mu-referenced; tables report the user's lines", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .lines <- function(...) c("ka <- exp(tka + eta.ka)", "cl <- exp(tcl + eta.cl)", ..., "linCmt() ~ add(add.sd)")
  .ini <- function(tv) .mrIni(tv = tv, extra = "b <- 0.5")
  .fitIt <- function(lines, ini, est = "mfocei", control = mfoceiControl(print = 0)) {
    suppressMessages(suppressWarnings(nlmixr2(.muRwModel(lines, ini), .d, est, control)))
  }
  .tvv <- function(fit, tv) {
    tv * (.d$WT[match(fit$ID, .d$ID)] / 70)^fixef(fit)[["b"]]
  }
  .ref <- .fitIt(.lines("v <- exp(tv + eta.v + b * log(WT/70))"), .ini("tv <- log(30)"))
  .fit <- .fitIt(.lines("tvv <- tv * (WT/70)^b", "v <- tvv * exp(eta.v)"), .ini("tv <- c(0, 30)"))
  expect_identical(.fit$ui$lstExpr[[3]], str2lang("tvv <- tv * (WT/70)^b"))
  expect_identical(.fit$ui$lstExpr[[4]], str2lang("v <- tvv * exp(eta.v)"))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit)[["tv"]], exp(fixef(.ref)[["tv"]]), tolerance = 1e-6)
  # the table reports the typical value, not the individual one
  expect_equal(.fit$tvv, .tvv(.fit, fixef(.fit)[["tv"]]), tolerance = 1e-6)
  expect_equal(.fit$v, .ref$v, tolerance = 1e-5)

  # a power-law intermediate with no transform comes back before the tables too
  .fit6 <- .fitIt(.lines("tvv <- exp(tv) * (WT/70)^b", "v <- tvv * exp(eta.v)"), .ini("tv <- log(30)"))
  expect_identical(.fit6$ui$lstExpr[[3]], str2lang("tvv <- exp(tv) * (WT/70)^b"))
  expect_equal(.fit6$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(.fit6$tvv, .tvv(.fit6, exp(fixef(.fit6)[["tv"]])), tolerance = 1e-6)

  # saem runs the rewritten model too
  .fs <- .fitIt(
    .lines("tvv <- tv * (WT/70)^b", "v <- tvv * exp(eta.v)"),
    .ini("tv <- c(0, 30)"),
    "saem",
    saemControl(print = 0, nBurn = 50, nEm = 50)
  )
  expect_true(any(grepl(paste0(.muLabel(7), " item: log(tv)"), .fs$runInfo, fixed = TRUE)))
  expect_identical(.fs$ui$lstExpr[[3]], str2lang("tvv <- tv * (WT/70)^b"))
  expect_gt(fixef(.fs)[["tv"]], 0)
  expect_equal(.fs$tvv, .tvv(.fs, fixef(.fs)[["tv"]]), tolerance = 1e-6)
})

test_that("if/else and multi-intermediate chains fit as their mu-referenced forms", {
  skip_on_cran()
  .d <- nlmixr2data::theo_sd
  .d$SEX <- as.integer(.d$ID %% 2)
  .lines <- function(...) c("ka <- exp(tka + eta.ka)", "cl <- exp(tcl + eta.cl)", ..., "linCmt() ~ add(add.sd)")
  .ini <- function(tv) .mrIni(tv = tv, extra = "b <- 0.5")
  .fitIt <- function(lines, ini) {
    suppressMessages(suppressWarnings(nlmixr2(.muRwModel(lines, ini), .d, "mfocei", mfoceiControl(print = 0))))
  }
  .wt <- function(fit) .d$WT[match(fit$ID, .d$ID)]
  .sex <- function(fit) .d$SEX[match(fit$ID, .d$ID)]
  .if <- "if (SEX == 1) {\ntvv <- tv * (WT/70)^b\n} else {\ntvv <- tv * 0.8 * (WT/70)^b\n}"
  .ref <- .fitIt(
    .lines("v <- exp(tv + eta.v + b * log(WT/70)) * ((SEX == 1) + (1 - (SEX == 1)) * 0.8)"),
    .ini("tv <- log(30)")
  )
  .fit <- .fitIt(.lines(.if, "v <- tvv * exp(eta.v)"), .ini("tv <- c(0, 30)"))
  expect_true(any(grepl(paste0(.muLabel(7), " item: log(tv)"), .fit$runInfo, fixed = TRUE)))
  expect_identical(.fit$ui$lstExpr[[3]], str2lang(.if))
  expect_equal(.fit$objf, .ref$objf, tolerance = 1e-6)
  expect_equal(fixef(.fit)[["tv"]], exp(fixef(.ref)[["tv"]]), tolerance = 1e-6)
  .th <- fixef(.fit)
  expect_equal(
    .fit$tvv,
    .th[["tv"]] * (.wt(.fit) / 70)^.th[["b"]] * ifelse(.sex(.fit) == 1, 1, 0.8),
    tolerance = 1e-6
  )

  # two intermediates read into the parameter line; the tables report both
  .ref2 <- .fitIt(.lines("v <- exp(tv + eta.v + b * log(WT/70))"), .ini("tv <- log(30)"))
  .fit2 <- .fitIt(.lines("a <- tv", "w <- (WT/70)^b", "v <- a * w * exp(eta.v)"), .ini("tv <- c(0, 30)"))
  expect_equal(.fit2$objf, .ref2$objf, tolerance = 1e-6)
  .th2 <- fixef(.fit2)
  expect_equal(.fit2$a, rep(.th2[["tv"]], nrow(.fit2)), tolerance = 1e-6)
  expect_equal(.fit2$w, (.wt(.fit2) / 70)^.th2[["b"]], tolerance = 1e-6)
})
