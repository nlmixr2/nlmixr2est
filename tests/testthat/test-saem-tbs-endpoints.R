# An estimated lambda on one endpoint must not change the scale another
# endpoint's residuals are formed on (#2410).

# 40 subjects; cp is log-normal (SD 0.15, optionally AR(1)); pca is
# log-normal (SD 0.05, so its lambda is 0) or proportional on the log scale
.tbsData <- function(cor = 0, pcaProp = FALSE) {
  rxode2::rxWithSeed(42, {
    .n <- 40
    .tt <- c(1, 2, 4, 8)
    .k <- rep(3 * exp(rxode2::rxnorm(0, 0.3, .n)) / 24, each = 4)
    .e0 <- rep(20 * exp(rxode2::rxnorm(0, 0.2, .n)), each = 4)
    .cp <- 100 * 1.5 / (24 * (1.5 - .k)) * (exp(-.k * .tt) - exp(-1.5 * .tt))
    .e <- matrix(rxode2::rxnorm(0, 1, 4 * .n), 4)
    for (.j in 2:4) {
      .p <- if (cor == 0) 0 else cor^(.tt[.j] - .tt[.j - 1])
      .e[.j, ] <- .p * .e[.j - 1, ] + sqrt(1 - .p^2) * .e[.j, ]
    }
    .pca <- log(.e0 * (1 - 0.1 * .cp))
    .sdPca <- if (pcaProp) 0.05 * .pca else 0.05
    .pca <- .pca + .sdPca * rxode2::rxnorm(0, 1, 4 * .n)
    .one <- function(dv, dvid) {
      data.frame(
        ID = rep(seq_len(.n), each = 4),
        TIME = .tt,
        AMT = 0,
        EVID = 0,
        DV = dv,
        DVID = dvid
      )
    }
    .d <- rbind(
      .one(.cp * exp(0.15 * as.vector(.e)), "cp"),
      .one(exp(.pca), "pca")
    )
    .d[order(.d$ID, .d$TIME, .d$DVID), ]
  })
}

.tbsMod <- function(cpErr, pcaErr, ini, tcl = "tcl", mixIni = "") {
  eval(parse(
    text = sprintf(
      "function() {
      ini({ tka <- log(1.5); tcl <- log(3); tv <- log(24); te <- log(20)
        eta.cl ~ 0.1; eta.e ~ 0.05; s1 <- 0.3; %s; %s })
      model({ ka <- exp(tka); v <- exp(tv); k <- exp(%s + eta.cl) / v
        cp <- 100 * ka / (v * (ka - k)) * (exp(-k * t) - exp(-ka * t))
        pca <- exp(te + eta.e) * (1 - 0.1 * cp)
        cp ~ %s | cp
        pca ~ %s | pca })
    }",
      ini,
      mixIni,
      tcl,
      cpErr,
      pcaErr
    )
  ))
}

.tbsFit <- function(mod, data, ...) {
  fixef(suppressMessages(suppressWarnings(nlmixr2(
    mod,
    data,
    "saem",
    saemControl(print = 0, seed = 1, calcTables = FALSE, covMethod = "", ...)
  ))))
}

.tbsAdd <- "s2 <- 0.8"
.tbsLam <- "s2 <- 0.8; lam <- 1"

test_that("an estimated boxCox() leaves another endpoint's lnorm() SD alone (#2410)", {
  skip_on_cran()
  .d <- .tbsData()
  .ref <- .tbsFit(.tbsMod("lnorm(s1)", "add(s2)", .tbsAdd), .d)
  .lam <- .tbsFit(.tbsMod("lnorm(s1)", "add(s2) + boxCox(lam)", .tbsLam), .d)
  expect_equal(.ref[["s1"]], 0.15, tolerance = 0.15)
  expect_equal(.lam[["s1"]], .ref[["s1"]], tolerance = 0.05)
  # lam left its start of 1 towards the true 0, so the transform was estimated
  expect_lt(.lam[["lam"]], 0.8)
})

test_that("an estimated boxCox() leaves a censored lnorm() endpoint's SD alone (#2410)", {
  skip_on_cran()
  .d <- .tbsData()
  .d$CENS <- as.integer(.d$DVID == "cp" & .d$DV < 1.8)
  expect_gt(sum(.d$CENS), 10)
  .d$DV[.d$CENS == 1] <- 1.8
  .ref <- .tbsFit(.tbsMod("lnorm(s1)", "add(s2)", .tbsAdd), .d)
  .lam <- .tbsFit(.tbsMod("lnorm(s1)", "add(s2) + boxCox(lam)", .tbsLam), .d)
  expect_equal(.lam[["s1"]], .ref[["s1"]], tolerance = 0.05)
})

test_that("an estimated boxCox() leaves another endpoint's ar() correlation alone (#2410)", {
  skip_on_cran()
  .d <- .tbsData(cor = 0.7)
  .cr <- "; cr <- c(0, 0.5, 1)"
  .refMod <- .tbsMod("lnorm(s1) + ar(cr)", "add(s2)", paste0(.tbsAdd, .cr))
  .lamMod <- .tbsMod(
    "lnorm(s1) + ar(cr)",
    "add(s2) + boxCox(lam)",
    paste0(.tbsLam, .cr)
  )
  .ref <- .tbsFit(.refMod, .d)
  .lam <- .tbsFit(.lamMod, .d)
  expect_equal(.lam[["s1"]], .ref[["s1"]], tolerance = 0.05)
  expect_lt(abs(.lam[["cr"]] - .ref[["cr"]]), 0.05)
})

test_that("an estimated boxCox() leaves a transformed prop() endpoint's SD alone (#2410)", {
  skip_on_cran()
  .d <- .tbsData(pcaProp = TRUE)
  .ref <- .tbsFit(.tbsMod("add(s1)", "lnorm(NA) + prop(s2)", "s2 <- 0.1"), .d)
  .lamMod <- .tbsMod(
    "add(s1) + boxCox(lam)",
    "lnorm(NA) + prop(s2)",
    "s2 <- 0.1; lam <- 1"
  )
  .lam <- .tbsFit(.lamMod, .d)
  expect_equal(.ref[["s2"]], 0.05, tolerance = 0.2)
  expect_equal(.lam[["s2"]], .ref[["s2"]], tolerance = 0.1)
})

test_that("mix() forms transformed residuals beside an estimated boxCox() (#2410)", {
  skip_on_cran()
  .f <- .tbsFit(
    .tbsMod(
      "lnorm(s1)",
      "add(s2) + boxCox(lam)",
      .tbsLam,
      "mix(tcl, p1, tcl2)",
      "tcl2 <- log(4); p1 <- 0.5"
    ),
    .tbsData(),
    mixSampleMethod = "parallel"
  )
  expect_equal(.f[["s1"]], 0.15, tolerance = 0.25)
})
