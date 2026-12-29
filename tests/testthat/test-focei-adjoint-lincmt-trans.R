# adjointGrad = TRUE on linCmt() models in another parameterization than clearances and volumes: the slots of the
# costate sweep are the clearances and volumes written in the model's own parameters (.foceiLinCmtClV()).

# every parameterization rxode2lincmt has: typical values, and the `trans` it is translated to
.lcTrans <- list(
  k1 = list(trans = 2L, par = c(k = 0.086, v = 31.5)),
  alpha1 = list(trans = 11L, par = c(alpha = 0.086, v = 31.5)),
  a1 = list(trans = 10L, par = c(alpha = 0.086, a = 0.032)),
  k2 = list(trans = 2L, par = c(k = 0.086, v = 31.5, k12 = 0.052, k21 = 0.034)),
  vss2 = list(trans = 3L, par = c(cl = 2.7, v = 31.5, q = 1.65, vss = 80)),
  k21 = list(trans = 4L, par = c(alpha = 0.153, beta = 0.019, k21 = 0.034, v = 31.5)),
  aob = list(trans = 5L, par = c(alpha = 0.153, beta = 0.019, aob = 8, v = 31.5)),
  alpha2 = list(trans = 11L, par = c(alpha = 0.153, v = 35, beta = 0.019, b = 0.0035)),
  a2 = list(trans = 10L, par = c(alpha = 0.153, a = 0.028, beta = 0.019, b = 0.0035)),
  k3 = list(trans = 2L, par = c(k = 0.086, v = 31.5, k12 = 0.052, k21 = 0.034, k13 = 0.04, k31 = 0.2)),
  alpha3 = list(trans = 11L, par = c(alpha = 0.5, v = 50, beta = 0.1, b = 0.008, gamma = 0.01, c = 0.002)),
  a3 = list(trans = 10L, par = c(alpha = 0.5, a = 0.02, beta = 0.1, b = 0.008, gamma = 0.01, c = 0.002))
)

# the model of one entry, with an eta on every parameter
.lcTransModel <- function(par, oral = FALSE, err = "add(add.sd)") {
  if (oral) {
    par <- c(par, ka = 1.1)
  }
  .n <- names(par)
  eval(str2lang(paste0(
    "function() {\n ini({\n",
    paste0("t", .n, " <- ", signif(log(par), 5), "\n", "eta.", .n, " ~ 0.04", collapse = "\n"),
    "\nadd.sd <- 0.3",
    if (grepl("prop.sd", err, fixed = TRUE)) "\nprop.sd <- 0.2",
    "\n })\n model({\n",
    paste0(.n, " <- exp(t", .n, " + eta.", .n, ")", collapse = "\n"),
    "\ncp <- linCmt()\ncp ~ ",
    err,
    "\n })\n }"
  )))
}

.lcTransDat <- function(oral = FALSE, rate = 0, n = 6L) {
  .t <- c(0.5, 1, 2, 4, 7, 12, 24, 36)
  do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .dv <- 3 * exp(-0.12 * .t) * (1 + 0.25 * sin(i + seq_along(.t))) + 0.2
      rbind(
        data.frame(ID = i, TIME = c(0, 10), DV = NA, AMT = 100, EVID = 1, CMT = 1, RATE = rate),
        data.frame(ID = i, TIME = .t, DV = .dv, AMT = 0, EVID = 0, CMT = if (oral) 2 else 1, RATE = 0)
      )
    })
  ) |>
    (\(d) d[order(d$ID, d$TIME, -d$EVID), ])()
}

# the parameterization a model is translated to
.lcTransOf <- function(ui) {
  .s <- ui$loadPruneSens
  as.integer(as.numeric(paste(.rxFoceiCarryPredArgs(ui, .s)[[8L]])))
}

test_that("the clearances and volumes of every linCmt() parameterization give the same concentrations", {
  .ev <- rxode2::et(amt = 100, cmt = 1) |> rxode2::et(c(0.5, 2, 8, 24, 48))
  .cp <- function(par) {
    .m <- rxode2::rxode2(paste0("cp <- linCmt(", paste(names(par), collapse = ", "), ")"))
    rxode2::rxSolve(.m, par, .ev, returnType = "data.frame")$cp
  }
  for (.n in names(.lcTrans)) {
    .par <- .lcTrans[[.n]]$par
    .ncmt <- length(.par) %/% 2L
    # the kernel's argument order: p1, v1, p2, ...; k21 and aob models are written alpha, beta, <p3>, v
    .ord <- if (.n %in% c("k21", "aob")) c(1L, 4L, 2L, 3L) else seq_along(.par)
    .p <- as.list(c(unname(.par[.ord]), numeric(7L - length(.par))))
    .clv <- unlist(.foceiLinCmtClV(.p, .ncmt, .lcTrans[[.n]]$trans))[seq_len(2L * .ncmt)]
    names(.clv) <- c("cl", "v", "q", "vp", "q2", "vp2")[seq_along(.clv)]
    expect_equal(.cp(.clv), .cp(.par), tolerance = 1e-10, label = .n)
  }
})

test_that("only the parameterizations rxode2lincmt has are converted", {
  for (.e in .lcTrans) {
    expect_true(.foceiLinCmtTransOk(length(.e$par) %/% 2L, .e$trans))
  }
  expect_false(.foceiLinCmtTransOk(3L, 4L))
  expect_false(.foceiLinCmtTransOk(1L, 3L))
  expect_false(.foceiLinCmtTransOk(2L, 7L))
})

test_that("a theta without its eta declines, also where the clearances and volumes cancel it", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  # k12 is 0 when alpha and beta are equal, but cl and v still read b
  .f <- function() {
    ini({ tal <- -2; ta <- -4; tb <- -5; eta.al ~ 0.1; eta.a ~ 0.1; add.sd <- 0.3 })
    model({
      alpha <- exp(tal + eta.al); a <- exp(ta + eta.a); beta <- alpha; b <- exp(tb)
      cp <- linCmt(); cp ~ add(add.sd)
    })
  }
  expect_match(attr(.foceiLinCmtAdjOk(rxode2::rxode2(.f)), "reason"), "not mu-referenced", fixed = TRUE)
})

for (.n in names(.lcTrans)) {
  test_that(paste("adjointGrad serves the linCmt() parameterization: the gradient equals the forward one:", .n), {
    skip_on_cran()
    skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
    .oral <- .n %in% c("k1", "vss2", "k3")
    .err <- if (.n %in% c("k2", "a1")) "add(add.sd) + prop(prop.sd)" else "add(add.sd)"
    .f <- .lcTransModel(.lcTrans[[.n]]$par, .oral, .err)
    expect_identical(.lcTransOf(rxode2::rxode2(.f)), .lcTrans[[.n]]$trans)
    .d <- .lcTransDat(.oral, if (.n %in% c("aob", "a3")) 50 else 0)
    .a <- .lcAdjFit(.f, .d, TRUE, shift = 0.01)
    .r <- .lcAdjFit(.f, .d, FALSE, shift = 0.01)
    expect_gt(.a$n, 0L)
    expect_lt(.lcAdjRel(.a, .r), 1e-7)
  })
}

for (.n in c("k2", "alpha2")) {
  test_that(paste("the gradient equals central differences, for FOCEI and FOCE:", .n), {
    skip_on_cran()
    skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
    .f <- .lcTransModel(.lcTrans[[.n]]$par, FALSE, "add(add.sd) + prop(prop.sd)")
    .d <- .lcTransDat()
    for (.est in c("focei", "foce")) {
      .a <- .lcAdjFit(.f, .d, TRUE, est = .est, shift = 0.01, fd = TRUE)
      expect_gt(.a$n, 0L, label = .est)
      expect_lt(max(abs(.a$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = .est)
    }
  })
}

test_that("a rate constant that is always 0 declines with its reason", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .f <- function() {
    ini({ tk <- -2; tv <- 3.45; tk21 <- -3; eta.k ~ 0.1; eta.v ~ 0.1; eta.k21 ~ 0.1; add.sd <- 0.3 })
    model({
      k <- exp(tk + eta.k); v <- exp(tv + eta.v); k12 <- 0; k21 <- exp(tk21 + eta.k21)
      cp <- linCmt(); cp ~ add(add.sd)
    })
  }
  expect_match(attr(.foceiLinCmtAdjOk(rxode2::rxode2(.f)), "reason"), "always 0", fixed = TRUE)
})
