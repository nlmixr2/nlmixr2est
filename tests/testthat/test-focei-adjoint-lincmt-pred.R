# adjointGrad = TRUE on linCmt() models whose prediction is a function of the concentration: a transformed endpoint or an
# expression in linCmt().

# a one-compartment model with `cp`, a function of the concentration c0, as the prediction, `err` its residual error and `sg` the error parameters
.lcPredModel <- function(err, sg = "add.sd <- 0.3", cp = "c0", extra = character(0)) {
  eval(str2lang(paste0(
    "function() {\n ini({\ntka <- 0.1\ntcl <- 1\ntv <- 3.45\neta.ka ~ 0.09\neta.cl ~ 0.09\neta.v ~ 0.05\n",
    paste(sg, collapse = "\n"),
    "\n })\n model({\nka <- exp(tka + eta.ka)\ncl <- exp(tcl + eta.cl)\nv <- exp(tv + eta.v)\n",
    paste(c(extra, "c0 <- linCmt()", paste("cp <-", cp), paste("cp ~", err)), collapse = "\n"),
    "\n })\n }"
  )))
}

.lcPredDat <- function(n = 6L) {
  .t <- c(0.5, 1, 2, 4, 7, 12, 24, 36)
  .d <- do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .dv <- 3 * exp(-0.1 * .t) * (1 - exp(-1.2 * .t)) * (1 + 0.25 * sin(i + seq_along(.t))) + 0.1
      rbind(
        data.frame(ID = i, TIME = c(0, 10), DV = NA, AMT = 100, EVID = 1, CMT = 1, WT = 60 + 3 * i),
        data.frame(ID = i, TIME = .t, DV = .dv, AMT = 0, EVID = 0, CMT = 2, WT = 60 + 3 * i)
      )
    })
  )
  .d[order(.d$ID, .d$TIME, -.d$EVID), ]
}

.lcPredModels <- list(
  lnorm = .lcPredModel("lnorm(add.sd)"),
  lnormProp = .lcPredModel("lnorm(add.sd) + prop(prop.sd)", c("add.sd <- 0.3", "prop.sd <- 0.1")),
  logit = .lcPredModel("logitNorm(add.sd, 0, 12)"),
  boxCox = .lcPredModel(
    "add(add.sd) + prop(prop.sd) + boxCox(lam)",
    c("add.sd <- 0.3", "prop.sd <- 0.2", "lam <- fix(0.4)")
  ),
  yeoJohnson = .lcPredModel("add(add.sd) + yeoJohnson(lam)", c("add.sd <- 0.3", "lam <- fix(0.6)")),
  scaled = .lcPredModel("add(add.sd) + prop(prop.sd)", c("add.sd <- 0.3", "prop.sd <- 0.2"), cp = "70 * c0 / WT"),
  squared = .lcPredModel("add(add.sd)", cp = "sqrt(1 + c0^2)")
)

for (.n in names(.lcPredModels)) {
  test_that(paste("adjointGrad serves a function of linCmt(): the gradient equals the forward one:", .n), {
    skip_on_cran()
    skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
    .d <- .lcPredDat()
    for (.est in c("focei", "foce", "focep")) {
      .a <- .lcAdjFit(.lcPredModels[[.n]], .d, TRUE, est = .est, shift = 0.01)
      .f <- .lcAdjFit(.lcPredModels[[.n]], .d, FALSE, est = .est, shift = 0.01)
      expect_gt(.a$n, 0L, label = .est)
      expect_lt(.lcAdjRel(.a, .f), 1e-7, label = .est)
    }
  })
}

test_that("the gradient of a transformed linCmt() prediction equals central differences", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .d <- .lcPredDat()
  for (.est in c("focei", "foce")) {
    .a <- .lcAdjFit(.lcPredModels$boxCox, .d, TRUE, est = .est, shift = 0.01, fd = TRUE)
    expect_gt(.a$n, 0L, label = .est)
    expect_lt(max(abs(.a$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = .est)
  }
})

test_that("a prediction that moves with a parameter besides linCmt() declines with its reason", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .why <- function(...) attr(.foceiLinCmtAdjOk(rxode2::rxode2(.lcPredModel("add(add.sd)", ...))), "reason")
  expect_match(
    .why(sg = c("add.sd <- 0.3", "eta.b ~ 0.1"), cp = "c0 * exp(eta.b)"),
    "an eta in the prediction",
    fixed = TRUE
  )
  expect_match(
    .why(sg = c("add.sd <- 0.3", "tb <- 0.1"), cp = "c0 + tb"),
    "an estimated theta in the prediction",
    fixed = TRUE
  )
  expect_match(.why(cp = "c0 + central"), "not a pure linCmt() model", fixed = TRUE)
})
