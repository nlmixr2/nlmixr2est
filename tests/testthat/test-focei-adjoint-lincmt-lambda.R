# adjointGrad = TRUE on linCmt() models with an estimated boxCox/yeoJohnson lambda, which moves the prediction, the
# transformed data and, with propT()/powT(), the variance.

.lcLamModel <- function(err, sg) {
  eval(str2lang(paste0(
    "function() {\n ini({\ntcl <- 1\ntv <- 3.45\neta.cl ~ 0.09\neta.v ~ 0.05\n",
    paste(sg, collapse = "\n"),
    "\n })\n model({\ncl <- exp(tcl + eta.cl)\nv <- exp(tv + eta.v)\ncp <- linCmt()\ncp ~ ",
    err,
    "\n })\n }"
  )))
}

.lcLamDat <- function(n = 6L) {
  .t <- c(0.5, 1, 2, 4, 7, 12, 24)
  do.call(
    rbind,
    lapply(seq_len(n), function(i) {
      .dv <- 3.2 * exp(-0.09 * .t) * (1 + 0.25 * sin(i + seq_along(.t)))
      rbind(
        data.frame(ID = i, TIME = 0, DV = NA, AMT = 100, EVID = 1),
        data.frame(ID = i, TIME = .t, DV = .dv, AMT = 0, EVID = 0)
      )
    })
  )
}

.lcLamModels <- list(
  boxCox = .lcLamModel("add(add.sd) + boxCox(lam)", c("add.sd <- 0.3", "lam <- 0.4")),
  boxCoxProp = .lcLamModel(
    "add(add.sd) + prop(prop.sd) + boxCox(lam)",
    c("add.sd <- 0.3", "prop.sd <- 0.2", "lam <- 0.4")
  ),
  yeoJohnson = .lcLamModel("add(add.sd) + yeoJohnson(lam)", c("add.sd <- 0.3", "lam <- 0.6")),
  # the variance reads the transformed prediction, so lambda moves it too
  propT = .lcLamModel(
    "add(add.sd) + propT(prop.sd) + boxCox(lam)",
    c("add.sd <- 0.3", "prop.sd <- 0.2", "lam <- 0.4")
  )
)

for (.n in names(.lcLamModels)) {
  test_that(
    paste("adjointGrad serves an estimated lambda of a linCmt() model: the gradient equals the forward one:", .n),
    {
      skip_on_cran()
      skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
      .d <- .lcLamDat()
      for (.est in c("focei", "foce", "focep")) {
        .a <- .lcAdjFit(.lcLamModels[[.n]], .d, TRUE, est = .est, shift = 0.01)
        .f <- .lcAdjFit(.lcLamModels[[.n]], .d, FALSE, est = .est, shift = 0.01)
        expect_gt(.a$n, 0L, label = .est)
        expect_lt(.lcAdjRel(.a, .f), 1e-7, label = .est)
      }
    }
  )
}

test_that("the gradient of an estimated lambda of a linCmt() model equals central differences", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .d <- .lcLamDat()
  for (.est in c("focei", "foce")) {
    for (.n in c("boxCoxProp", "propT")) {
      .lab <- paste(.est, .n)
      .a <- .lcAdjFit(.lcLamModels[[.n]], .d, TRUE, est = .est, shift = 0.01, fd = TRUE)
      expect_gt(.a$n, 0L, label = .lab)
      expect_lt(max(abs(.a$g - .a$fd) / (abs(.a$fd) + 1)), 1e-4, label = .lab)
    }
  }
})

test_that("an estimated lambda of a linCmt() model with LIMIT data keeps the forward gradient", {
  skip_on_cran()
  skip_if_not(isTRUE(.foceiLinCmtAdjOk()), "no linCmt() costate sweep")
  .d <- .lcLamDat()
  .d$CENS <- as.integer(.d$EVID == 0 & .d$TIME == 24)
  .d$LIMIT <- ifelse(.d$CENS == 1L, 0.01, NA)
  .a <- .lcAdjFit(.lcLamModels$boxCox, .d, TRUE, shift = 0.01)
  expect_equal(.a$n, 0L)
  expect_true(any(grepl("estimated lambda with LIMIT", .a$msg, fixed = TRUE)))
})
