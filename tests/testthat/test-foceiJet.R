# Jet operation list (R/foceiJet.R, src/foceiJet.h): lanes of the list evaluated on jets (u, u_a, Lu) against
# symbolic derivatives, and against an independent R jet class where a guard of rxode2 acts.
.jQ <- 3L
.jS <- .jQ + 2L

# ---- reference jet class (value, q lanes, L), the guards of rxode2 as substitutions of the argument's value ----
.jet <- function(v, a = rep(0, .jQ), l = 0) structure(list(v = v, a = a, l = l), class = "jet")
.asj <- function(u) if (inherits(u, "jet")) u else .jet(u)
.jg <- c(1, 1, 1)
.un <- function(u, g0, g1, g2) .jet(g0, g1 * u$a, g1 * u$l + g2 * sum(u$a^2))
.safeLog <- function(x) {
  if (.jg[1] == 2) {
    (if (x < 0) {
      NaN
    } else if (x == 0) {
      .Machine$double.eps
    } else {
      x
    })
  } else if (.jg[1] == 1 && x <= 0) {
    .Machine$double.eps
  } else {
    x
  }
}
.div0 <- function(x) if (.jg[2] == 1 && x == 0) .Machine$double.eps else x
.powBase <- function(x, e) if (.jg[3] == 1 && e < 0 && x == 0) .Machine$double.eps else x
Ops.jet <- function(e1, e2) {
  if (missing(e2)) {
    return(if (.Generic == "-") .jet(-e1$v, -e1$a, -e1$l) else e1)
  }
  if (.Generic == "^") {
    x <- .jet(.powBase(e1$v, e2), e1$a, e1$l)
    return(.un(x, x$v^e2, e2 * x$v^(e2 - 1), e2 * (e2 - 1) * x$v^(e2 - 2)))
  }
  if (.Generic %in% c("<", "<=", ">", ">=", "==", "!=")) {
    return(get(.Generic)(.asj(e1)$v, .asj(e2)$v) * 1)
  }
  a <- .asj(e1)
  b <- .asj(e2)
  if (.Generic == "/") {
    r <- .div0(b$v)
    b <- .un(.jet(r, b$a, b$l), 1 / r, -1 / r^2, 2 / r^3)
  }
  switch(
    .Generic,
    "+" = .jet(a$v + b$v, a$a + b$a, a$l + b$l),
    "-" = .jet(a$v - b$v, a$a - b$a, a$l - b$l),
    .jet(a$v * b$v, a$v * b$a + b$v * a$a, a$v * b$l + b$v * a$l + 2 * sum(a$a * b$a))
  )
}
Math.jet <- function(x, ...) {
  v <- x$v
  switch(
    .Generic,
    exp = .un(x, exp(v), exp(v), exp(v)),
    log = {
      r <- .safeLog(v)
      .un(.jet(r, x$a, x$l), log(r), 1 / r, -1 / r^2)
    },
    sqrt = .un(x, sqrt(v), 0.5 / sqrt(v), -0.25 / v^1.5),
    abs = .un(x, abs(v), sign(v), 0),
    lgamma = .un(x, lgamma(v), digamma(v), trigamma(v)),
    digamma = .un(x, digamma(v), trigamma(v), psigamma(v, 2)),
    trigamma = .un(x, trigamma(v), psigamma(v, 2), psigamma(v, 3)),
    stop("no reference for ", .Generic)
  )
}
.refEnv <- function() {
  e <- new.env(parent = environment())
  e$psigamma <- function(x, n) .un(x, psigamma(x$v, n), psigamma(x$v, n + 1), psigamma(x$v, n + 2))
  e$expit <- function(x, lo = 0, hi = 1) {
    s <- 1 / (1 + exp(-x$v))
    lo + (hi - lo) * .un(x, s, s * (1 - s), s * (1 - s) * (1 - 2 * s))
  }
  e$logit <- function(x, lo = 0, hi = 1) {
    z <- (x - lo) / (hi - lo)
    .un(z, log(z$v / (1 - z$v)), 1 / (z$v * (1 - z$v)), (2 * z$v - 1) / (z$v * (1 - z$v))^2)
  }
  e$min <- function(x, y) if (.asj(y)$v < .asj(x)$v) .asj(y) else .asj(x)
  e$max <- function(x, y) if (.asj(y)$v > .asj(x)$v) .asj(y) else .asj(x)
  e
}
# run model lines on jets in plain R: X is (S, nIn) for one point
.refLines <- function(text, inputs, X, outputs) {
  e <- .refEnv()
  for (i in seq_along(inputs)) {
    assign(inputs[i], .jet(X[1, i], X[1 + seq_len(.jQ), i], X[.jS, i]), envir = e)
  }
  for (s in trimws(unlist(strsplit(text, "\n")))) {
    if (!nzchar(s)) {
      next
    }
    s <- sub("^([A-Za-z_.0-9]+)\\s*(~|=)", "\\1 <- ", s)
    suppressWarnings(eval(parse(text = s), e))
  }
  vapply(
    outputs,
    function(o) {
      j <- .asj(get(o, e))
      c(j$v, j$a, j$l)
    },
    numeric(.jS)
  )
}
.sameNum <- function(x, y, tol = 1e-12) {
  # relative to the largest entry of the lanes of this output (a lane may cancel to almost zero)
  sc <- max(abs(y[is.finite(y)]), 1e-300)
  ok <- ifelse(
    is.na(x) | is.na(y),
    is.na(x) & is.na(y),
    ifelse(is.infinite(x) | is.infinite(y), x == y, abs(x - y) <= tol * sc)
  )
  all(ok)
}
.randJets <- function(nIn, nPts, pos = seq_len(nIn)) {
  X <- array(rnorm(.jS * nIn * nPts), c(.jS, nIn, nPts))
  for (i in pos) {
    X[1, i, ] <- runif(nPts, 0.4, 2)
  }
  X
}

test_that("the operation list equals symbolic derivatives on three models", {
  skip_if_not_installed("rxode2")
  set.seed(1496)
  rxopt <- function(txt) {
    r <- tryCatch(
      suppressMessages(utils::capture.output(o <- rxode2::rxOptExpr(txt, "jet test"))),
      error = function(e) NULL
    )
    if (is.null(r) || !is.character(o)) txt else o
  }
  # f' list: first derivatives of the expressions with respect to every input
  lists <- function(ex, vars) {
    d1 <- unlist(
      lapply(names(ex), function(n) {
        s <- lapply(vars, function(v) D(ex[[n]], v))
        names(s) <- paste0("d_", n, "_", vars)
        s
      }),
      recursive = FALSE
    )
    d1
  }
  models <- list(
    theo = list(
      vars = c("depot", "central", "tka", "tcl", "tv", "eta1", "eta2", "eta3"),
      ex = list(
        fd = quote(-exp(tka + eta1) * depot),
        fc = quote(exp(tka + eta1) * depot - exp(tcl + eta2) / exp(tv + eta3) * central),
        cp = quote(central / exp(tv + eta3))
      )
    ),
    ir = list(
      vars = c("depot", "central", "resp", "tka", "tcl", "tv", "tkin", "tkout", "tic", "eta1", "eta2", "eta3"),
      ex = list(
        fd = quote(-exp(tka + eta1) * depot),
        fc = quote(exp(tka + eta1) * depot - exp(tcl + eta2) / exp(tv + eta3) * central),
        fr = quote(exp(tkin) * (1 - 0.9 * (central / exp(tv + eta3)) / (exp(tic) + central / exp(tv + eta3))) -
          exp(tkout) * resp),
        sq = quote(sqrt(resp * resp + 1) * central^2 / (1 + resp^3))
      )
    ),
    mm = list(
      vars = c("A", "tvm", "tkm", "tl", "tv", "eta1", "eta2", "eta3", "yy"),
      ex = list(
        fa = quote(-exp(tvm + eta1) * A / (exp(tkm + eta2) + A)),
        ll = quote(yy * log(exp(tl + eta3) * A / exp(tv)) - exp(tl + eta3) * A / exp(tv) - lgamma(yy + 1))
      )
    )
  )
  W <- list()
  for (nm in names(models)) {
    m <- models[[nm]]
    f1 <- lists(m$ex, m$vars)
    txt <- paste(
      paste0(names(f1), " = ", vapply(f1, function(e) paste(deparse(e, width.cutoff = 500L), collapse = ""), "")),
      collapse = "\n"
    )
    txt <- rxopt(txt)
    nPts <- 60L
    X <- .randJets(length(m$vars), nPts, setdiff(seq_along(m$vars), if (nm == "mm") length(m$vars) else integer(0)))
    if (nm == "mm") {
      X[1, length(m$vars), ] <- sample(0:6, nPts, TRUE)
    }
    # twice: every input a jet, and the thetas (no eta) plain: lanes zero, the operations on them value only
    for (pl in c(FALSE, TRUE)) {
      th <- if (pl) grep("^t", m$vars, value = TRUE) else character(0)
      if (pl) {
        X[-1, match(th, m$vars), ] <- 0
      }
      prog <- .foceiJetCompile(txt, m$vars, names(f1), plain = th)
      expect_false(is.null(prog), info = nm)
      # symbolic first and second derivatives of every f' element, chain rule onto the jet lanes
      sy <- lapply(f1, function(e) list(e, lapply(m$vars, function(v) D(e, v))))
      sy <- lapply(sy, function(z) {
        list(z[[1]], z[[2]], lapply(z[[2]], function(g) lapply(m$vars, function(v) D(g, v))))
      })
      Y <- .foceiJetEval(prog, X)
      worst <- 0
      for (p in seq_len(nPts)) {
        en <- as.list(setNames(X[1, , p], m$vars))
        for (j in seq_along(f1)) {
          F <- sy[[j]]
          g <- vapply(F[[2]], eval, 0, en)
          H <- vapply(seq_along(m$vars), function(i) vapply(F[[3]][[i]], eval, 0, en), numeric(length(m$vars)))
          ref <- c(
            eval(F[[1]], en),
            vapply(seq_len(.jQ), function(a) sum(g * X[1 + a, , p]), 0),
            sum(g * X[.jS, , p]) + sum(H * crossprod(X[1 + seq_len(.jQ), , p]))
          )
          ok <- .sameNum(Y[, j, p], ref)
          if (!ok) {
            print(rbind(got = Y[, j, p], ref = ref))
          }
          expect_true(ok, info = paste(nm, names(f1)[j], "point", p))
          worst <- max(worst, max(abs(Y[, j, p] - ref)) / max(abs(ref), 1e-300), na.rm = TRUE)
        }
      }
      if (!pl) {
        # negations left to the consumer: the signed outputs are the same numbers
        progS <- .foceiJetCompile(txt, m$vars, names(f1), foldSigns = TRUE)
        expect_lt(length(progS$op), length(prog$op) + 1L)
        YS <- .foceiJetEval(progS, X) * rep(progS$sign, each = .jS)
        expect_true(all(vapply(seq_len(nPts), function(p) .sameNum(YS[,, p], Y[,, p]), NA)))
      }
      # repeated evaluation and four threads give identical numbers; the plain list gives the values
      expect_identical(.foceiJetEval(prog, X), Y)
      expect_identical(.foceiJetEval(prog, X, threads = 4L), Y)
      Xp <- X[1, , ]
      expect_equal(unname(.foceiJetEvalPlain(prog, Xp)), unname(Y[1, , ]), tolerance = 1e-14) # x * (1 / y) against x / y
      W[[paste0(nm, if (pl) "-plain" else "")]] <- worst
    }
  }
  message("worst relative error: ", paste(names(W), format(unlist(W), digits = 2), collapse = "  "))
  # points where a guard acts (rxode2's _div0 on the denominator, _safe_log on the argument): the same
  # semantics in the reference jet class
  m <- models$mm
  f1 <- lists(m$ex, m$vars)
  txt <- rxopt(paste(
    paste0(names(f1), " = ", vapply(f1, function(e) paste(deparse(e, width.cutoff = 500L), collapse = ""), "")),
    collapse = "\n"
  ))
  prog <- .foceiJetCompile(txt, m$vars, names(f1))
  X <- .randJets(length(m$vars), 2L, 2:8)
  X[1, 1, ] <- c(0, -exp(X[1, 3, 2] + X[1, 7, 2])) # A = 0 (lam = 0, log guard), Km + A = 0 exactly
  X[1, 9, ] <- 3
  for (g in list(c(1L, 1L, 1L), c(2L, 1L, 1L), c(1L, 0L, 1L))) {
    .jg <<- g
    Y <- .foceiJetEval(prog, X, g)
    for (p in 1:2) {
      ref <- .refLines(txt, m$vars, X[,, p], names(f1))
      expect_true(.sameNum(Y[,, p], ref), info = paste("guard point", p, paste(g, collapse = "")))
    }
  }
  .jg <<- c(1, 1, 1)
  expect_false(isTRUE(all.equal(.foceiJetEval(prog, X, c(1L, 1L, 1L)), .foceiJetEval(prog, X, c(1L, 0L, 1L)))))
})

test_that("every operation of the list, guards included, equals the reference jets", {
  set.seed(7)
  inputs <- c("x", "y", "z")
  txt <- paste(
    c(
      "u1 = log(x)",
      "u2 = y^-2",
      "u3 = 1/z",
      "u4 = x^2.5",
      "u5 = x^3",
      "u6 = sqrt(x)",
      "u7 = abs(y - 1)",
      "u8 = lgamma(x + 1)",
      "u9 = digamma(x) + trigamma(x)",
      "u10 = psigamma(x, 2)",
      "u11 = expit(y)",
      "u12 = logit(x / (1 + x))",
      "u13 = min(x, y) + max(x, z)",
      "u14 = (x < y) * x + (x >= y) * y + (z == 0)",
      "u15 = ((x > 0 && y > 0) || z < 0) * x",
      "u16 = 2 - -x * 1.5 / 4 + y / z",
      "u17 = expit(y, 1, 3) + logit(x / 4, 0, 2)",
      "u18 = exp(x * y) * x^-1 + (x + y)^2 - 2^3 + x - x",
      "u19 = (x != y) + !(x > y) + (x <= z)"
    ),
    collapse = "\n"
  )
  prog <- .foceiJetCompile(txt, inputs)
  progZ <- .foceiJetCompile(txt, inputs, plain = "z") # z has no derivative lanes
  expect_false(is.null(prog))
  expect_identical(prog$outputs, paste0("u", 1:19))
  pts <- list(c(0.7, 1.3, -0.4), c(0, 0.5, 2), c(1.5, 0, 0), c(-0.3, -2, 0.9), c(2, 1, 1))
  for (g in list(c(1L, 1L, 1L), c(2L, 1L, 1L), c(0L, 0L, 0L), c(1L, 0L, 0L))) {
    .jg <<- g
    X <- array(rnorm(.jS * 3 * length(pts)), c(.jS, 3, length(pts)))
    for (p in seq_along(pts)) {
      X[1, , p] <- pts[[p]]
    }
    Y <- .foceiJetEval(prog, X, g)
    X[-1, 3, ] <- 0
    Yz <- .foceiJetEval(progZ, X, g)
    Y0 <- .foceiJetEval(prog, X, g)
    # without a guard an exact zero in a denominator gives Inf * 0 = NaN in the reference's lanes: finite points only
    for (p in if (g[2] == 0L || g[3] == 0L) c(1L, 4L, 5L) else seq_along(pts)) {
      for (o in prog$outputs) {
        if (o == "u6" && X[1, 1, p] == 0) {
          # a root of zero: the derivative's own division is guarded, as in the compiled companion, so the lanes are
          # finite (the reference's would be Inf, and Inf * 0 = NaN)
          expect_true(all(is.finite(Y0[, o, p])), info = paste(o, "point", p, paste(g, collapse = "")))
          expect_true(all(is.finite(Yz[, o, p])), info = paste(o, "plain z, point", p, paste(g, collapse = "")))
          next
        }
        ref <- .refLines(txt, inputs, X[,, p], o)
        # a NaN on both sides is equal
        expect_true(.sameNum(Y0[, o, p], ref[, 1]), info = paste(o, "point", p, paste(g, collapse = "")))
        expect_true(.sameNum(Yz[, o, p], ref[, 1]), info = paste(o, "plain z, point", p, paste(g, collapse = "")))
      }
    }
  }
  .jg <<- c(1, 1, 1)
})

test_that("what the list does not cover is declined by name", {
  why <- function(txt) {
    expect_null(.foceiJetCompile(txt, c("x", "y")))
    .foceiAnalyticWhy$detail
  }
  expect_match(why("u = x^y"), "variable exponent")
  expect_match(why("u = ifelse(x > 0, x, y)"), "ifelse")
  expect_match(why("u = sin(x)"), "sin")
  expect_match(why("u = besselJ(x, 1)"), "besselJ")
  expect_match(why("if (x > 0) {\nu = x\n}"), "control flow")
  expect_match(why("u = x + w"), "undefined variable 'w'")
  expect_null(.foceiAnalyticNote(NULL))
})

test_that("the list in three groups gives the same values", {
  .txt <- "e~exp(p+h)\nu=e*x\nv=e/(1+d)\nw=log(x)*d+e"
  .p <- .foceiJetCompile(.txt, c("x", "h", "p", "d"), c("u", "v", "w"), plain = c("p", "d"))
  .o <- .foceiJetOrder(.p, c("x", "d"), 1L)
  # exp(p + h) reads parameters alone; u is read by every call
  expect_equal(.o$nPre, 2L)
  expect_equal(.o$nEq, 3L)
  .X <- array(0, c(3L, 4L, 1L))
  .X[,, 1] <- cbind(c(1.5, 0.3, 0.2), c(0.1, 1, 0), c(0.4, 0, 0), c(2, 0, 0))
  expect_identical(.foceiJetEval(.o, .X), .foceiJetEval(.p, .X))
  # rxode2's power functions and constants
  .q <- .foceiJetCompile("u=Rx_pow_di(x,2)+M_2PI*Rx_pow(x,0.5)", "x")
  expect_equal(.foceiJetEval(.q, array(c(4, 1, 0), c(3L, 1L, 1L)))[, 1, 1], c(16 + 4 * pi, 8 + pi / 2, 2 - pi / 16))
})

test_that("one lane of jets gives the Hessian of the log-density from the first and second order states", {
  # the engine's callback of the second-order inner model: b' H b with one lane along b, sigma = b' S2 b
  .p <- .foceiJetCompile(
    "f=x/exp(tv+e2)\nr=(a+b*f)^2\nL=-0.5*(log(2*pi)+log(r)+(DV-f)^2/r)",
    c("x", "e1", "e2", "tv", "a", "b", "DV"),
    "L",
    c("tv", "a", "b", "DV")
  )
  .xf <- quote(2 + 0.3 * e1 + 0.2 * e2 + 0.1 * e1 * e2 + 0.05 * e1^2)
  .e1 <- 0.4
  .e2 <- 0.7
  .S <- c(0.3 + 0.1 * .e2 + 0.1 * .e1, 0.2 + 0.1 * .e1)
  .S2 <- matrix(c(0.1, 0.1, 0.1, 0), 2)
  .pass <- function(b) {
    .X <- array(0, c(3L, 7L, 1L))
    .X[1, 1, 1] <- eval(.xf, list(e1 = .e1, e2 = .e2))
    .X[2, 1, 1] <- sum(b * .S)
    .X[3, 1, 1] <- sum(outer(b, b) * .S2)
    .X[1, 2:3, 1] <- c(.e1, .e2)
    .X[2, 2:3, 1] <- b
    .X[1, 4:7, 1] <- c(1.2, 0.7, 0.1, 3.3)
    unname(.foceiJetEval(.p, .X)[3, 1, 1])
  }
  .sym <- quote(-0.5 * (log(2 * pi) + log((0.7 + 0.1 * (XF / exp(1.2 + e2)))^2) +
    (3.3 - XF / exp(1.2 + e2))^2 / (0.7 + 0.1 * (XF / exp(1.2 + e2)))^2))
  .sym <- do.call(substitute, list(.sym, list(XF = .xf)))
  .H <- function(i, j) eval(D(D(.sym, c("e1", "e2")[i]), c("e1", "e2")[j]), list(e1 = .e1, e2 = .e2))
  .d1 <- .pass(c(1, 0))
  .d2 <- .pass(c(0, 1))
  expect_equal(.d1, .H(1, 1), tolerance = 1e-12)
  expect_equal(.d2, .H(2, 2), tolerance = 1e-12)
  expect_equal((.pass(c(1, 1)) - .d1 - .d2) / 2, .H(1, 2), tolerance = 1e-12)
})

test_that("lgamma1p(x) is lgamma(1 + x)", {
  .p <- .foceiJetCompile("u=lgamma1p(x)", "x")
  .q <- .foceiJetCompile("u=lgamma(1+x)", "x")
  .X <- array(c(2.5, 0.3, 0.2), c(3L, 1L, 1L))
  expect_identical(.foceiJetEval(.p, .X), .foceiJetEval(.q, .X))
})

test_that("log1p(x) is log(1 + x)", {
  .p <- .foceiJetCompile("u=log1p(x)", "x")
  .q <- .foceiJetCompile("u=log(1+x)", "x")
  .X <- array(c(2.5, 0.3, 0.2), c(3L, 1L, 1L))
  expect_identical(.foceiJetEval(.p, .X), .foceiJetEval(.q, .X))
})
