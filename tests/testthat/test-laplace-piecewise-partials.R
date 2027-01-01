nmTest({
  # An ifelse() guard (the residual-error floor of a dnorm()/prop() log-density) is differentiated
  # piece by piece: the conditions are step functions, so d ifelse(c, a, b) = ifelse(c, da, db).
  skip_if_not_installed("symengine")
  S <- symengine::S
  toRx <- function(.l) {
    force(.l)
    rxode2::rxFromSE(.l)
  }
  # evaluate rx text in R, after the lines of the shared temporaries it reads
  evalRx <- function(txt, theta, u1, dv = 1.3, defs = character(0)) {
    .e <- list2env(list(
      THETA = theta,
      rx_u1_ = u1,
      DV = dv,
      Rx_pow_di = function(a, b) a^b,
      Rx_pow = function(a, b) a^b,
      M_LN_SQRT_2PI = 0.5 * log(2 * pi)
    ))
    for (.d in defs) {
      eval(parse(text = sub("~", "<-", .d, fixed = TRUE)), .e)
    }
    eval(parse(text = txt), .e)
  }
  # the guards rxode2 writes around a combined additive + proportional standard deviation
  sdTxt <- "sqrt((rx_u1_*THETA_5_)^2 + THETA_6_^2)"
  g1 <- sprintf("ifelse(rxLeq(1e+30*%s, 0), 1, %s)", sdTxt, sdTxt)
  g2 <- sprintf(
    "ifelse(rxLeq(1e+30*%s, 0), %s, ifelse(rxLt(1e+30*%s, 59116542643.3957), 5.91165426433957e-20, %s))",
    g1,
    g1,
    g1,
    g1
  )
  G <- S(sprintf("-0.5*((DV - rx_u1_)/%s)^2 - log(%s) - 0.9189385", g2, g2))
  sp <- list(G = G, syms = c("rx_u1_", "THETA_5_", "THETA_6_"))

  test_that("the pieces of a guarded expression rebuild its value on every branch", {
    .tr <- .foceiPw(G)
    # a sum: one tree per term that holds an ifelse(), the other terms together
    expect_length(.tr, 3L)
    .txt <- .foceiPwText(.tr, toRx)
    expect_false(grepl("Subs", .txt, fixed = TRUE))
    for (.th in list(c(0, 0, 0, 0, 0.2, 0.7), c(0, 0, 0, 0, 0, 0), c(0, 0, 0, 0, 1e-25, 0))) {
      expect_equal(evalRx(.txt, .th, 0.9), evalRx(toRx(G), .th, 0.9), tolerance = 1e-12)
    }
    # an expression without ifelse() is one piece, written as before
    .p <- S("THETA_5_*rx_u1_^2")
    expect_identical(
      .foceiPwApply(.foceiPw(.p), function(.e) symengine::D(.e, S("rx_u1_")), toRx),
      toRx(symengine::D(.p, S("rx_u1_")))
    )
  })

  test_that("a term with too many independent ifelse() is hoisted, not left to the Subs() path", {
    .x <- S(paste0("(DV - u0)^2*", paste(sprintf("ifelse(rxLt(u0*x%d, 0), u0, x%d^2)", 1:7, 1:7), collapse = "*")))
    .p <- .foceiPw(.x)
    expect_length(.p, 1L)
    expect_length(.p[[1]]$defs, 7L)
    .d <- function(.e) symengine::D(symengine::D(.e, S("u0")), S("x1"))
    .txt <- .foceiPwApply(.p, .d, toRx)
    expect_false(grepl("Subs|Derivative|rx_pw", .txt))
    .ref <- toRx(.d(.x))
    .env <- list(Rx_pow_di = function(a, b) a^b, Rx_pow = function(a, b) a^b, rxLt = function(a, b) a < b)
    for (.u in c(-0.7, 0.4, 1.3)) {
      .e <- list2env(c(
        list(DV = 1.3, u0 = .u),
        as.list(stats::setNames(c(0.3, -0.5, 1.1, -0.2, 0.8, 0.6, -0.9), paste0("x", 1:7))),
        .env
      ))
      expect_equal(eval(parse(text = .txt), .e), eval(parse(text = .ref), .e), tolerance = 1e-12)
    }
    # within the limit it splits into pieces
    .y <- S(paste(sprintf("ifelse(rxLt(x%d, 0), 1, x%d)", 1:6, 1:6), collapse = "*"))
    expect_false(is.null(.foceiPw(.y)[[1]]$cond))
    # a model symbol shaped like a hoisted name keeps the term whole
    .z <- S(paste0("rx_pwp1_*", symengine::get_str(.x)))
    expect_identical(symengine::get_str(.foceiPw(.z)[[1]]$e), symengine::get_str(.z))
  })

  test_that("the piecewise partials equal symengine's derivatives with the step derivatives dropped", {
    .lp <- .foceiLapPartials(sp, 3L, toRx)
    expect_false(any(grepl("Subs|Derivative", c(.lp, attr(.lp, "defs")))))
    if (.rxHasSeShare()) {
      # the pieces are written on the shared graph
      expect_true(any(grepl("ifelse(", .lp, fixed = TRUE) & grepl("rx_expr_L", .lp, fixed = TRUE)))
    }
    .D <- function(.e, .s) symengine::D(.e, S(.s))
    .ref <- function(.nm) {
      .i <- as.integer(strsplit(sub("^rx_Lp[123]_(.*)_$", "\\1", .nm), "_")[[1]])
      .e <- G
      for (.k in .i) {
        .e <- .D(.e, sp$syms[.k])
      }
      toRx(.e)
    }
    # the guard inactive (a regular standard deviation), and the floor at 0 / below 1e-30 hit
    .pts <- list(
      list(c(0, 0, 0, 0, 0.2, 0.7), 0.9),
      list(c(0, 0, 0, 0, 0.3, 0.05), 2.1),
      list(c(0, 0, 0, 0, 0, 0), 0.9)
    )
    for (.nm in c("rx_Lp1_1_", "rx_Lp2_1_2_", "rx_Lp3_1_2_3_", "rx_Lp3_1_1_1_", "rx_Lp3_3_3_3_")) {
      .r <- .ref(.nm)
      for (.pt in .pts) {
        .a <- evalRx(.lp[[.nm]], .pt[[1]], .pt[[2]], defs = attr(.lp, "defs"))
        .b <- evalRx(.r, .pt[[1]], .pt[[2]])
        expect_equal(.a, .b, tolerance = 1e-10, info = .nm)
      }
    }
  })
  test_that("the inner Hessian chain differentiates a guarded node piece by piece", {
    .f <- "exp(ETA_1_ + THETA_1_)"
    .sd <- sprintf("sqrt((%s*THETA_2_)^2 + THETA_3_^2)", .f)
    .g <- sprintf("ifelse(rxLeq(1e+30*%s, 0), 1, %s)", .sd, .sd)
    .pred <- S(sprintf("-0.5*((DV - %s)/%s)^2 - log(%s)", .f, .g, .g))
    .D <- function(.e, .p) symengine::D(.e, S(.p))
    .l <- .foceiHdEta2Chain(.pred, character(0), "ETA_1_", .D, function(.e, .a, .b) .D(.D(.e, .a), .b), toRx)
    # the guarded standard deviation is an argument, and its derivatives are written in pieces
    expect_true(any(grepl("^rxh_u[0-9]+f2_1_1_ ~ ifelse", .l)))
    .ref <- toRx(.D(.D(.pred, "ETA_1_"), "ETA_1_"))
    for (.th in list(c(0.3, 0.2, 0.7), c(-0.2, 0.4, 0.05), c(0.3, 0, 0))) {
      .e <- list2env(list(
        THETA = .th,
        ETA = 0.15,
        DV = 1.3,
        Rx_pow_di = function(a, b) a^b,
        Rx_pow = function(a, b) a^b
      ))
      for (.x in .l) {
        eval(parse(text = sub("^([A-Za-z0-9_]+) *[~=]", "\\1 <-", .x)), .e)
      }
      expect_equal(.e$rx__d2pred_1_1__, eval(parse(text = .ref), .e), tolerance = 1e-10)
    }
  })

  test_that("an add + prop Laplace fit takes the analytic route and equals the unfloored ll() model", {
    skip_on_cran()
    skip_if_not_installed("nlmixr2data")
    .m <- function(err) {
      f <- function() {
        ini({
          tka <- 0.45
          tcl <- 1
          tv <- 3.45
          eta.cl ~ 0.3
          eta.v ~ 0.1
          add.sd <- 0.7
          prop.sd <- 0.1
        })
        model({
          ka <- exp(tka)
          cl <- exp(tcl + eta.cl)
          v <- exp(tv + eta.v)
          d / dt(depot) <- -ka * depot
          d / dt(center) <- ka * depot - cl / v * center
          cp <- center / v
          .err
        })
      }
      body(f) <- eval(substitute(substitute(b, list(.err = err)), list(b = body(f))))
      f
    }
    .fit <- function(m, est) {
      ctl <- if (est == "laplace") laplaceControl else foceiControl
      suppressMessages(suppressWarnings(nlmixr2(
        m,
        nlmixr2data::theo_sd,
        est,
        ctl(
          print = 0L,
          covMethod = "",
          maxOuterIterations = 0L,
          calcTables = FALSE,
          fast = TRUE,
          rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
        )
      )))
    }
    fA <- .fit(.m(quote(cp ~ add(add.sd) + prop(prop.sd))), "laplace")
    fB <- .fit(
      .m(quote(
        ll(err) ~ -0.5 * log(2 * pi) - 0.5 * log(add.sd^2 + (prop.sd * cp)^2) -
          0.5 * (DV - cp)^2 / (add.sd^2 + (prop.sd * cp)^2)
      )),
      "focei"
    )
    expect_equal(fA$objf, fB$objf, tolerance = 1e-6)
    th <- fB$theta * 1.02
    om <- fB$omega * 1.1
    gA <- nlmixr2ObjGrad(fA, theta = th, omega = om)
    gB <- nlmixr2ObjGrad(fB, theta = th, omega = om)
    expect_gt(attr(gA, "nAnalyticGradDirect"), 0L)
    expect_equal(gA$gradient, gB$gradient[names(gA$gradient)], tolerance = 1e-5)
  })
})
