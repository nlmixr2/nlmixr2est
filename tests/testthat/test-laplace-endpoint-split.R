nmTest({
  # The second level of the Laplace chain split writes the log-density as a sum over the endpoints:
  # sum_k rxEq(CMT, c_k) * G_k(u_k) with u_k the endpoint prediction.  These tests work on the
  # symbolic functions only (no compiled model).
  skip_if_not_installed("symengine")
  S <- symengine::S
  num <- function(e, v) {
    for (.n in names(v)) {
      e <- symengine::subs(e, S(.n), S(v[[.n]]))
    }
    as.numeric(symengine::get_str(symengine::expand(e)))
  }
  # row of the endpoint with compartment `cmt`: the indicators become 1 / 0
  row <- function(e, cmt, all = c(4, 5)) {
    for (.c in all) {
      e <- symengine::subs(e, S(paste0("rxEq(CMT, ", .c, ")")), S(as.numeric(.c == cmt)))
    }
    e
  }
  # two endpoints on different states, one with a covariate-like factor exp(-ETA_1_)
  L2 <- S(paste0(
    "rxEq(CMT, 4)*((DV - exp(-ETA_1_)*s1)^2/sd1^2 + log(sd1^2)) + ",
    "rxEq(CMT, 5)*((DV - THETA_2_*s2)^2/(prop*THETA_2_*s2)^2 + log((prop*THETA_2_*s2)^2))"
  ))
  preds2 <- list(S("exp(-ETA_1_)*s1"), S("THETA_2_*s2"))
  act2 <- c("s1", "s2", "ETA_1_", "THETA_2_", "sd1", "prop")
  vals <- list(DV = 1.3, s1 = 0.7, s2 = 2.1, ETA_1_ = 0.2, THETA_2_ = 1.4, sd1 = 0.5, prop = 0.3)
  plain <- nlmixr2est:::.foceiLapSplit(symengine::get_str(L2), act2)

  sp <- nlmixr2est:::.foceiLapSplit(
    symengine::get_str(L2),
    act2,
    preds = preds2,
    states = c("s1", "s2"),
    cmts = c(4, 5)
  )
  # the arguments (endpoint predictions, then the residual-error symbols) at the values of `vals`
  u <- setNames(lapply(sp$nodes, num, v = vals), sp$syms)

  test_that("the endpoint split reproduces the log-density on every endpoint's rows", {
    expect_false(is.null(sp))
    expect_equal(sp$syms[1:2], c("rx_u1_", "rx_u2_"))
    for (.c in c(4, 5)) {
      expect_equal(num(row(sp$G, .c), c(vals, u)), num(row(L2, .c), vals), tolerance = 1e-12)
    }
    # the sum form: the partials of each endpoint's term involve its own argument only
    expect_identical(symengine::get_str(symengine::D(row(sp$G, 5), S("rx_u1_"))), "0")
    expect_identical(symengine::get_str(symengine::D(row(sp$G, 4), S("rx_u2_"))), "0")
  })

  test_that("the chain through the arguments equals the derivative of the plain log-density", {
    for (.k in 1:2) {
      .c <- .k + 3
      .st <- paste0("s", .k)
      # dL/ds_k = dG/du_k * df_k/ds_k, and dL/dETA_1_ = dG/du_1 * df_1/dETA_1_ (the residual model reads no eta)
      .dl <- symengine::D(row(L2, .c), S(.st))
      .dg <- symengine::D(row(sp$G, .c), S(paste0("rx_u", .k, "_"))) * symengine::D(preds2[[.k]], S(.st))
      expect_equal(num(.dg, c(vals, u)), num(.dl, vals), tolerance = 1e-10)
    }
    .dl <- symengine::D(row(L2, 4), S("ETA_1_"))
    .dg <- symengine::D(row(sp$G, 4), S("rx_u1_")) * symengine::D(preds2[[1]], S("ETA_1_"))
    expect_equal(num(.dg, c(vals, u)), num(.dl, vals), tolerance = 1e-10)
  })

  test_that("three endpoints: the sum form equals the log-density on every endpoint's rows", {
    L3 <- S(paste0(
      "rxEq(CMT, 4)*(DV - s1/v)^2/sa^2 + rxEq(CMT, 5)*(DV - s2)^2/(pr*s2)^2 + ",
      "rxEq(CMT, 6)*(DV - exp(-ETA_1_)*s3)^2/sb^2"
    ))
    p3 <- list(S("s1/v"), S("s2"), S("exp(-ETA_1_)*s3"))
    a3 <- c("s1", "s2", "s3", "ETA_1_", "v", "sa", "sb", "pr")
    s3 <- nlmixr2est:::.foceiLapSplit(symengine::get_str(L3), a3, preds = p3, states = c("s1", "s2", "s3"), cmts = 4:6)
    v3 <- list(DV = 1.3, s1 = 0.7, s2 = 2.1, s3 = 0.4, ETA_1_ = 0.2, v = 1.5, sa = 0.5, sb = 0.8, pr = 0.3)
    u3 <- setNames(lapply(s3$nodes, num, v = v3), s3$syms)
    expect_false(is.null(s3))
    for (.c in 4:6) {
      expect_equal(num(row(s3$G, .c, 4:6), c(v3, u3)), num(row(L3, .c, 4:6), v3), tolerance = 1e-12)
    }
  })

  test_that("endpoints on one state: each part takes its own argument, the values and chains are unchanged", {
    Ls <- S(paste0(
      "rxEq(CMT, 4)*(DV - s1/v)^2/sa^2 + rxEq(CMT, 5)*(DV - 0.5*s1)^2/(pr*0.5*s1)^2 + ",
      "rxEq(CMT, 6)*(DV - s2)^2/sb^2"
    ))
    ps <- list(S("s1/v"), S("0.5*s1"), S("s2"))
    as <- c("s1", "s2", "ETA_1_", "v", "sa", "sb", "pr")
    ss <- nlmixr2est:::.foceiLapSplit(symengine::get_str(Ls), as, preds = ps, states = c("s1", "s2"), cmts = 4:6)
    vs <- list(DV = 1.3, s1 = 0.7, s2 = 2.1, ETA_1_ = 0.2, v = 1.5, sa = 0.5, sb = 0.8, pr = 0.3)
    us <- setNames(lapply(ss$nodes, num, v = vs), ss$syms)
    expect_false(is.null(ss))
    expect_equal(ss$syms[1:3], c("rx_u1_", "rx_u2_", "rx_u3_"))
    for (.c in 4:6) {
      expect_equal(num(row(ss$G, .c, 4:6), c(vs, us)), num(row(Ls, .c, 4:6), vs), tolerance = 1e-12)
    }
    # the chain: dL/ds1 on the rows of each endpoint on s1 = dG/du_k * df_k/ds1
    for (.k in 1:2) {
      .dl <- symengine::D(row(Ls, .k + 3, 4:6), S("s1"))
      .dg <- symengine::D(row(ss$G, .k + 3, 4:6), S(paste0("rx_u", .k, "_"))) * symengine::D(ps[[.k]], S("s1"))
      expect_equal(num(.dg, c(vs, us)), num(.dl, vs), tolerance = 1e-10)
    }
    # no indicators to separate the endpoints: still declined
    expect_null(nlmixr2est:::.foceiLapSplitPreds(
      S("(DV - s1)^2 + (DV - 2*s1)^2"),
      ps[1:2],
      "s1",
      c("s1", "ETA_1_"),
      4:5
    ))
  })

  test_that("the rule is not taken where it does not hold (the earlier split is used)", {
    # an endpoint with an indicator in G only for the other endpoint: no sum form (it would add the
    # first endpoint's term on the rows of the second)
    G1 <- S("rxEq(CMT, 4)*u1^2 + (1 - rxEq(CMT, 4))*u2^2")
    expect_identical(nlmixr2est:::.foceiLapByEndpoint(G1, c(4, 5)), G1)
    # an indicator that is not one of the endpoints' compartments
    G2 <- S("rxEq(CMT, 4)*u1^2 + rxEq(CMT, 7)*u2^2")
    expect_identical(nlmixr2est:::.foceiLapByEndpoint(G2, c(4, 5)), G2)
    # an indicator of something other than CMT
    G3 <- S("rxEq(DVID, 4)*u1^2 + rxEq(DVID, 5)*u2^2")
    expect_identical(nlmixr2est:::.foceiLapByEndpoint(G3, c(4, 5)), G3)
    # no indicators at all (one endpoint, or none read): G unchanged
    G4 <- S("u1^2 + u2^2")
    expect_identical(nlmixr2est:::.foceiLapByEndpoint(G4, c(4, 5)), G4)
    expect_identical(nlmixr2est:::.foceiLapByEndpoint(G4, NULL), G4)
    # both endpoints with their own indicator: the sum form, equal on both endpoints' rows
    G5 <- S("rxEq(CMT, 4)*u1^2 + rxEq(CMT, 5)*u2^2")
    r <- nlmixr2est:::.foceiLapByEndpoint(G5, c(4, 5))
    for (.c in c(4, 5)) {
      expect_equal(num(row(r, .c), list(u1 = 2, u2 = 3)), num(row(G5, .c), list(u1 = 2, u2 = 3)))
    }
    # two endpoints on one state, or an endpoint reading two states: the second level declines
    st <- c("s1", "s2")
    expect_null(nlmixr2est:::.foceiLapSplitPreds(
      S("(DV - s1)^2 + (DV - 2*s1)^2"),
      list(S("s1"), S("2*s1")),
      st,
      c(st, "ETA_1_")
    ))
    expect_null(nlmixr2est:::.foceiLapSplitPreds(S("(DV - s1 - s2)^2"), list(S("s1 + s2")), st, c(st, "ETA_1_")))
    # a prediction that is not a state times a state-free factor (offset, nonlinear)
    expect_null(nlmixr2est:::.foceiLapSplitPreds(S("(DV - s1 - 1)^2"), list(S("s1 + 1")), st, c(st, "ETA_1_")))
    expect_null(nlmixr2est:::.foceiLapSplitPreds(S("(DV - s1^2)^2"), list(S("s1^2")), st, c(st, "ETA_1_")))
    # a factor that is zero (covariate switch written as a constant): nothing to divide by
    expect_null(nlmixr2est:::.foceiLapSplitPreds(S("(DV - 0*s1)^2"), list(S("0*s1")), st, c(st, "ETA_1_")))
    # a residual model that reads the state beside the prediction: it would divide by the factor g, which is 0
    # for some subjects (covariate switch), so no second level; without a factor in the prediction it is exact
    Lv <- S("rxEq(CMT, 4)*((DV - g*s1)^2/(sd*(1 + 0.1*s1))^2 + log((sd*(1 + 0.1*s1))^2))")
    expect_null(nlmixr2est:::.foceiLapSplitPreds(Lv, list(S("g*s1")), "s1", c("s1", "ETA_1_", "sd"), 4))
    Lw <- S("rxEq(CMT, 4)*((DV - s1)^2/(sd*(1 + 0.1*s1))^2 + log((sd*(1 + 0.1*s1))^2))")
    expect_false(is.null(nlmixr2est:::.foceiLapSplitPreds(Lw, list(S("s1")), "s1", c("s1", "ETA_1_", "sd"), 4)))
    # real exponents (a negative base gives a complex number) and the constant pi do not stop the rule
    Lp <- S("rxEq(CMT, 4)*(-0.5*((DV - exp(-ETA_1_)*s1)/sd)^2.0 - 0.5*log(2.0*pi) - log(sd))")
    expect_false(is.null(nlmixr2est:::.foceiLapSplitPreds(
      Lp,
      list(S("exp(-ETA_1_)*s1")),
      "s1",
      c("s1", "ETA_1_", "sd"),
      4
    )))
    # a residual model reading a state that is not the prediction: G keeps a state, no second level
    expect_null(nlmixr2est:::.foceiLapSplitPreds(S("(DV - s1)^2/(1 + s2)^2"), list(S("s1")), st, c(st, "ETA_1_")))
    # the callers' fall-back: when the second level declines, .foceiLapSplit() gives the earlier split
    .L <- symengine::get_str(L2)
    .str <- function(.sp) vapply(c(.sp$nodes, .sp$G), symengine::get_str, "")
    expect_identical(
      .str(.foceiLapSplit(.L, act2, preds = list(S("s1 + 1")), states = c("s1", "s2"), cmts = 4)),
      .str(.foceiLapSplit(.L, act2))
    )
  })

  test_that("the residual zero guard (#1625) does not stop the endpoint split (#2257)", {
    # the guard as symengine writes it: rxode2 comparisons inside ifelse()
    .sd <- function(x) sprintf("ifelse(rxLeq(1e+30*%s, 0.0), 1.0, %s)", x, x)
    Lg <- S(paste0(
      "ifelse(rxEq(CMT, 5.0), -0.5*((DV - s2)/",
      .sd("sqrt(s2^2*pr^2 + sb^2)"),
      ")^2 - log(",
      .sd("sqrt(s2^2*pr^2 + sb^2)"),
      "), ifelse(rxEq(CMT, 4.0), -0.5*((DV - exp(-ETA_1_)*s1)/",
      .sd("sa"),
      ")^2 - log(",
      .sd("sa"),
      "), 0.0))"
    ))
    pg <- list(S("exp(-ETA_1_)*s1"), S("s2"))
    expect_true(.foceiLapScaleInv(
      symengine::subs(Lg, S("exp(-ETA_1_)"), S("rx_hid1_1_")),
      "s1",
      "rx_hid1_1_"
    ))
    # a guarded proportional SD reads the state only with its factor: still invariant
    Lq <- S(paste0(
      "rxEq(CMT, 4.0)*(-0.5*((DV - rx_hid1_1_*s1)/",
      .sd("sqrt((rx_hid1_1_*s1)^2.0*pr^2.0)"),
      ")^2.0)"
    ))
    expect_true(.foceiLapScaleInv(Lq, "s1", "rx_hid1_1_"))
    # a comparison on the bare state with a threshold the probe does not cross is refused
    Lc <- S("rxEq(CMT, 4.0)*(-0.5*((DV - rx_hid1_1_*s1)/sa)^2 + ifelse(rxLt(s1, 1000.0), 0.0, 1.0))")
    expect_false(.foceiLapScaleInv(Lc, "s1", "rx_hid1_1_"))
    for (.x in c(
      "floor(s1/1000.0)",
      "sign(s1 - 1000.0)",
      "rxEq(CMT, s1/1000.0)",
      "max(s1, 1000.0)",
      "min(s1, 1000.0)"
    )) {
      .l <- S(paste0("rxEq(CMT, 4.0)*(-0.5*((DV - rx_hid1_1_*s1)/sa)^2 + ", .x, ")"))
      expect_false(.foceiLapScaleInv(.l, "s1", "rx_hid1_1_"), label = .x)
    }
    # a branch the probe never takes still reads the bare state
    Lb <- S("rxEq(CMT, 4.0)*(-0.5*((DV - rx_hid1_1_*s1)/ifelse(rxLt(sa, 0.1), s1, sa))^2)")
    expect_false(.foceiLapScaleInv(Lb, "s1", "rx_hid1_1_"))
    # the guard's second branch (a floor on a tiny SD) reads the state with its factor too
    .sq <- "sqrt((rx_hid1_1_*s1)^2.0*pr^2.0)"
    Lf <- S(paste0(
      "rxEq(CMT, 4.0)*(-0.5*((DV - rx_hid1_1_*s1)/ifelse(rxLt(1e+30*",
      .sq,
      ", 59116542643.3957), 5.9e-20, ",
      .sq,
      "))^2.0)"
    ))
    expect_true(.foceiLapScaleInv(Lf, "s1", "rx_hid1_1_"))
    sg <- .foceiLapSplit(
      symengine::get_str(Lg),
      c("s1", "s2", "ETA_1_", "sa", "sb", "pr"),
      preds = pg,
      states = c("s1", "s2"),
      cmts = c(4, 5)
    )
    expect_equal(sg$syms[1:2], c("rx_u1_", "rx_u2_"))
    numg <- function(e, v) {
      for (.n in names(v)) {
        e <- symengine::subs(e, S(.n), S(v[[.n]]))
      }
      eval(parse(text = symengine::get_str(e)), .foceiLapEvalEnv, baseenv())
    }
    vg <- list(DV = 1.3, s1 = 0.7, s2 = 2.1, ETA_1_ = 0.2, sa = 0.5, sb = 0.8, pr = 0.3)
    ug <- setNames(lapply(sg$nodes, num, v = vg), sg$syms)
    for (.c in c(4, 5)) {
      expect_equal(
        numg(sg$G, c(vg, ug, CMT = .c)),
        numg(Lg, c(vg, CMT = .c)),
        tolerance = 1e-12
      )
    }
  })

  test_that("a two-endpoint fit gives the same objective and gradient with the split and with the plain lines", {
    skip_on_cran()
    dat <- nlmixr2data::theo_sd
    dat <- dat[dat$ID %in% 1:3 & !(dat$EVID == 0 & dat$TIME == 0), ]
    obs <- dat[dat$EVID == 0, ]
    dose <- dat[dat$EVID != 0, ]
    dose$dvid <- "cpA"
    o1 <- obs
    o1$dvid <- "cpA"
    o2 <- obs
    o2$dvid <- "effB"
    o2$DV <- 0.5 * o2$DV + 0.2
    dat <- rbind(dose, o1, o2)
    dat <- dat[order(dat$ID, dat$TIME, -(dat$EVID != 0)), ]
    mod <- function() {
      ini({
        tka <- 0.3
        tcl <- 1.1
        tv <- 3.3
        eta.cl ~ 0.3
        eta.v ~ 0.1
        a1.sd <- 0.8
        p.sd <- 0.2
        p2.sd <- 0.1
      })
      model({
        ka <- exp(tka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv + eta.v)
        d/dt(depot) <- -ka * depot
        d/dt(center) <- ka * depot - cl / v * center
        cp <- center / v
        d/dt(eff) <- 0.1 * (1 - cp / (cp + 2)) - 0.1 * eff
        eff(0) <- 1
        cp ~ add(a1.sd) | cpA
        eff ~ add(p.sd) + prop(p2.sd) | effB
      })
    }
    ctl <- laplaceControl(
      fast = TRUE,
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      maxOuterIterations = 0L,
      rxControl = rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10)
    )
    clean <- function() {
      unlink(list.files(rxode2::rxTempDir(), "^focei-.*[.]rds$", full.names = TRUE))
      .c <- nlmixr2est:::.foceiAnalyticAugCache
      rm(list = ls(.c, all.names = TRUE), envir = .c)
    }
    fit <- function() suppressMessages(suppressWarnings(nlmixr2(mod, dat, "laplace", ctl)))
    txt <- function(f) rxode2::rxNorm(f$env$foceiModel$outer)
    clean()
    split <- fit()
    clean()
    local_mocked_bindings(.foceiEndpointPreds = function(ui, s) NULL, .package = "nlmixr2est")
    plain <- fit()
    clean()
    # the model text changed (the split is used) ...
    expect_false(identical(txt(split), txt(plain)))
    # ... and the values did not
    for (.pt in list(1, 1.05)) {
      .a <- nlmixr2ObjGrad(split, theta = split$theta * .pt, omega = split$omega * .pt)
      .b <- nlmixr2ObjGrad(plain, theta = plain$theta * .pt, omega = plain$omega * .pt)
      expect_equal(.a$objective, .b$objective, tolerance = 1e-9)
      expect_equal(.a$gradient, .b$gradient, tolerance = 1e-8)
    }
  })
})
