# foceiControl(sensScale = TRUE): sensitivity directions that follow from the others by a scale symmetry of the
# model are computed from them.  They must equal the integrated ones at every order, and no relation may be used
# where the model has none.
nmTest({
  mk <- function(ini, model) eval(parse(text = sprintf("function() {\nini({\n%s\n})\nmodel({\n%s\n})\n}", ini, model)))
  uiCtl <- function(m, on = TRUE, dosed = NULL) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(m))
    rxode2::rxSetControl(ui, unclass(foceiControl(fast = TRUE, sensScale = on)))
    if (!is.null(dosed)) {
      rxode2::rxAssignControlValue(ui, "sensScaleDosed", dosed)
    }
    ui
  }
  # the relations as a text: dropped direction, exponents, degrees that are not 0
  rel <- function(m, dirs, dosed = NULL) {
    s <- suppressMessages(uiCtl(m, dosed = dosed)$loadPruneSens)
    vapply(
      .scaleSensRel(s, dirs),
      function(r) {
        e <- r$e[order(names(r$e))]
        d <- r$D[r$D != 0]
        paste0(
          gsub("(THETA|ETA)_([0-9]+)_", "\\1\\2", paste(c(r$drop, sprintf("%+g*%s", e, names(e))), collapse = " ")),
          " = ",
          paste(sprintf("%+g*%s", d, names(d)), collapse = " ")
        )
      },
      ""
    )
  }
  # every sensitivity of the given orders, integrated or restored, at tight tolerances
  sens <- function(m, dirs, on, ev, par, dosed, order) {
    ui <- uiCtl(m, on, dosed)
    s <- suppressMessages(ui$loadPruneSens)
    st <- rxode2::rxStateOde(s)
    invisible(utils::capture.output(suppressMessages(rxode2::.rxJacobian(s, c(st, unique(unlist(dirs)))))))
    e <- grep("^ETA", dirs, value = TRUE)
    dirs <- c(setdiff(dirs, e), e)
    invisible(utils::capture.output(suppressMessages({
      l <- c(
        .nmRxSens(s, dirs),
        .nmRxSens(s, dirs, e, symmetric = TRUE),
        if (order > 2L) .nmRxSens(s, dirs, e, e, symmetric = TRUE)
      )
    })))
    l <- grep("^rx__sensEvFp__", l, value = TRUE, invert = TRUE)
    nm <- unique(c(
      unlist(regmatches(l, gregexpr("(?<=d/dt\\()rx__sens_[^)]*", l, perl = TRUE))),
      sub("~.*$", "", grep("^rx__sens_", l, value = TRUE))
    ))
    g <- function(v) get0(v, envir = s, inherits = FALSE)
    # (rxFromSE() does not evaluate a call)
    txt <- function(e) {
      e <- as.character(e)
      rxode2::rxFromSE(e)
    }
    base <- unlist(lapply(st, function(x) {
      ic <- g(paste0("rx_", x, "_ini_0__"))
      f <- g(paste0("rx_f_", x, "_"))
      c(
        paste0("d/dt(", x, ")=", txt(g(paste0("rx__d_dt_", x, "__")))),
        if (!is.null(ic)) paste0(x, "(0)=", txt(ic)),
        if (!is.null(f)) paste0("f(", x, ")=", txt(f))
      )
    }))
    out <- paste0("o_", sub("^rx__sens_", "", sub("__$", "", nm)))
    txt <- paste(c(base, l, paste0(out, "=", nm)), collapse = "\n")
    txt <- gsub("(THETA|ETA)\\[([0-9]+)\\]", "\\1_\\2_", txt)
    mod <- rxode2::rxode2(txt)
    r <- suppressWarnings(rxode2::rxSolve(mod, par, ev, atol = 1e-12, rtol = 1e-12, returnType = "data.frame"))
    list(o = as.matrix(r[, out]), n = length(rxode2::rxModelVars(mod)$state))
  }
  # (the third order of a model with f() has no symmetric layout)
  same <- function(m, dirs, ev, par, dosed, order = 3L) {
    a <- sens(m, dirs, FALSE, ev, par, dosed, order)
    b <- sens(m, dirs, TRUE, ev, par, dosed, order)
    expect_lt(b$n, a$n)
    # a structurally zero sensitivity has no column when it is integrated
    b0 <- setdiff(colnames(b$o), colnames(a$o))
    if (length(b0) > 0L) {
      expect_lt(max(abs(b$o[, b0])), 1e-9 * max(abs(a$o)))
    }
    expect_true(all(colnames(a$o) %in% colnames(b$o)))
    d <- abs(a$o - b$o[, colnames(a$o)])
    expect_lt(max(sweep(d, 2, pmax(apply(abs(a$o), 2, max), 1e-3 * max(abs(a$o))), "/")), 1e-9)
  }
  iniPd <- "tka<-0.4;tcl<-1;tv<-3.4;tec<-0.5;tkin<-2.3;tkout<- -1.2;e.ka~0.1;e.cl~0.1;e.v~0.1;e.ec~0.1;e.kin~0.1;
    add.sd<-0.5"
  odePd <- "ka<-exp(tka+e.ka);cl<-exp(tcl+e.cl);v<-exp(tv+e.v);ec<-exp(tec+e.ec);kin<-exp(tkin+e.kin);kout<-exp(tkout)
    d/dt(depot)<- -ka*depot
    d/dt(cen)<-ka*depot-cl/v*cen
    cp<-cen/v
    d/dt(eff)<-kin*(1-0.8*cp/(ec+cp))-kout*eff
    eff(0)<-kin/kout
    eff~add(add.sd)"
  etas <- function(n) paste0("ETA_", seq_len(n), "_")
  onDepot <- list(cmt = "depot", rate = character(0))
  onCen <- list(cmt = "cen", rate = character(0))
  ev <- rxode2::et(amt = 100, cmt = 1, ii = 12, addl = 2) |> rxode2::et(seq(0.7, 40, by = 3.1))
  oneIni <- "tcl<-1;tv<-3.4;e.cl~0.1;e.v~0.1;add.sd<-0.5"

  test_that("the relations of a PK/PD model, and the sensitivities of three orders restored from them", {
    m <- mk(iniPd, odePd)
    expect_setequal(rel(m, etas(5), onDepot), c("ETA2 +1*ETA3 -1*ETA4 = ", "ETA5 = +1*eff"))
    # the response is an amount of a dose too when any compartment may be dosed
    expect_equal(rel(m, etas(5)), "ETA2 +1*ETA3 -1*ETA4 = ")
    # EC50 is not a direction
    expect_equal(rel(m, etas(5)[-4], onDepot), "ETA5 = +1*eff")
    par <- c(
      THETA_1_ = 0.4,
      THETA_2_ = 1,
      THETA_3_ = 3.4,
      THETA_4_ = 0.5,
      THETA_5_ = 2.3,
      THETA_6_ = -1.2,
      ETA_1_ = 0.1,
      ETA_2_ = -0.2,
      ETA_3_ = 0.15,
      ETA_4_ = 0.3,
      ETA_5_ = -0.1
    )
    same(m, etas(5), ev, par, onDepot)
    # a relation with a theta direction: the theta is the one that is dropped
    expect_equal(rel(m, c(etas(3), "THETA_4_"), onDepot), "THETA4 -1*ETA2 -1*ETA3 = ")
    same(m, c(etas(3), "THETA_4_"), ev, par, onDepot)
  })

  test_that("thetas that enter as a factor, and a state that is a concentration", {
    ini <- "tcl<-c(0.1,3);tv<-c(0.1,30);tq<-c(0.1,1.5);tv2<-c(0.1,50);e.cl~0.1;e.v~0.1;add.sd<-0.5"
    mod <-
      "cl<-tcl*exp(e.cl);v<-tv*exp(e.v);q<-tq;v2<-tv2
       d/dt(cp)<- -cl/v*cp-q/v*cp+q/v*cper;d/dt(cper)<-q/v2*cp-q/v2*cper;f(cp)<-1/v
       cp~add(add.sd)"
    m <- mk(ini, mod)
    onCp <- list(cmt = "cp", rate = character(0))
    par <- c(THETA_1_ = 3, THETA_2_ = 30, THETA_3_ = 1.5, THETA_4_ = 50, ETA_1_ = 0.1, ETA_2_ = -0.2)
    d <- c("ETA_1_", "ETA_2_", "THETA_3_", "THETA_4_")
    expect_length(rel(m, d, onCp), 1L)
    same(m, d, ev, par, onCp, 2L)
    # f() cannot scale with an infusion of a given rate: it changes the duration
    expect_length(rel(m, d, list(cmt = "cp", rate = "cp")), 0L)
    # a theta that could be 0 is not divided by, also when only its bound is 0
    expect_length(rel(mk(gsub("c(0.1,", "c(0,", ini, fixed = TRUE), mod), d, onCp), 0L)
    m0 <- mk(
      "tcl<-3;tv<-30;e.v~0.1;add.sd<-0.5",
      "cl<-tcl;v<-tv*exp(e.v);d/dt(cen)<- -cl/v*cen;cp<-cen/v;cp~add(add.sd)"
    )
    expect_length(rel(m0, c("ETA_1_", "THETA_1_"), onCen), 0L)
  })

  test_that("covariates, conditions and Hill exponents that keep the symmetry", {
    # a condition on a quantity that does not scale
    m <- mk(
      "tcl<-1;tv<-3.4;tg<-0.3;tkm<-1;tvm<-1;the<-0.75;e.cl~0.1;e.v~0.1;e.km~0.1;e.g~0.1;add.sd<-0.5",
      "cl<-exp(tcl+e.cl)*(WT/70)^the;v<-exp(tv+e.v)*WT/70;g<-exp(tg+e.g);km<-exp(tkm+e.km);vm<-exp(tvm)
       cp<-cen/v
       if (cen > 20) { vv <- vm } else { vv <- 0.5*vm }
       d/dt(cen)<- -cl*cp-vv*cp^g/(km^g+cp^g)
       cp~add(add.sd)"
    )
    expect_equal(rel(m, etas(4), onCen), "ETA1 +1*ETA2 -1*ETA3 = ")
    par <- c(
      THETA_1_ = 1,
      THETA_2_ = 3.4,
      THETA_3_ = 0.3,
      THETA_4_ = 1,
      THETA_5_ = 1,
      THETA_6_ = 0.75,
      ETA_1_ = 0.1,
      ETA_2_ = -0.2,
      ETA_3_ = 0.3,
      ETA_4_ = 0.05,
      WT = 58
    )
    same(m, etas(4), ev, par, onCen, 2L)
  })

  test_that("no relation where the model has none", {
    # the peripheral volume is a constant
    expect_length(
      rel(
        mk(
          "tcl<-1;tv<-3.4;tq<-0.5;e.cl~0.1;e.v~0.1;e.q~0.1;add.sd<-0.5",
          "cl<-exp(tcl+e.cl);v<-exp(tv+e.v);q<-exp(tq+e.q)
       d/dt(cen)<- -(cl+q)/v*cen+q/50*per;d/dt(per)<-q/v*cen-q/50*per;cp<-cen/v;cp~add(add.sd)"
        ),
        etas(3),
        onCen
      ),
      0L
    )
    one <- function(body) rel(mk(oneIni, paste(body, "cp<-cen/v;cp~add(add.sd)", sep = ";")), etas(2), onCen)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen"), 1L)
    # an additive constant, an additive covariate, a constant clearance beside it, an eta that is not on the log scale
    expect_length(one("cl<-exp(tcl+e.cl)+0.5;v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen"), 0L)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v)+0.1*WT;d/dt(cen)<- -cl/v*cen"), 0L)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -(cl/v+0.01)*cen"), 1L)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -(cl+0.1)/v*cen"), 0L)
    expect_length(one("cl<-exp(tcl)*(1+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen"), 0L)
    # a covariate in the exponent of one parameter: the factor differs between subjects
    expect_length(one("cl<-exp(tcl+e.cl*WT/70);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen"), 0L)
    # a condition on the concentration; one on the amount keeps the symmetry
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);if (cen/v>2) {k<-1} else {k<-2};d/dt(cen)<- -k*cl/v*cen"), 0L)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);if (cen>20) {k<-1} else {k<-2};d/dt(cen)<- -k*cl/v*cen"), 1L)
    # both sides of the condition scale alike: rxode2 differentiates a smoothed step of their difference
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen*(1+(cl/v>3/v))"), 0L)
    # a baseline or an input of a fixed size beside a production rate with an eta
    turn <- function(body) {
      rel(
        mk(
          "tkin<-1;tkout<- -1;e.kin~0.1;e.kout~0.1;add.sd<-0.5",
          paste0(
            "kin<-exp(tkin+e.kin);kout<-exp(tkout+e.kout);",
            body,
            ";eff~add(add.sd)"
          )
        ),
        etas(2),
        list(cmt = character(0), rate = character(0))
      )
    }
    expect_equal(turn("d/dt(eff)<-kin-kout*eff;eff(0)<-kin/kout"), "ETA1 = +1*eff")
    expect_length(turn("d/dt(eff)<-kin-kout*eff;eff(0)<-10"), 0L)
    expect_length(turn("d/dt(eff)<-kin+2-kout*eff;eff(0)<-kin/kout"), 0L)
    expect_length(turn("d/dt(eff)<-kin-kout*eff-eff/(3+eff);eff(0)<-kin/kout"), 0L)
    # a lag time or an infusion duration does not scale
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen;alag(cen)<-1/v"), 0L)
    expect_length(one("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen;dur(cen)<-1/cl"), 0L)
  })

  test_that("functions of the dose record are constants; a model that is not covered says so", {
    f <- function(body) mk(oneIni, paste0("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);", body, ";cp<-cen/v;cp~add(add.sd)"))
    expect_equal(rel(f("d/dt(cen)<- -cl/v*(1+0.1*dosenum())*cen"), etas(2), onCen), "ETA1 +1*ETA2 = ")
    ui <- uiCtl(f("mtime(t1)<-3;d/dt(cen)<- -cl/v*cen*(1+(t>t1))"))
    expect_message(s <- ui$loadPruneSens, "mtime")
    expect_null(s$..scaleSens)
    expect_match(rxode2::rxGetControl(ui, "declines", list())$sensScale, "mtime")
  })

  test_that("eventSens = \"fd\": nothing is computed from a sensitivity that misses its dose jump", {
    d <- nlmixr2data::theo_sd
    d$CMT <- 1
    fit <- function(m, on, es) {
      suppressMessages(.nlmixr(
        m,
        d,
        "focei",
        foceiControl(
          print = 0L,
          sensPrune = TRUE,
          sensScale = on,
          eventSens = es,
          covMethod = "",
          calcTables = FALSE,
          maxOuterIterations = 0L
        )
      ))
    }
    nState <- function(f) length(rxode2::rxModelVars(f$foceiModel$inner)$state)
    m <- mk(oneIni, "cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cp)<- -cl/v*cp;f(cp)<-1/v;cp~add(add.sd)")
    a <- fit(m, FALSE, "fd")
    b <- fit(m, TRUE, "fd")
    expect_equal(nState(b), nState(a))
    expect_equal(b$objective, a$objective, tolerance = 1e-8)
    # no dose parameter: the relation is used
    m <- mk(oneIni, "cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen;cp<-cen/v;cp~add(add.sd)")
    expect_equal(nState(fit(m, TRUE, "fd")), nState(fit(m, FALSE, "fd")) - 1L)
    # with the jumps, and the only eta computed from the amount: no sensitivity is left that needs them
    m <- mk(
      "tk<- -2;tf<- -3.4;e.f~0.1;add.sd<-0.7",
      "d/dt(cen)<- -exp(tk)*cen;f(cen)<-exp(tf+e.f);cp<-cen;cp~add(add.sd)"
    )
    b <- fit(m, TRUE, "jump")
    expect_equal(nState(b), 1L)
    expect_equal(b$objective, fit(m, FALSE, "jump")$objective, tolerance = 1e-8)
    expect_false(any(grepl("event sensitivities not loaded", b$runInfo)))
  })

  test_that("the dosed compartments are those of the translated records", {
    dosed <- function(model, ...) {
      ui <- rxode2::rxUiDecompress(rxode2::rxode2(mk(iniPd, paste0(odePd, model))))
      d <- data.frame(ID = 1, TIME = c(0, 1), AMT = c(100, 0), DV = c(NA, 1), EVID = c(1, 0), CMT = c(1, 3))
      new <- list(...)
      d[names(new)] <- new
      .scaleSensDosed(ui, d[!vapply(d, function(.x) all(is.na(.x)), NA)])
    }
    none <- character(0)
    expect_equal(dosed(""), list(cmt = "depot", rate = none))
    expect_equal(dosed("", CMT = c("cen", "eff"), RATE = c(10, 0)), list(cmt = "cen", rate = "cen"))
    # compartment 0 is the first one, also in a column of another name; no EVID; a classic code
    expect_equal(dosed("", CMT = c(0, 3)), list(cmt = "depot", rate = none))
    for (n in c("YTYPE", "STATE", "VAR")) {
      expect_equal(
        do.call(dosed, c("", list(CMT = NA), stats::setNames(list(c(2, 3)), n))),
        list(cmt = "cen", rate = none)
      )
    }
    expect_equal(dosed("", EVID = NA, CMT = c(2, 3)), list(cmt = "cen", rate = none))
    expect_equal(dosed("", EVID = c(201, 0)), list(cmt = "cen", rate = none))
    # a constant infusion to steady state has no amount
    expect_equal(
      dosed("", EVID = NA, AMT = 0, RATE = c(5, 0), SS = c(1, 0), II = 0),
      list(cmt = "depot", rate = "depot")
    )
    # the model splits the dose
    expect_setequal(dosed("\nsplitBolus(depot,depot,cen)")$cmt, c("depot", "cen"))
    # data that cannot be translated: every state may be dosed
    expect_null(dosed("", AMT = "a"))
  })

  test_that("inputs where a scale relation does not hold: option on = option off", {
    dat <- function(dose, tt = c(0.5, 1.1, 2.3, 4.1)) {
      do.call(
        rbind,
        lapply(1:3, function(i) {
          o <- data.frame(ID = i, TIME = tt, DV = 3 + sin(3 * i + tt))
          o[names(dose)] <- 0
          w <- intersect(names(dose), c("CMT", "YTYPE"))
          o[w] <- 1
          r <- rbind(data.frame(ID = i, TIME = 0, DV = NA_real_, dose)[names(o)], o)
          cbind(r, BIG = 1e10, AA = 1, ZZ = 2)
        })
      )
    }
    one <- "t1<-0.1;e1~0.1;add.sd<-0.5"
    two <- "t1<-0.13;t2<-0.1;e1~0.001;e2~0.001;add.sd<-0.5"
    turn <- "d/dt(x)<-exp(t1+e1)-x;x~add(add.sd)"
    turn2 <- "d/dt(depot)<- -depot;d/dt(x)<-exp(t1+e1)-x;y<-x;y~add(add.sd)"
    bolus <- list(EVID = 1, AMT = 10, CMT = 1)
    case <- list(
      # a condition at an estimated time
      list(two, "k<-exp(t1+e1-t2-e2);d/dt(x)<- -0.3*k*(1+(t>exp(t1+e1)))*x;x~add(add.sd)", bolus),
      list(one, "d/dt(depot)<- -depot;d/dt(x)<-exp(t1+e1)*depot-x;splitBolus(depot,depot,x);y<-x;y~add(add.sd)", bolus),
      list(one, turn, list(EVID = 1, AMT = 10, CMT = 0)),
      list(one, turn2, list(EVID = 1, AMT = 10, YTYPE = 2)),
      list(one, turn, list(AMT = 0, RATE = 5, SS = 1, II = 0, CMT = 1)),
      # a dose on an observation record
      list(one, turn, list(EVID = 0, AMT = 10, CMT = 1)),
      list(two, "k<-exp(t1-t2+e1*(1+AA)*ZZ-e2*(1+AA*ZZ));d/dt(x)<- -0.3*k*x;x~add(add.sd)", bolus),
      list(one, "d/dt(x)<- -exp(1e-10*BIG*(t1+e1))*x;x~add(add.sd)", bolus),
      # both sides of a comparison scale alike, near the switch
      list(two, "a<-exp(t1+e1);b<-exp(t2+e2);d/dt(x)<- -(a/b)*(1+(a>b))*x;x~add(add.sd)", bolus),
      list(two, "a<-exp(t1+e1);b<-exp(t2+e2);cp<-x/a;d/dt(x)<- -b*cp*(cp>b/a);x~add(add.sd)", bolus)
    )
    for (i in seq_along(case)) {
      g <- lapply(c(FALSE, TRUE), function(on) {
        f <- .nlmixr(
          mk(case[[i]][[1L]], case[[i]][[2L]]),
          dat(case[[i]][[3L]]),
          "focei",
          foceiControl(
            print = 0L,
            fast = TRUE,
            sensScale = on,
            covMethod = "",
            calcTables = FALSE,
            maxOuterIterations = 0L
          )
        )
        nlmixr2ObjGrad(f, theta = f$theta * 1.02, omega = f$omega * 1.1)
      })
      expect_equal(g[[2L]]$objective, g[[1L]]$objective, tolerance = 1e-8, info = i)
      expect_lt(max(abs(g[[2L]]$gradient - g[[1L]]$gradient)), 1e-8 * max(abs(g[[1L]]$gradient)), label = i)
    }
  })

  test_that("a modeled rate scales with f(): the infusion ends at the same time", {
    m <- function(f) {
      mk(
        oneIni,
        paste0("cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cen/v;rate(cen)<-cl;", f, "cp<-cen;cp~add(add.sd)")
      )
    }
    expect_length(rel(m(""), etas(2), onCen), 0L)
    expect_equal(rel(m("f(cen)<-cl;"), etas(2), onCen), "ETA1 = +1*cen")
  })

  test_that("the exponents are computed exactly", {
    expect_equal(.scaleWhole(c(0.75, -1 / 3, 0, 3e-10)), c(2.25e10, -1e10, 0, 9), tolerance = 0)
    r <- .scaleRref(rbind(c(1, 1e-10, 0), c(1, 0, 0), c(0.1 + 0.2, 0, 0.3)))
    expect_equal(r$piv, 1:3)
    expect_equal(r$m, diag(3))
    expect_length(.scaleAdd(.scaleAdd(c("a:p|" = 0.1), c("a:p|" = 0.2)), c("a:p|" = -0.3)), 0L)
    expect_error(.scaleRref(rbind(c(1, 1e-14), c(1e-14, 1))), "different size")
  })

  test_that("the elimination stops where a product is no longer exact", {
    expect_error(.scaleRref(rbind(c(1, 1 + 2^-28), c(1 + 2^-28, 1 + 2^-27))), "too different size")
    expect_equal(.scaleRref(rbind(c(1, 2), c(2, 5)))$piv, 1:2)
  })

  test_that("the test of a relation sees arguments that cancel and small coefficients", {
    no <- function(ex, rel) .scaleHolds(rel, list(list(state = "x", expr = ex)))
    rel <- function(e) list(drop = "ETA_1_", e = e, D = c(x = 0), factor = character(0))
    expect_false(no("x*rxGt(x-2*exp(ETA_1_),exp(ETA_1_))", rel(numeric(0))))
    expect_false(no("-exp(1e-10*BIG*ETA_1_)*x", rel(numeric(0))))
    expect_false(no("-exp(ETA_1_-ETA_2_)*x-1e-9*(x/exp(ETA_2_))^2", rel(c(ETA_2_ = 1))))
    expect_true(no("-exp(ETA_1_-ETA_2_)*x", rel(c(ETA_2_ = 1))))
  })

  test_that("each relation is tested on the model's own equations", {
    m <- mk(oneIni, "cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen;cp<-cen/v;cp~add(add.sd)")
    s <- suppressMessages(uiCtl(m, dosed = onCen)$loadPruneSens)
    r <- .scaleSensRel(s, etas(2))[[1L]]
    expect_true(.scaleHolds(r, s$..scaleSens$terms))
    expect_false(.scaleHolds(utils::modifyList(r, list(e = 2 * r$e)), s$..scaleSens$terms))
    # the amount of the dose does not scale
    expect_false(.scaleHolds(utils::modifyList(r, list(D = c(cen = 1))), s$..scaleSens$terms))
    # wrong equations: the relation is dropped and the fit says so
    s2 <- suppressMessages(uiCtl(m, dosed = onCen)$loadPruneSens)
    s2$..scaleSens$eqs <- lapply(s2$..scaleSens$eqs, function(e) e * (1 + startsWith(names(e), "a:ETA_1")))
    expect_message(r2 <- .scaleSensRel(s2, etas(2)), "did not hold")
    expect_length(r2, 0L)
  })

  test_that("relations belong to a set of directions and to the bounds; option off reads nothing", {
    m <- mk(iniPd, odePd)
    s <- suppressMessages(uiCtl(m, dosed = onDepot)$loadPruneSens)
    n <- function(d) vapply(.scaleSensRel(s, d), `[[`, "", "drop")
    expect_equal(n(c(etas(3), "THETA_4_")), "THETA_4_")
    expect_length(n(etas(3)), 0L)
    expect_length(n(etas(5)), 2L)
    dg <- function(lower, on = TRUE) {
      ui <- uiCtl(
        mk(sprintf("q<-c(%s,1);t1<-0.1;e1~0.1;add.sd<-0.5", lower), "d/dt(x)<- -exp(t1+e1)*x;x(0)<-q;x~add(add.sd)"),
        on
      )
      ui$foceiModelDigest
    }
    expect_false(dg("0.1") == dg("0"))
    expect_equal(dg("0.1", FALSE), dg("0", FALSE))
    testthat::local_mocked_bindings(.scaleSensDosed = function(...) stop("read"), .scaleTerms = function(...) {
      stop("read")
    })
    d <- nlmixr2data::theo_sd
    d <- rbind(d, transform(d[d$EVID == 101, ], EVID = 1, CMT = -1, TIME = 30, AMT = 0))
    d$EVID[d$EVID == 101] <- 1
    d <- d[order(d$ID, d$TIME), ]
    # (a compartment turned off switches the pruning off; plain data keep it on)
    for (.d in list(d, nlmixr2data::theo_sd)) {
      f <- .nlmixr(
        mk(oneIni, "cl<-exp(tcl+e.cl);v<-exp(tv+e.v);d/dt(cen)<- -cl/v*cen;cp<-cen/v;cp~add(add.sd)"),
        .d,
        "focei",
        foceiControl(print = 0L, fast = TRUE, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L)
      )
      expect_true(is.finite(f$objective))
    }
  })

  test_that("fits with and without sensScale agree: objective, gradient and end point", {
    m <- mk(
      "tka<-0.4;tcl<-1;tv<-3.4;e.ka~0.4;e.cl~0.1;e.v~0.05;add.sd<-0.7",
      "ka<-exp(tka+e.ka);cl<-exp(tcl+e.cl);v<-exp(tv+e.v)
       d/dt(depot)<- -ka*depot;d/dt(cen)<-ka*depot-cl/v*cen;cp<-cen/v;cp~add(add.sd)"
    )
    for (est in c("focei", "laplace")) {
      ctl <- if (est == "focei") foceiControl else laplaceControl
      fit <- function(on) {
        .nlmixr(
          m,
          nlmixr2data::theo_sd,
          est,
          ctl(
            print = 0L,
            fast = TRUE,
            sensScale = on,
            covMethod = "",
            calcTables = FALSE,
            sigdig = 6
          )
        )
      }
      a <- fit(FALSE)
      b <- fit(TRUE)
      nState <- function(f) length(rxode2::rxModelVars(f$foceiModel$inner)$state)
      expect_equal(nState(b), nState(a) - 1L)
      expect_equal(b$objective, a$objective, tolerance = 1e-7)
      expect_equal(b$theta, a$theta, tolerance = 1e-4)
      expect_equal(b$omega, a$omega, tolerance = 1e-3)
      th <- a$theta * 1.02
      om <- a$omega * 1.1
      ga <- nlmixr2ObjGrad(a, theta = th, omega = om)
      gb <- nlmixr2ObjGrad(b, theta = th, omega = om)
      expect_equal(gb$objective, ga$objective, tolerance = 1e-7)
      expect_lt(max(abs(gb$gradient - ga$gradient)) / max(abs(ga$gradient)), 1e-5)
    }
  })
})
