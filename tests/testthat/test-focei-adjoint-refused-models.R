nmTest({
  # A subject the adjoint route refuses at run time takes the forward analytic gradient, whatever the model: several
  # endpoints, a modeled f(), alag(), or an eta in an initial condition included (the forward model is built for all).
  .skipRef <- function() {
    skip_on_cran()
    skip_if_not(.foceiAdjointRxOk(), "this rxode2 has no discrete adjoint")
    skip_if_not("liblsodaadj" %in% names(rxode2::odeMethodToInt(NULL)), "this rxode2 has no discrete adjoint engine")
    skip_if_not(all(.rxode2Optional()[c("adjCheckSet", "adjCheckStat")]), "this rxode2 has no reversal check slots")
  }
  .pk <- function(ini, mod, extra = "") {
    eval(parse(
      text = paste0(
        "function() {\nini({ tka <- 0.3; tcl <- -1; tv <- 1.5; eta.cl ~ 0.1; eta.v ~ 0.08; add.sd <- 0.2; ",
        ini,
        " })\nmodel({ ka <- exp(tka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)\n",
        "d/dt(depot) <- -ka * depot\nd/dt(center) <- ka * depot - cl / v * center\n",
        mod,
        "\n})\n}"
      )
    ))
  }
  .nsub <- 6L
  .ts <- c(0.5, 1, 2, 4, 8, 12, 24)
  .dat <- function(cmts) {
    set.seed(5)
    do.call(
      rbind,
      lapply(seq_len(.nsub), function(i) {
        rbind(
          data.frame(ID = i, TIME = 0, EVID = 1L, AMT = 100, CMT = "depot", DV = NA_real_),
          do.call(
            rbind,
            lapply(cmts, function(.c) {
              data.frame(
                ID = i,
                TIME = .ts,
                EVID = 0L,
                AMT = 0,
                CMT = .c,
                DV = 2 + 3 * exp(-0.2 * .ts) + stats::rnorm(length(.ts), 0, 0.1)
              )
            })
          )
        )
      })
    )
  }
  .sort <- function(d) d[order(d$ID, d$TIME, -d$EVID), ]
  .ctl <- function(adj, cores = 1L) {
    foceiControl(
      print = 0L,
      covMethod = "",
      calcTables = FALSE,
      fast = TRUE,
      adjointGrad = adj,
      etaPolish = "none",
      outerOpt = "nlminb",
      sigdig = 8,
      maxOuterIterations = 0L,
      maxInnerIterations = 300L,
      rxControl = rxode2::rxControl(method = "liblsoda", atol = 1e-10, rtol = 1e-10, cores = cores)
    )
  }
  .fit <- function(mod, dat, adj, cores = 1L) {
    .msg <- character(0)
    .f <- withCallingHandlers(
      suppressWarnings(nlmixr2(mod, dat, "focei", .ctl(adj, cores))),
      message = function(m) {
        .msg <<- c(.msg, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(fit = .f, msg = .msg)
  }
  .rel <- function(a, b) max(abs(a - b)) / max(abs(b))
  .models <- list(
    twoEndpoints = list(
      mod = .pk(
        "tkin <- 0.5; tkout <- -0.5; add.e <- 0.3",
        paste(
          "kin <- exp(tkin); kout <- exp(tkout); cc <- center / v; ic <- 2",
          "d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp",
          "cp <- cc; cp ~ add(add.sd) | center; e <- resp; e ~ add(add.e) | resp",
          sep = "\n"
        )
      ),
      cmts = c("center", "resp")
    ),
    etaInF = list(
      mod = .pk(
        "tf <- 0.4; eta.f ~ 0.05",
        "f(depot) <- 1 / (1 + exp(-(tf + eta.f)))\ncp <- center / v; cp ~ add(add.sd)"
      ),
      cmts = "center"
    ),
    lag = list(
      mod = .pk("tlag <- -1", "alag(depot) <- exp(tlag)\ncp <- center / v; cp ~ add(add.sd)"),
      cmts = "center"
    ),
    etaInIc = list(
      mod = .pk(
        "tkin <- 0.5; tkout <- -0.5; tr <- 1; eta.r ~ 0.1; add.e <- 0.3",
        paste(
          "kin <- exp(tkin); kout <- exp(tkout); cc <- center / v; ic <- 2",
          "d/dt(resp) <- kin * (1 - cc / (ic + cc)) - kout * resp",
          "resp(0) <- exp(tr + eta.r)",
          "cp <- cc; cp ~ add(add.sd) | center; e <- resp; e ~ add(add.e) | resp",
          sep = "\n"
        )
      ),
      cmts = c("center", "resp")
    )
  )
  for (.nm in names(.models)) {
    local({
      .m <- .models[[.nm]]
      .n <- .nm
      test_that(paste0("refused subjects take the forward gradient: ", .n), {
        .skipRef()
        on.exit(Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE"), add = TRUE)
        .d <- .sort(.dat(.m$cmts))
        Sys.unsetenv("NLMIXR2EST_ADJ_CHECK_FORCE")
        .g0 <- .foceiGradDirect(.fit(.m$mod, .d, FALSE)$fit)
        # every subject refused: the gradient is the all-forward one
        Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = paste0(seq_len(.nsub) - 1L, ":99", collapse = ","))
        .rA <- .fit(.m$mod, .d, TRUE)
        expect_equal(.rA$fit$env$nAdjFwdInd, .nsub)
        expect_equal(.rA$fit$env$nOuterFdInd, 0L)
        expect_lt(.rel(.foceiGradDirect(.rA$fit), .g0), 1e-7)
        # two subjects refused: the others stay on the adjoint, the total is the forward one
        Sys.setenv(NLMIXR2EST_ADJ_CHECK_FORCE = "1:99,4:99")
        .r1 <- .fit(.m$mod, .d, TRUE)
        .g1 <- .foceiGradDirect(.r1$fit)
        expect_equal(.r1$fit$env$nAdjFwdInd, 2L)
        expect_equal(.r1$fit$env$nOuterFdInd, 0L)
        expect_gt(.r1$fit$env$nAdjSeeded, 0L)
        expect_lt(.rel(.g1, .g0), 1e-7)
        # 1 and 4 threads give the same gradient
        .g4 <- .foceiGradDirect(.fit(.m$mod, .d, TRUE, cores = 4L)$fit)
        expect_identical(.g4, .g1)
      })
    })
  }
})
