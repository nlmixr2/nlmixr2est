# The conditional inner Hessian of a linCmt() model with a time-varying
# covariate under locf: the second-order model is walked through a private
# lhs buffer (it is wider than the pool), so lag() of the carry's covariate
# copy read a stale previous record and the first-order sensitivities were 0.
test_that("detHessian = 'conditional' of a linCmt() model matches the ODE under locf", {
  skip_on_cran()
  skip_if_not(.foceiLinCmtHasSecondOrder())
  mk <- function(lin, err) {
    .pred <- if (lin) "cp <- linCmt()" else "d/dt(A1) <- -cl/v*A1; cp <- A1/v"
    eval(parse(
      text = sprintf(
        "function() {
          ini({ tcl <- log(2); tv <- log(20); eta.cl ~ 0.09; %s })
          model({ cl <- exp(tcl + eta.cl) * (WT / 70)^0.75; v <- exp(tv); %s; cp ~ %s })
        }",
        if (err == "prop") "prop.sd <- 0.2" else "add.sd <- 0.3",
        .pred,
        if (err == "prop") "prop(prop.sd)" else "add(add.sd)"
      )
    ))
  }
  .obs <- c(0.37, 0.9, 1.6, 2.7, 4.3, 6.1, 9.2, 14.1, 21.3)
  .d <- do.call(
    rbind,
    lapply(1:3, function(i) {
      rbind(
        data.frame(ID = i, TIME = 0, EVID = 1, AMT = 100, CMT = 1),
        data.frame(ID = i, TIME = .obs, EVID = 0, AMT = 0, CMT = 1)
      )
    })
  )
  .d$WT <- 70 + 5 * (.d$ID %% 5) + 0.8 * .d$TIME * (1 + 0.1 * (.d$ID %% 3))
  set.seed(3)
  .d$DV <- ifelse(.d$EVID == 0, 4 * exp(-0.15 * .d$TIME) * exp(rnorm(nrow(.d), 0, 0.15)), 0)
  .rc <- rxode2::rxControl(atol = 1e-10, rtol = 1e-10, atolSens = 1e-10, rtolSens = 1e-10, cores = 1L)
  .fit <- function(lin, err, ctl) {
    suppressWarnings(suppressMessages(nlmixr2(
      mk(lin, err),
      .d,
      "focei",
      control = do.call(
        foceiControl,
        c(
          list(print = 0L, covMethod = "", calcTables = FALSE, maxOuterIterations = 0L, rxControl = .rc, fast = TRUE),
          ctl
        )
      )
    )))
  }
  # with prop() the variance depends on eta, so its second order enters too
  for (.err in c("add", "prop")) {
    for (.ctl in list(
      list(detHessian = "conditional"),
      list(detHessian = "conditional", innerHessian = "conditional")
    )) {
      .lin <- .fit(TRUE, .err, .ctl)
      .ode <- .fit(FALSE, .err, .ctl)
      expect_equal(.lin$objf, .ode$objf, tolerance = 1e-5)
      expect_equal(unname(unlist(.lin$env$phiH)), unname(unlist(.ode$env$phiH)), tolerance = 1e-5)
    }
  }
})
