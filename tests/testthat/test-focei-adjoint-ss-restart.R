nmTest({
  test_that("zero initial values are written for the tangents of a state with an assigned initial value only", {
    .base <- c("r", "r_c", "z", "rx_as_r_ETA_1_", "rx_as_r_ETA_2_", "rx_as_r_c_ETA_1_", "rx_as_z_ETA_1_", "rx_sg_r")
    .ic <- c("r(0)=exp(ETA_2_+THETA_4_)", "rx_as_r_ETA_2_(0)=exp(ETA_2_+THETA_4_)", "z(0)=0")
    expect_identical(
      .foceiAdjointIcZero(.ic, .base, c("r", "r_c", "z")),
      c("rx_as_r_ETA_1_(0)=0*THETA_1_", "rx_sg_r(0)=0*THETA_1_")
    )
    expect_identical(.foceiAdjointIcZero(.ic[3], .base, c("r", "r_c", "z")), character(0))
  })

  test_that("the adjoint gradient restarts the tangents with their states at a later steady-state dose", {
    # needs an rxode2 that keeps an assigned zero an expression (nlmixr2/rxode2#2977) and whose adjoint knows a steady
    # state that depends on where its search starts (nlmixr2/rxode2#2969)
    .opt <- suppressMessages(rxode2::rxOptExpr("d/dt(b)=0\nb(0)=0*k\nd/dt(a)=-k*a*b"))
    skip_if_not(grepl("b(0)=0*k", gsub(" ", "", .opt), fixed = TRUE), "rxode2 folds an assigned initial value")
    .a <- suppressWarnings(rxode2::rxSolveAdjointRk4(
      "d/dt(a)=-k*a\nd/dt(b)=0\nb(0)=exp(tb)",
      rxode2::et(amt = 1, cmt = "a", ii = 12, ss = 1) |> rxode2::et(1),
      params = c(k = 0.3, tb = 0),
      calcSens = c("k", "tb"),
      method = "liblsodaadj",
      maxSS = 100L
    ))
    skip_if_not(isTRUE(all.equal(.a$rx__sens_b_BY_tb__, 1)), "rxode2's adjoint loses the start of a steady state")
    # r + rc / v is conserved: the steady state depends on where its search starts
    .f <- function() {
      ini({
        tka <- 0.2
        tcl <- -1
        tv <- 1
        tr <- 1
        tkon <- -4
        eta.ka ~ 0.09
        eta.cl ~ 0.09
        eta.r ~ 0.05
        add.sd <- 0.3
      })
      model({
        ka <- exp(tka + eta.ka)
        cl <- exp(tcl + eta.cl)
        v <- exp(tv)
        r0 <- exp(tr + eta.r)
        kon <- exp(tkon)
        koff <- 0.3
        d/dt(depot) <- -ka * depot
        d/dt(central) <- ka * depot - cl / v * central - kon * central * r * v + koff * rc
        d/dt(r) <- -kon * central * r + koff * rc / v
        d/dt(rc) <- kon * central * r * v - koff * rc
        r(0) <- r0
        cp <- central / v
        cp ~ add(add.sd)
      })
    }
    .row <- function(id, ss) {
      data.frame(
        id = id,
        time = c(0, 1, 2.5, 3, 4, 8, 11),
        evid = c(1, 0, 0, 1, 0, 0, 0),
        amt = c(50, 0, 0, 100, 0, 0, 0),
        ii = c(0, 0, 0, 12, 0, 0, 0),
        ss = c(0, 0, 0, ss, 0, 0, 0),
        cmt = c("depot", "cp", "cp", "depot", "cp", "cp", "cp"),
        dv = c(0, 9, 10, 0, 18, 13, 9) * (1 + 0.1 * id)
      )
    }
    for (.ss in 1:2) {
      .dat <- rbind(.row(1, .ss), .row(2, .ss))
      .g <- lapply(c(FALSE, TRUE), function(.adj) {
        .r <- new.env()
        .hook <- function(par, fn, gr, ...) {
          fn(par)
          .r$g <- as.numeric(gr(par))
          list(x = par, convergence = 0L, message = "gradient only")
        }
        .fit <- suppressMessages(suppressWarnings(nlmixr2(
          .f,
          .dat,
          "focei",
          foceiControl(
            print = 0L,
            covMethod = "",
            calcTables = FALSE,
            fast = TRUE,
            adjointGrad = .adj,
            etaPolish = "none",
            sigdig = 8,
            rxControl = rxode2::rxControl(
              method = "liblsoda",
              atol = 1e-11,
              rtol = 1e-11,
              ssAtol = 1e-11,
              ssRtol = 1e-11,
              maxSS = 20000L,
              cores = 1L
            ),
            outerOpt = .hook
          )
        )))
        if (.adj) {
          expect_gt(.fit$env$nAdjSeeded, 0)
        }
        .r$g
      })
      expect_lt(max(abs(.g[[2]] - .g[[1]])) / max(abs(.g[[1]])), 1e-7)
    }
  })
})
