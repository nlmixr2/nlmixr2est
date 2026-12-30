# An mtime() declared after the line that reads it (#2290): rxS() met `t >= t1`
# before it knew t1 was an mtime and wrote it as a second, fixed switch.
nmTest({
  test_that("an mtime() declaration moves above the first use of its variable", {
    .txt <- paste(
      c(
        "ka=exp(THETA[1]);",
        "d/dt(depot)=-ka*depot;",
        "d/dt(center)=ka*depot-center*(1+0.1*(t>=t1));",
        "mtime(t1)=exp(THETA[4]);"
      ),
      collapse = "\n"
    )
    .l <- strsplit(.rxMtimeHoist(.txt), "\n")[[1]]
    expect_equal(.l[1], "mtime(t1)=exp(THETA[4]);")
    expect_length(.l, 4L)
  })

  test_that("an mtime() declaration goes after the definitions it reads", {
    .txt <- paste(
      c(
        "ka=exp(THETA[1]);",
        "tsw=exp(THETA[4]);",
        "d/dt(center)=-ka*center*(1+0.1*(t>=t1));",
        "mtime(t1)=tsw+1;"
      ),
      collapse = "\n"
    )
    .l <- strsplit(.rxMtimeHoist(.txt), "\n")[[1]]
    expect_equal(.l[3], "mtime(t1)=tsw+1;")
    # ...through the names those definitions read, so none is assigned again below it
    .txt <- paste(
      c(
        "a=exp(THETA[1]);",
        "b=a;",
        "a=2;",
        "d/dt(x)=-x*(t>=t1);",
        "mtime(t1)=b;"
      ),
      collapse = "\n"
    )
    .l <- strsplit(.rxMtimeHoist(.txt), "\n")[[1]]
    expect_equal(.l[4], "mtime(t1)=b;")
    # a later mtime reading an earlier one follows it
    .txt <- paste(
      c(
        "d/dt(center)=-center*(1+0.1*(t>=ta)+0.1*(t>=tb));",
        "mtime(ta)=exp(THETA[1]);",
        "mtime(tb)=ta+3;"
      ),
      collapse = "\n"
    )
    .l <- strsplit(.rxMtimeHoist(.txt), "\n")[[1]]
    expect_equal(.l[1:2], c("mtime(ta)=exp(THETA[1]);", "mtime(tb)=ta+3;"))
  })

  test_that("an mtime() declaration that cannot move above its use is left alone", {
    # its right hand side reads a name assigned after the use
    .txt <- paste(
      c(
        "d/dt(center)=-center*(1+0.1*(t>=t1));",
        "tsw=exp(THETA[4]);",
        "mtime(t1)=tsw;"
      ),
      collapse = "\n"
    )
    expect_identical(.rxMtimeHoist(.txt), .txt)
    # declared before the use already
    .txt <- "mtime(t1)=exp(THETA[4]);\nd/dt(center)=-center*(1+0.1*(t>=t1));"
    expect_identical(.rxMtimeHoist(.txt), .txt)
  })

  test_that("an mtime() declaration is never moved into an if block", {
    .txt <- paste(
      c(
        "if (WT>70) {",
        "tsw=exp(THETA[4]);",
        "} else {",
        "tsw=exp(THETA[5]);",
        "}",
        "d/dt(center)=-center*(1+0.1*(t>=t1));",
        "mtime(t1)=tsw;"
      ),
      collapse = "\n"
    )
    .l <- strsplit(.rxMtimeHoist(.txt), "\n")[[1]]
    expect_equal(.l[6], "mtime(t1)=tsw;")
    expect_equal(.l[5], "}")
  })

  .m <- function() {
    ini({
      tka <- 0.45
      tcl <- 1
      tv <- 3.45
      tf <- -1
      eta.cl ~ 0.3
      eta.v ~ 0.1
      add.sd <- 0.7
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv + eta.v)
      d / dt(depot) <- -ka * depot
      d / dt(center) <- ka * depot - cl / v * center * (1 + 0.1 * (t >= t1))
      mtime(t1) <- exp(tf)
      cp <- center / v
      cp ~ add(add.sd)
    })
  }

  test_that("a switch at an mtime() declared after it is the mtime itself", {
    skip_if_not(.rxSLoadsMtime() && .rxSHasTimeSwitch())
    .s <- rxode2::rxUiDecompress(rxode2::rxode2(.m))$loadPruneSens
    expect_length(.s$..tswOrd, 0L)
    expect_equal(.s$..mtime, "mtime(t1)~exp(THETA[4])")
  })

  test_that("the FOCEi fast gradient of an mtime() declared after its use is exact", {
    skip_on_cran()
    skip_if_not(.rxSLoadsMtime() && .rxSHasTimeSwitch())
    # rxode2's sensitivity pruning keeps the rows a moving mtime() seeds
    skip_if_not(exists(".rxSensHasEvents", envir = asNamespace("rxode2"), inherits = FALSE))
    .d <- nlmixr2data::theo_sd
    .d$EVID[.d$EVID != 0] <- 1
    .tol <- 1e-12
    .fit <- suppressMessages(nlmixr2(
      .m,
      .d,
      "focei",
      foceiControl(
        print = 0L,
        covMethod = "",
        calcTables = FALSE,
        fast = TRUE,
        maxOuterIterations = 0L,
        sigdig = 10,
        rxControl = rxode2::rxControl(
          atol = .tol,
          rtol = .tol,
          atolSens = .tol,
          rtolSens = .tol,
          method = "dop853"
        )
      )
    ))
    .g <- nlmixr2ObjGrad(.fit)
    expect_gt(attr(.g, "nAnalyticGradDirect"), 0L)
    .th <- .fit$theta
    .of <- function(.n, .h) {
      .tp <- .th
      .tp[.n] <- .tp[.n] + .h
      nlmixr2ObjGrad(.fit, theta = .tp)$objective
    }
    .cd <- function(.n, .h) (.of(.n, .h) - .of(.n, -.h)) / (2 * .h)
    for (.n in c("tka", "tf")) {
      .fd <- (4 * .cd(.n, 1e-3) - .cd(.n, 2e-3)) / 3
      expect_equal(.g$gradient[[.n]], .fd, tolerance = 1e-6, label = .n)
    }
  })
})
