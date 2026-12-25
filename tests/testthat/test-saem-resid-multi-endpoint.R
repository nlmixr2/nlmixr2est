# Two endpoints whose records interleave; the second is 10 times the first
.twoEndpointData <- function(cl, n = 40L) {
  tm <- c(0.5, 1, 2, 4, 8, 12, 24)
  rxode2::rxWithSeed(42, {
    grp <- ifelse(rxode2::rxunif(0, 1, n) < 0.5, 1L, 2L)
    eta <- rxode2::rxnorm(0, 0.2, n)
    obs <- do.call(
      rbind,
      lapply(seq_len(n), function(i) {
        k <- cl[grp[i]] * exp(eta[i]) / 20
        f <- 16 * 1.1 / (1.1 - k) * (exp(-k * tm) - exp(-1.1 * tm))
        one <- function(dvid, f, a, p) {
          data.frame(
            ID = i,
            TIME = tm,
            AMT = 0,
            EVID = 0,
            DVID = dvid,
            DV = f + rxode2::rxnorm(0, 1, length(tm)) * sqrt(a^2 + (p * f)^2)
          )
        }
        rbind(one("cp", f, 0.1, 0.05), one("ef", 10 * f, 3, 0.2))
      })
    )
    d <- rbind(data.frame(ID = seq_len(n), TIME = 0, AMT = 320, EVID = 1, DVID = "cp", DV = NA_real_), obs)
    d[order(d$ID, d$TIME, -d$EVID, d$DVID), ]
  })
}

.expectTwoEndpointResid <- function(fit) {
  th <- fit$theta
  expect_true(th[["a1"]] > 0.07 && th[["a1"]] < 0.14)
  expect_true(th[["p1"]] > 0.04 && th[["p1"]] < 0.065)
  expect_true(th[["a2"]] > 2 && th[["a2"]] < 4)
  expect_true(th[["p2"]] > 0.16 && th[["p2"]] < 0.24)
}

test_that("saem fits each endpoint's combined error to its own rows (#2341)", {
  skip_on_cran()

  mod <- function() {
    ini({
      tka <- fix(log(1.1))
      tcl <- log(2)
      tv <- fix(log(20))
      eta.cl ~ 0.04
      a1 <- 0.5
      p1 <- 0.2
      a2 <- 1
      p2 <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- exp(tcl + eta.cl)
      v <- exp(tv)
      cp <- linCmt()
      ef <- 10 * cp
      cp ~ add(a1) + prop(p1)
      ef ~ add(a2) + prop(p2)
    })
  }

  fit <- suppressWarnings(nlmixr2(
    mod,
    .twoEndpointData(c(3, 3)),
    est = "saem",
    saemControl(print = 0, nBurn = 200L, nEm = 200L, calcTables = FALSE, covMethod = "")
  ))
  .expectTwoEndpointResid(fit)
})

test_that("msaem mixture with two combined-error endpoints (#2341)", {
  skip_on_cran()

  mod <- function() {
    ini({
      tka <- fix(log(1.1))
      tcl1 <- fix(log(1.2))
      tcl2 <- fix(log(6))
      tv <- fix(log(20))
      p <- 0.5
      eta.cl ~ 0.04
      a1 <- 0.5
      p1 <- 0.2
      a2 <- 1
      p2 <- 0.1
    })
    model({
      ka <- exp(tka)
      cl <- mix(exp(tcl1 + eta.cl), p, exp(tcl2 + eta.cl))
      v <- exp(tv)
      cp <- linCmt()
      ef <- 10 * cp
      cp ~ add(a1) + prop(p1)
      ef ~ add(a2) + prop(p2)
    })
  }

  fit <- suppressWarnings(nlmixr2(
    mod,
    .twoEndpointData(c(1.2, 6)),
    est = "saem",
    saemControl(print = 0, nBurn = 200L, nEm = 200L, calcTables = FALSE, covMethod = "", mixSampleMethod = "msaem")
  ))
  .expectTwoEndpointResid(fit)
})
