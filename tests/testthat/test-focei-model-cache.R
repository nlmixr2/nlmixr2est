test_that('compiled FOCEi cache keys distinguish rxode2 versions and builds', {
  model <- function() {
    ini({ level <- .2; error <- .2; eta ~ .3 })
    model({ prediction <- level + eta; prediction ~ add(error) })
  }
  ui <- list(rxode2::.copyUi(suppressMessages(nlmixr2(model))))
  original <- rxUiGet.foceiModelDigest(ui)
  expect_identical(rxUiGet.foceiModelDigest(ui), original)
  for (field in c('version', 'md5')) {
    other <- rxode2::rxVersion()
    other[field] <- paste0(other[field], '-other')
    updated <- with_mocked_bindings(
      rxUiGet.foceiModelDigest(ui),
      rxVersion = function(...) other,
      .package = 'rxode2'
    )
    expect_false(identical(updated, original), info = field)
  }
})

test_that('the compiled FOCEi cache key follows the outer sensitivity direction map', {
  model <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      linCmt() ~ add(add.sd)
    })
  }
  uiOf <- function(fast) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(model))
    assign('control', foceiControl(fast = fast), envir = ui)
    list(ui)
  }
  # a code change that gives a mu-referenced theta its own direction
  ownDir <- function(ui, ...) list(dirs = c('ETA_1_', 'ETA_2_', 'ETA_3_', 'THETA_2_'), dirTh = c(1L, 4L, 3L))
  fast <- uiOf(TRUE)
  original <- rxUiGet.foceiModelDigest(fast)
  expect_false(identical(with_mocked_bindings(rxUiGet.foceiModelDigest(fast), .foceiOuterDirs = ownDir), original))
  plain <- uiOf(FALSE)
  expect_identical(
    with_mocked_bindings(rxUiGet.foceiModelDigest(plain), .foceiOuterDirs = ownDir),
    rxUiGet.foceiModelDigest(plain)
  )
})
