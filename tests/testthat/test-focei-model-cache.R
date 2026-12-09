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
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd)
    })
  }
  modelLL <- function() {
    ini({ tka <- 0.45; tcl <- 1; tv <- 3.45; add.sd <- 0.7; eta.ka ~ 0.6; eta.cl ~ 0.3; eta.v ~ 0.1 })
    model({
      ka <- exp(tka + eta.ka); cl <- exp(tcl + eta.cl); v <- exp(tv + eta.v)
      d/dt(depot) <- -ka * depot
      d/dt(center) <- ka * depot - cl / v * center
      cp <- center / v
      cp ~ add(add.sd) + dnorm()
    })
  }
  uiOf <- function(m, fast) {
    ui <- rxode2::rxUiDecompress(rxode2::rxode2(m))
    assign('control', foceiControl(fast = fast), envir = ui)
    list(ui)
  }
  # code changes to the real map, one field at a time, so dropping either from the key fails
  addDir <- function(real) {
    function(ui, ...) {
      d <- real(ui, ...)
      d$dirs <- c(d$dirs, 'THETA_2_')
      d
    }
  }
  ownDir <- addDir(.foceiOuterDirs)
  real <- .foceiOuterDirs
  ownTh <- function(ui, ...) {
    d <- real(ui, ...)
    d$dirTh <- rev(d$dirTh)
    d
  }
  failDir <- function(ui, ...) stop('direction map failed')

  fast <- uiOf(model, TRUE)
  map <- .foceiOuterDirSet(fast[[1]])
  expect_false(is.null(map))
  expect_false(identical(rev(map$dirTh), map$dirTh))
  original <- rxUiGet.foceiModelDigest(fast)
  expect_false(identical(with_mocked_bindings(rxUiGet.foceiModelDigest(fast), .foceiOuterDirs = ownDir), original))
  expect_false(identical(with_mocked_bindings(rxUiGet.foceiModelDigest(fast), .foceiOuterDirs = ownTh), original))
  # a failed lookup keys apart from both the real map and an out-of-scope (NULL) map
  failed <- with_mocked_bindings(rxUiGet.foceiModelDigest(fast), .foceiOuterDirs = failDir)
  noMap <- with_mocked_bindings(rxUiGet.foceiModelDigest(fast), .foceiOuterDirs = function(ui, ...) NULL)
  expect_false(identical(failed, original))
  expect_false(identical(failed, noMap))

  # an ll() endpoint keys on the ll() direction set
  fastLL <- uiOf(modelLL, TRUE)
  expect_true(.foceiLLGradInScope(fastLL[[1]]))
  expect_false(is.null(.foceiOuterDirSet(fastLL[[1]])))
  originalLL <- rxUiGet.foceiModelDigest(fastLL)
  expect_false(identical(
    with_mocked_bindings(rxUiGet.foceiModelDigest(fastLL), .foceiOuterDirsLL = addDir(.foceiOuterDirsLL)),
    originalLL
  ))

  plain <- uiOf(model, FALSE)
  expect_identical(
    with_mocked_bindings(rxUiGet.foceiModelDigest(plain), .foceiOuterDirs = ownDir),
    rxUiGet.foceiModelDigest(plain)
  )
})
