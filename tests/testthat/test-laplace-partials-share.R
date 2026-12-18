nmTest({
  test_that(".foceiLapPartials: the shared text gives the values of the unshared text", {
    skip_if_not(.rxHasSeShare())
    skip_if_not_installed("symengine")
    .S <- symengine::S
    # a Gaussian log-density with a proportional-error variance in two arguments
    .G <- .S("-0.5*(DV-rx_u1_)^2/(rx_u2_*rx_u1_)^2 - log(rx_u2_*rx_u1_)")
    .sp <- list(syms = c("rx_u1_", "rx_u2_"), G = .G)
    .shared <- .foceiLapPartials(.sp, 3L, function(e) rxode2::rxFromSE(e))
    expect_true(length(attr(.shared, "defs")) > 0L)
    .env <- new.env()
    .env$Rx_pow_di <- function(x, n) x^n
    .env$DV <- 1.7
    .env$rx_u1_ <- 0.9
    .env$rx_u2_ <- 0.3
    for (.d in attr(.shared, "defs")) {
      eval(parse(text = sub("~", "<-", .d, fixed = TRUE)), .env)
    }
    .plain <- local({
      .D <- function(.e, .i) symengine::D(.e, .S(.sp$syms[.i]))
      .o <- list()
      for (.i in 1:2) {
        .d1 <- .D(.G, .i)
        .o[[paste0("rx_Lp1_", .i, "_")]] <- .d1
        for (.j in .i:2) {
          .d2 <- .D(.d1, .j)
          .o[[paste0("rx_Lp2_", .i, "_", .j, "_")]] <- .d2
          for (.k in .j:2) {
            .o[[paste0("rx_Lp3_", .i, "_", .j, "_", .k, "_")]] <- .D(.d2, .k)
          }
        }
      }
      .o
    })
    expect_equal(sort(names(.shared)), sort(names(.plain)))
    for (.n in names(.shared)) {
      .a <- eval(parse(text = .shared[[.n]]), .env)
      .b <- eval(parse(text = rxode2::rxFromSE(.plain[[.n]])), .env)
      expect_equal(.a, .b, tolerance = 1e-12, info = .n)
    }
  })
})
