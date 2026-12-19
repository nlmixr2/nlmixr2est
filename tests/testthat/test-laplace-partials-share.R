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
      .b <- eval(parse(text = as.character(.plain[[.n]])), .env)
      expect_equal(.a, .b, tolerance = 1e-12, info = .n)
    }
  })

  test_that(".foceiLapPartials: `moving` drops the partials the chain rule never reads", {
    skip_if_not_installed("symengine")
    .S <- symengine::S
    .G <- .S(
      "-0.5*(DV-rx_u1_)^2/(rx_u2_*rx_u1_)^2 - log(rx_u2_*rx_u1_) + rx_u3_^2*rx_u1_^2 + rx_u2_^2*rx_u3_^2*rx_u1_ + rx_u3_^3*rx_u2_"
    )
    .sp <- list(syms = c("rx_u1_", "rx_u2_", "rx_u3_"), G = .G)
    .all <- .foceiLapPartials(.sp, 3L, function(e) as.character(e))
    .mv <- .foceiLapPartials(.sp, 3L, function(e) as.character(e), moving = c(TRUE, FALSE, FALSE))
    # second partials need one moving index, third partials two
    .keep2 <- c("rx_Lp2_1_1_", "rx_Lp2_1_2_", "rx_Lp2_1_3_")
    .keep3 <- c("rx_Lp3_1_1_1_", "rx_Lp3_1_1_2_", "rx_Lp3_1_1_3_")
    expect_setequal(names(.mv)[grepl("^rx_Lp[23]", names(.mv))], c(.keep2, .keep3))
    expect_identical(.foceiLapPartials(.sp, 3L, function(e) as.character(e), moving = rep(TRUE, 3L)), .all)
    # two moving arguments keep every partial with two moving indices
    .m2 <- .foceiLapPartials(.sp, 3L, function(e) as.character(e), moving = c(TRUE, TRUE, FALSE))
    expect_true(all(c("rx_Lp3_1_2_3_", "rx_Lp3_1_1_3_", "rx_Lp3_2_2_3_") %in% names(.m2)))
    expect_false(any(c("rx_Lp3_1_3_3_", "rx_Lp3_3_3_3_", "rx_Lp2_3_3_") %in% names(.m2)))
  })
})
