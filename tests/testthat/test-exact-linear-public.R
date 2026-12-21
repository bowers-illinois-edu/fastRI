test_that("the public exact tail uses the requested scale and includes ties", {
  tail_fun <- getExportedValue("fastRI", "exact_linear_tail")
  y <- c(0, 0, 0, 1, 1)
  z <- c(1, 0, 0, 1, 0)
  # Six ties, one strictly larger sum and three strictly smaller sums.
  expect_equal(tail_fun(y, z), 7/10, tolerance = 1e-12)
  expect_equal(tail_fun(y, z, lower.tail = TRUE, log.p = TRUE),
               log(9/10), tolerance = 1e-12)
  expect_identical(tail_fun(rep(1, 5), z, log.p = TRUE), 0)
})

test_that("the public tail conditions on strata and forwards the log request", {
  tail_fun <- getExportedValue("fastRI", "exact_linear_tail")
  # Without the pair constraints there would be choose(2200, 1100)
  # possible assignments. With them 1,101 of 2^1100 miss at most one high score.
  y <- rep(1:0, 1100)
  b <- rep(1:1100, each = 2)
  z <- c(rep(1:0, 1099), 0:1)
  expect_silent(lp <- tail_fun(y, z, strata = b, log.p = TRUE,
                               max_array_bytes = 0))
  expect_identical(typeof(lp), "double")
  expect_length(lp, 1)
  expect_null(names(lp))
  expect_lt(abs(lp - (log(1101) - 1100 * log(2))), 1e-9)
  expect_warning(p <- tail_fun(y, z, strata = b), "log.p", fixed = TRUE)
  expect_identical(p, 0)
})

test_that("the public tail validates flags and honors the state limit", {
  tail_fun <- getExportedValue("fastRI", "exact_linear_tail")
  for (bad in list(NA, 1, "TRUE", logical(), c(TRUE, FALSE))) {
    expect_error(tail_fun(1:2, 1:0, log.p = bad), "log[.]p.*(TRUE.*FALSE|logical)")
    expect_error(tail_fun(1:2, 1:0, lower.tail = bad),
                 "lower[.]tail.*(TRUE.*FALSE|logical)")
  }
  expect_error(tail_fun(rep(1:0, 8), c(rep(1:0, 4), rep(0:1, 4)),
                        rep(1:8, each = 2), log.p = TRUE, max_states = 1),
               "exceed.*max_states")
})
