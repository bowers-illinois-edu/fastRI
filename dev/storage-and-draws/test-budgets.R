# From the repository root with R_LIBS pointing to the installed package:
# Rscript --vanilla dev/storage-and-draws/test-budgets.R
library(testthat)
tail_probability <- getFromNamespace(".exact_linear_tail", "fastRI")

test_that("a larger budget changes storage without changing either rank tail", {
  # Treat half of ranks 1:128. With 64 treated we need 65 rows and
  # columns from zero through sum(65:128). This needs more than 2 MiB
  # on both machines. At 8 MiB the choice depends on sizeof(long double).
  bytes <- 2 * 65 * (1 + sum(65:128)) * .Machine$sizeof.longdouble
  y <- 1:128
  # U is the rank sum minus the smallest possible sum. Work from
  # individual probabilities so that tiny upper tails stay positive.
  u <- 0:4096
  mass <- stats::dwilcox(u, 64, 64)
  expect_equal(sum(mass), 1, tolerance = 1e-11)
  mass <- mass / sum(mass)
  cases <- list(center = 33:96, cutoff = c(38:75, 77:102), farther = 55:118,
                rare = c(64, 66:128))
  for (name in names(cases)) {
    z <- as.integer(y %in% cases[[name]])
    observed <- sum(y * z) - sum(1:64)
    if (name == "cutoff") {
      expect_true(abs(sum(mass[u >= observed]) - 0.05) < 0.005)
    }
    if (name == "rare") {
      expect_equal(sum(mass[u >= observed]) * choose(128, 64), 2,
                   tolerance = 1e-11)
    }
    for (lower in c(FALSE, TRUE)) {
      truth <- if (lower) { sum(mass[u <= observed]) } else { sum(mass[u >= observed]) }
      for (mib in c(0, 2, 8, 16, 32)) {
        budget <- mib * 2^20
        fit <- tail_probability(y, z, lower.tail = lower,
                                max_array_bytes = budget, diagnostics = TRUE)
        use_array <- bytes <= budget
        expect_identical(fit$storage, if (use_array) { "array" } else { "map" })
        expect_equal(fit$array_bytes, if (use_array) { bytes } else { 0 }, tolerance = 0)
        expect_equal(fit$p.value / truth, 1, tolerance = 1e-10,
                     info = paste(name, lower, mib))
      }
    }
  }
})

test_that("wider gaps can require more bytes without adding any attainable sum", {
  # Positive scaling preserves all ties. At multiplier 8 the arrays for
  # 1:64 need about as much space as the unscaled arrays for 1:128.
  z <- as.integer(1:64 %in% 21:52)
  u <- 0:1024
  mass <- stats::dwilcox(u, 32, 32)
  expected <- sum(mass[u >= sum(21:52) - sum(1:32)]) / sum(mass)
  for (scale in c(1, 8, 16, 32)) {
    bytes <- 2 * 33 * (1 + scale * sum(33:64)) * .Machine$sizeof.longdouble
    for (mib in c(0, 2, 8, 16, 32, 64)) {
      fit <- tail_probability(scale * 1:64, z, max_array_bytes = mib * 2^20,
                              diagnostics = TRUE)
      expect_identical(fit$storage, if (bytes <= mib * 2^20) { "array" } else { "map" })
      expect_equal(fit$p.value / expected, 1, tolerance = 1e-11)
    }
  }
})

test_that("the array size cannot predict how many partial sums survive", {
  # At maximum minus one, every branch except the top choice or a
  # loss of one is either certain or impossible. The center requires
  # more unresolved choices with exactly the same rank scores.
  rare <- as.integer(1:128 %in% c(64, 66:128))
  center <- as.integer(1:128 %in% 33:96)
  for (budget in c(0, 16 * 2^20)) {
    p <- tail_probability(1:128, rare, max_states = 2, max_array_bytes = budget)
    expect_equal(p * choose(128, 64), 2, tolerance = 1e-10)
    expect_error(tail_probability(1:128, center, max_states = 2,
                                  max_array_bytes = budget), "exceed.*max_states")
  }
})
