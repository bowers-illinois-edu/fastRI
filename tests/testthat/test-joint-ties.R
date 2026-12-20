# At large positive tilts, almost all the weight is on assignments
# that omit the lowest score. Moving that score to another row must
# not introduce variance among tied sums. Include two of four so the
# design need not qualify for the exact one-choice calculation.
test_that("a tiny variance among tied scores survives every row order", {
  b <- rep(1, 4)
  for (m in 1:3) {
    # After scaling, the gap between the two treated sums is 4/3.
    # The low score is included in choose(3,m-1) assignments and
    # omitted in choose(3,m). Weight each by exp(100 * scaled sum).
    odds <- choose(3, m - 1) / choose(3, m) * exp(-100 * (4/3))
    expected <- (4/3)^2 * odds / (1 + odds)^2
    for (i in 1:4) {
      x <- rep(1, 4)
      x[i] <- -3
      for (sign in c(-1, 1)) {
        cg <- fastperm_linear_cgf(sign * x, 1:4 <= m, b)
        expect_lt(abs(cg$scaled$d2(sign * 100) / expected - 1), 1e-12,
                  label = paste("treated", m, "row", i, "sign", sign))
      }
    }
  }
})

# This is the one-component example from dev/release/test-linear-callers.R.
# Three higher scores and one lower give a sum of 2 in units of the
# higher score. R can lose a digit by adding in the original units first.
test_that("changing the units of four symmetric pairs preserves the observed tail", {
  x <- rep(c(-1, 1), 4)
  z <- c(rep(0:1, 3), 1:0)
  b <- rep(1:4, each = 2)
  for (sign in c(-1, 1)) {
    side <- if (sign > 0) { "greater" } else { "less" }
    base <- fastperm_spa_linear(sign * x, z, b, side)
    for (unit in c(1e154, 1e-200)) {
      fit <- fastperm_spa_linear(sign * unit * x, z, b, side)
      expect_equal(fit$cgf$scaled$observed, sign * 2, tolerance = 0)
      expect_identical(fit$p.value, base$p.value)
    }
  }
})

# Adding a fixed contribution can erase the observed departure from
# the mean or change it from 6 to 8. Both endpoints remain distinct.
# Compute the approximation for the four pairs without that rounding.
test_that("an always-treated singleton cannot change either one-sided p-value", {
  z <- c(rep(0:1, 3), 1:0, 1)
  b <- c(rep(1:4, each = 2), 5)
  h <- atanh(1/2)
  w <- sqrt(2 * (2 * h - 4 * log(cosh(h))))
  u <- h * sqrt(3)
  upper <- stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1/u - 1/w)
  for (unit in c(1, 3)) {
    for (sign in c(-1, 1)) {
      x <- sign * c(rep(c(-unit, unit), 4), 2^54)
      for (side in c("greater", "less")) {
        fit <- fastperm_spa_linear(x, z, b, side)
        small <- (side == "greater") == (sign > 0)
        expected <- if (small) { upper } else { 1 - upper }
        expect_equal(fit$p.value, expected, tolerance = 1e-10)
      }
    }
  }
})
