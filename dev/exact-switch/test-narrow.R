# Bounds for an isolated, smaller pair of probability arrays.
library(fastRI)
library(testthat)
source("methods.R")

test_that("one below the maximum needs just two columns per treated count", {
  # A partial sum more than one below the best for the same count
  # cannot reach the observed sum even with the best remaining choices.
  n <- 128L
  y <- 32 * seq_len(n) + 1
  for (gap in c(0, 1, 16, 32, 128, 256)) {
    ranks <- if (gap <= 64) { c(65 - gap, 66:128) } else { (65:128) - gap / 64 }
    z <- as.integer(seq_len(n) %in% ranks)
    bytes <- 2 * 65 * (gap + 1) * .Machine$sizeof.longdouble
    for (budget in c(bytes - 1, bytes)) {
      fit <- narrow_tail(y, z, budget = budget)
      expect_equal(fit$bytes, if (budget == bytes) { bytes } else { 0 })
      expect_lt(abs(fit$p / pwilcox(gap, 64, 64) - 1), 1e-10)
    }
  }
})

test_that("large offsets and wide gaps do not merge distinct scores", {
  # Even when ordinary arrays cannot fit, the gap is just one.
  y <- 2^48 + 1:8
  z <- as.integer(1:8 %in% c(4, 6:8))
  for (lower in c(FALSE, TRUE)) {
    score <- if (lower) { -y } else { y }
    fit <- narrow_tail(score, z, lower = lower)
    expect_equal(fit$p, 2 / choose(8, 4), tolerance = 1e-13)
    expect_equal(fit$bytes, 2 * 5 * 2 * .Machine$sizeof.longdouble)
  }
  # 2^53 + 1 rounds to 2^53 in R. Keep the original map and compare
  # the attainable sums themselves when the gap cannot fit.
  y <- c(-2^52 - 2, -2^52 - 1, -2^52, 2^52)
  fit <- narrow_tail(y, c(0, 1, 0, 0))
  expect_equal(fit$p, 3/4)
  expect_equal(fit$bytes, 0)
  fit <- narrow_tail(y, c(0, 0, 1, 0))
  expect_equal(fit$p, 1/2)
  expect_equal(fit$bytes, 0)
  # The entire row spans more than INT_MAX. Only its last two
  # entries can matter. Clamp before converting to a column index.
  fit <- narrow_tail(c(2^40, 4, 3, 2, 1), c(1, 0, 1, 0, 0))
  expect_equal(fit$p, 2/10)
  expect_equal(fit$bytes, 2 * 3 * 2 * .Machine$sizeof.longdouble)
})

test_that("a new block resets the count but keeps the past maximum", {
  # Enumerate all 36 choices with unequal fractions treated, ties,
  # negative scores and two fixed strata. Compare both tails at every sum.
  b <- c(1, 2, 3, 1, 2, 2, 1, 3, 2, 4, 4, 5)
  y <- c(-5, 2, 4, -2, 2, -1, -2, 7, 3, -21, 3, 8)
  sets <- expand.grid(a = which(b == 1), pair = 1:6, c = which(b == 3))
  pairs <- combn(which(b == 2), 2)
  G <- vapply(seq_len(nrow(sets)), function(i) {
    as.integer(seq_along(b) %in% c(sets$a[i], pairs[, sets$pair[i]], sets$c[i], 10, 11))
  }, integer(length(b)))
  sums <- as.vector(crossprod(y, G))
  for (i in seq_along(sums)) {
    for (lower in c(FALSE, TRUE)) {
      p <- if (lower) { mean(sums <= sums[i]) } else { mean(sums >= sums[i]) }
      fit <- narrow_tail(y, G[, i], b, lower)
      expect_equal(fit$p, p, tolerance = 1e-12)
      expect_identical(fit$p, switch_tail(y, G[, i], b, lower, budget = 0)$p)
      if (p < 1) { expect_gt(fit$bytes, 0) }
    }
  }
})

test_that("one partial sum at two treated counts still takes two entries", {
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  expect_error(narrow_tail(y, z, limit = 2), "max_states")
  fit <- narrow_tail(y, z, limit = 3)
  expect_equal(c(fit$peak, fit$p), c(3, 9/20))
})

test_that("a constant pair between varying pairs contributes only to the bounds", {
  y <- c(1, 0, 7, 7, 1, 0)
  z <- c(1, 0, 1, 0, 0, 1)
  b <- rep(1:3, each = 2)
  # The middle pair contributes seven regardless of treatment.
  # Of the four equally likely outer choices, two tie at eight.
  for (lower in c(TRUE, FALSE)) {
    fit <- narrow_tail(y, z, b, lower)
    expect_equal(fit$p, 3/4)
    expect_equal(fit$bytes, 2 * 2 * 2 * .Machine$sizeof.longdouble)
  }
})

test_that("one column keeps every tie even at a large common offset", {
  y <- 2^51 + c(5, 5, 4, 7, 7, 7, 6)
  z <- c(1, 0, 0, 1, 0, 0, 0)
  b <- rep(1:2, c(3, 4))
  fit <- narrow_tail(y, z, b)
  expect_equal(fit$p, (2/3) * (3/4), tolerance = 1e-13)
  expect_equal(fit$bytes, 2 * 2 * .Machine$sizeof.longdouble)
})

test_that("school totals reproduce the tails of pupil sums in a blocked trial", {
  # One school of three in the first district and two of four in the
  # second. Give schools unequal sizes and tie some of their totals.
  id <- c(1:7, 1, 3, 4, 5, 5, 6, 7, 7, 7)
  pupil <- c(3, 4, -1, 1, 3, 0, 3, 1, 3, 0, 2, -2, 3, 1, 3, -6)
  b <- c(1, 1, 1, 2, 2, 2, 2)
  school <- as.vector(rowsum(matrix(pupil), id))
  G <- do.call(cbind, lapply(1:3, function(i) {
    combn(4:7, 2, function(j) { as.integer(1:7 %in% c(i, j)) })
  }))
  pupil_sums <- as.vector(crossprod(pupil, G[id, ]))
  for (i in seq_along(pupil_sums)) {
    for (lower in c(FALSE, TRUE)) {
      expected <- if (lower) {
        mean(pupil_sums <= pupil_sums[i])
      } else {
        mean(pupil_sums >= pupil_sums[i])
      }
      fit <- narrow_tail(school, G[, i], b, lower)
      expect_equal(fit$p, expected, tolerance = 1e-12)
    }
  }
})
