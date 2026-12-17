# Standalone tests for switching during one exact calculation.
library(testthat)
library(fastRI)
source("occupancy.R")

test_that("count entries in ONE live array, including the boundary", {
  # After scores 3, 2, 1 there are three unresolved choices, {3},
  # {2,1} and {3,1}. They occupy three cells despite two equal sums.
  # Maximum 6, observed 1. Four rows and six columns give 24 cells.
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  bytes <- 2 * 24 * .Machine$sizeof.longdouble
  for (ppm in c(125000, 125001)) {
    for (budget in c(0, bytes - 1, bytes, 2^24)) {
      f <- occupancy(y, z, ppm = ppm, budget = budget, limit = 3)
      move <- budget >= bytes && ppm == 125000
      expect_equal(f$p, 9/20, tolerance = 1e-13)
      expect_equal(f$peak, 3)
      expect_equal(f$moves, as.integer(move))
      expect_equal(f$transferred, if (move) { 3 } else { 0 })
      expect_equal(f$bytes, if (move) { bytes } else { 0 })
      if (budget >= bytes) {
        expect_equal(f$cells, 24)
        expect_equal(f$trigger, if (ppm == 125000) { 3 } else { 4 })
      }
      expect_error(occupancy(y, z, ppm = ppm, budget = budget, limit = 2),
                   "max_states")
    }
  }
  # At 8% we transfer the two choices after score 3.
  # This is before the peak and before the max_states failure.
  early <- occupancy(y, z, ppm = 80000)
  expect_equal(c(early$transferred, early$layer), c(2, 1))
  expect_error(occupancy(y, z, ppm = 80000, limit = 2), "max_states")
  # The same scores need 4*13 cells for the full layout.
  full <- occupancy(y, z, ppm = 80000, narrow = FALSE)
  expect_equal(c(full$cells, full$trigger, full$moves), c(52, 5, 0))
  expect_identical(full$p, early$p)
})

test_that("we move a completed layer once and keep ties across paired blocks", {
  b <- rep(1:16, each = 2)
  y <- rep(c(1, 0), 16)
  z <- rep(c(1, 0, 0, 1), 8)
  # At the first score in pair three we go from three to six entries.
  # A quarter of 2*9 cells requires five. All six must move.
  for (lower in c(TRUE, FALSE)) {
    fit <- occupancy(y, z, b, lower, ppm = 250000)
    expect_equal(c(fit$trigger, fit$transferred, fit$moves), c(5, 6, 1))
    expect_equal(fit$p, (1 + dbinom(8, 16, .5)) / 2, tolerance = 1e-12)
  }
})

test_that("both layouts preserve all inclusive tails for unequal blocks", {
  b <- c(1, 3, 1, 3, 1, 3, 3, 2, 2, 4, 4)
  y <- c(-10, 3, -5, 13, 1, 13, 23, 7, 7, -9, 21)
  # One of three and two of four. A tied pair contributes seven
  # between varying blocks. The last two units are always treated.
  G <- do.call(cbind, lapply(which(b == 1), function(i) {
    combn(which(b == 3), 2, function(j) {
      as.integer(seq_along(b) %in% c(i, j, 8, 10, 11))
    })
  }))
  sums <- as.vector(crossprod(y, G))
  for (narrow in c(TRUE, FALSE)) {
    for (lower in c(FALSE, TRUE)) {
      for (i in seq_along(sums)) {
        p <- if (lower) { mean(sums <= sums[i]) } else { mean(sums >= sums[i]) }
        fit <- occupancy(y, G[, i], b, lower, ppm = 1, narrow = narrow)
        expect_equal(fit$p, p, tolerance = 1e-12)
        expect_identical(fit$p, occupancy(y, G[, i], b, lower, budget = 0)$p)
        if (p < 1) { expect_equal(fit$moves, 1) }
      }
    }
  }
})

test_that("we round the fraction up safely, even for large tables", {
  # Use the common spacing first. For ranks 38:75 and 77:102 the
  # distance is 1702. Even a product with 100,000 ppm exceeds INT_MAX.
  z <- as.integer(1:128 %in% c(38:75, 77:102))
  y <- 32 * (1:128) + 1
  for (ppm in c(100000, 200000)) {
    fit <- occupancy(y, z, ppm = ppm, budget = 2^24)
    expect_equal(fit$cells, 65 * 1703)
    expect_equal(fit$trigger, ceiling(65 * 1703 * ppm / 1e6))
    expect_equal(fit$moves, as.integer(ppm == 100000))
    expect_lt(abs(fit$p / pwilcox(1702, 64, 64) - 1), 1e-10)
  }
  # Long distances can round to the same number. The map must
  # retain the original totals when the array cannot fit.
  y <- c(-2^52 - 2, -2^52 - 1, -2^52, 2^52)
  fit <- occupancy(y, c(0, 0, 1, 0), ppm = 1)
  expect_equal(c(fit$p, fit$moves, fit$bytes), c(1/2, 0, 0))
})
