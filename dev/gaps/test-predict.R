library(testthat)
library(fastRI)
source("predict.R")
unit <- 2 * .Machine$sizeof.longdouble

test_that("we use only positive gaps within varying blocks after reduction", {
  # One of three and two of four. The second block has a tie.
  # The other blocks have constant treatment or a constant score.
  b <- c(1, 2, 1, 2, 1, 2, 2, 3, 3, 4, 4)
  y <- c(-11, 3, -5, 13, 1, 13, 23, 50, -50, 17, 17)
  z <- c(0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0)
  # Divide by two after shifting. The varying scores are
  # (-6,-3,0), (0,5,5,10). Lower median of 3,3,5,5 is 3.
  # Full range -6 through 15. Best 15 minus observed 2 gives 13.
  for (offset in c(0, 2^30)) {
    f <- predict_tail(y + offset * (b == 3), z, b, rule = c(3, 1, 2))
    expect_equal(f$gap, 3)
    expect_equal(f$full, unit * 3 * 22)
    expect_equal(f$small, unit * 3 * 14)
    expect_identical(f$method, "map")
  }
  # Without the common reduction, offsets between blocks still
  # cannot enter the gaps. We also omit the tie and fixed blocks.
  y[1] <- -10
  expect_equal(predict_tail(y + b * 2^36, z, b, rule = c(3, 1, 2))$gap, 6)
})

test_that("budget and prediction cutoffs include equality", {
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  small <- 4 * 6 * unit
  full <- 4 * 13 * unit
  # Use a map when both the gap and the smaller byte count reach
  # their cutoffs. Otherwise choose full if it fits and its byte
  # count is at most ratio times the smaller one. Fall back to small.
  check <- function(gap, bytes, ratio, budget, method) {
    f <- predict_tail(y, z, rule = c(gap, bytes, ratio), budget = budget)
    expect_identical(f$method, method)
    expect_equal(f$bytes, switch(method, map = 0, small = small, full = full))
    expect_equal(f$p, 9/20, tolerance = 1e-13)
  }
  check(1, small, 3, full, "map")
  check(1, small + 1, 3, full, "full")
  check(2, small, 2, full, "small")
  check(2, small, 3, full - 1, "small")
  check(2, small, 3, small, "small")
  check(2, small, 3, small - 1, "map")
  for (name in c("full", "small")) {
    need <- if (name == "full") { full } else { small }
    expect_identical(predict_tail(y, z, rule = name, budget = need)$method, name)
    expect_identical(predict_tail(y, z, rule = name, budget = need - 1)$method, "map")
  }
  # For scores 1:4 at sum 4 the full array needs 8 columns,
  # the smaller one needs 4. At exactly twice the size use full.
  f <- predict_tail(1:4, c(1, 0, 1, 0), rule = c(2, 0, 2))
  expect_identical(f$method, "full")
  for (method in c("full", "map", "small")) {
    expect_error(predict_tail(y, z, rule = method, limit = 2), "max_states")
  }
})

test_that("large distances cannot change either inclusive tail", {
  y <- c(-2^52 - 2, -2^52 - 1, -2^52, 2^52)
  for (lower in c(FALSE, TRUE)) {
    score <- if (lower) { -y } else { y }
    for (i in 1:4) {
      f <- predict_tail(score, as.integer(1:4 == i), lower = lower,
                        rule = c(4, 1024, 2))
      expect_equal(f$p, (5 - i)/4)
      if (i %in% 2:3) { expect_identical(f$method, "map") }
    }
  }
  constant <- predict_tail(c(1, 1, 7, 7), rep(1:0, 2), rep(1:2, each = 2))
  expect_equal(c(constant$p, constant$bytes), c(1, 0))
  expect_identical(constant$method, "none")
})

test_that("all methods keep ties at a block boundary", {
  b <- rep(1:3, c(3, 2, 4))
  y <- c(-3, 0, 2, 7, 7, 0, 0, 6, 9)
  sums <- as.vector(outer(y[1:3], combn(y[6:9], 2, sum), "+")) + 7
  for (i in 1:3) {
    for (pair in combn(6:9, 2, simplify = FALSE)) {
      z <- as.integer(1:9 %in% c(i, 4, pair))
      for (lower in c(TRUE, FALSE)) {
        observed <- sum(y * z)
        p <- if (lower) { mean(sums <= observed) } else { mean(sums >= observed) }
        for (rule in list("map", "full", "small", c(4, 0, 3))) {
          f <- predict_tail(y, z, b, lower, rule)
          expect_equal(f$p, p, tolerance = 1e-12)
        }
      }
    }
  }
})
