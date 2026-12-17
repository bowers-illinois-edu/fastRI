# Run in a temporary directory with the standalone probe and fastRI.
library(testthat)
library(fastRI)
source("methods.R")

test_that("we switch once, retaining counts as well as sums", {
  # At the third score the unresolved choices are {3}, {2,1}, {3,1}.
  # The first two sum to 3 but need different numbers of later units.
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  target <- mean(combn(y, 3, sum) >= sum(y[z == 1]))
  expect_equal(target, 9/20)
  bytes <- 2 * 4 * 13 * .Machine$sizeof.longdouble
  for (threshold in c(2, 3, 4)) {
    for (budget in c(0, bytes - 1, bytes)) {
      fit <- switch_tail(y, z, at = threshold, budget = budget, limit = 3)
      moved <- threshold <= 3 && budget == bytes
      expect_equal(fit$p, target, tolerance = 1e-13)
      expect_equal(fit$peak, 3)
      expect_equal(fit$moves, as.integer(moved))
      expect_equal(fit$bytes, if (moved) { bytes } else { 0 })
      if (moved) { expect_equal(fit$transferred, threshold) }
      # With a threshold of two this fails AFTER we switch. With a
      # threshold of three or more we run out of room in the map.
      expect_error(switch_tail(y, z, at = threshold, budget = budget, limit = 2),
                   "max_states")
    }
  }
})

test_that("changing storage preserves both inclusive tails across strata", {
  # Interleave two varying strata with different steps, ties and
  # treatment fractions. The last two strata are fixed.
  b <- c(1, 2, 1, 2, 1, 2, 2, 3, 3, 4, 4)
  y <- c(-11, 3, -5, 13, 1, 13, 23, -19, 28, 4, 7)
  G <- do.call(cbind, lapply(which(b == 1), function(i) {
    combn(which(b == 2), 2, function(j) {
      as.integer(seq_along(y) %in% c(i, j, 8, 9))
    })
  }))
  sums <- as.vector(crossprod(y, G))
  for (lower in c(FALSE, TRUE)) {
    moved <- 0
    for (j in seq_len(ncol(G))) {
      p <- if (lower) { mean(sums <= sums[j]) } else { mean(sums >= sums[j]) }
      fit <- switch_tail(y, G[, j], b, lower, at = 2)
      expect_equal(fit$p, p, tolerance = 1e-12)
      expect_identical(fit$p, switch_tail(y, G[, j], b, lower, budget = 0)$p)
      moved <- moved + fit$moves
    }
    expect_gt(moved, 0)
  }
})

test_that("a switch across matched pairs preserves all tied completions", {
  # At the end of each pair the next one starts with zero used.
  # There are choose(16, 8) assignments tied at the center.
  b <- rep(1:16, each = 2)
  y <- rep(c(1, 0), 16)
  z <- rep(c(1, 0, 0, 1), 8)
  p <- (1 + dbinom(8, 16, 0.5)) / 2
  for (lower in c(TRUE, FALSE)) {
    fit <- switch_tail(y, z, b, lower, at = 5)
    expect_equal(fit$moves, 1)
    expect_equal(fit$p, p, tolerance = 1e-13)
    # The three possible sums after two pairs each give two choices
    # for the first pupil in pair three. Transfer the whole layer.
    expect_equal(fit$transferred, 6)
  }
})

test_that("the two tails that motivated this change use different storage", {
  # One rank below the maximum, exactly two assignments qualify.
  # Use relative errors so zero cannot pass for this tiny probability.
  y <- 32 * (1:64) + 1
  capacity <- 2 * 33 * 1521 * .Machine$sizeof.longdouble
  for (rare in c(TRUE, FALSE)) {
    ranks <- if (rare) { c(32, 34:64) } else { 21:52 }
    z <- as.integer(1:64 %in% ranks)
    p <- if (rare) { 2 / choose(64, 32) } else {
      pwilcox(sum(ranks) - sum(1:32) - 1, 32, 32, lower.tail = FALSE)
    }
    for (budget in c(capacity - 1, capacity)) {
      fit <- switch_tail(y, z, at = 64, budget = budget)
      expect_lt(abs(fit$p / p - 1), 1e-11)
      expect_equal(fit$moves, as.integer(!rare && budget == capacity))
      expect_equal(fit$bytes, fit$moves * capacity)
      if (rare) { expect_equal(fit$peak, 1) }
    }
  }
})

test_that("fixed assignments and spans beyond a signed integer stay safe", {
  fit <- switch_tail(1:4, c(1, 0, 1, 0), c(1, 2, 1, 2), at = 2)
  expect_equal(c(fit$p, fit$moves, fit$bytes), c(1, 0, 0))
  gap <- 2^32 + c(1, 2, 4)
  y <- as.vector(rbind(gap, 0))
  z <- c(0, 1, 1, 0, 0, 1)
  b <- rep(1:3, each = 2)
  sums <- rowSums(expand.grid(a = c(0, gap[1]), b = c(0, gap[2]), c = c(0, gap[3])))
  fit <- switch_tail(y, z, b, at = 2, budget = .Machine$integer.max)
  expect_gte(fit$peak, 2)
  expect_equal(fit$p, mean(sums >= gap[2]))
  expect_equal(c(fit$moves, fit$bytes), c(0, 0))
})

test_that("each method preserves intermediate Wilcoxon tails", {
  y <- 32 * (1:128) + 1
  for (loss in c(16, 32, 128, 256)) {
    ranks <- if (loss <= 64) { c(65 - loss, 66:128) } else { 65:128 - loss / 64 }
    z <- as.integer(1:128 %in% ranks)
    # By symmetry the upper tail at maximum - loss equals the
    # inclusive lower tail at loss. Avoid subtracting from one.
    target <- pwilcox(loss, 64, 64)
    map <- switch_tail(y, z, budget = 0)
    array <- switch_tail(y, z, at = 0, budget = 2^24)
    delayed <- switch_tail(y, z, at = 64, budget = 2^24)
    expect_gt(array$bytes, 0)
    expect_equal(array$moves, 0)
    expect_equal(map$bytes, 0)
    expect_equal(delayed$moves, as.integer(loss >= 32))
    for (fit in list(map, array, delayed)) {
      expect_lt(abs(fit$p / target - 1), 1e-10)
    }
  }
})
