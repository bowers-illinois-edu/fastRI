# Standalone helper only. No change to fastRI's byte or state limit.
library(testthat)
library(fastRI)
source("spacing.R")
tail_prob <- fastRI:::.exact_linear_tail

test_that("one spacing preserves the order of all sums across strata", {
  # A 6-point step in one block and 10 points in the other have
  # common spacing 2. Dividing by 6 and 10 separately changes ties.
  block <- c(1, 2, 1, 2, 1, 2, 2, 3, 3, 4, 4)
  y <- c(-11, 3, -5, 13, 1, 13, 23, -19, 28, 4, 7)
  G <- do.call(cbind, lapply(which(block == 1), function(i) {
    combn(which(block == 2), 2, function(j) {
      as.integer(seq_along(y) %in% c(i, j, 8, 9))
    })
  }))
  sums <- as.vector(crossprod(y, G))
  for (j in seq_len(ncol(G))) {
    z <- G[, j]
    fit <- compress_scores(y, z, block)
    expect_equal(fit$spacing, 2)
    expect_true(all(fit$scores[8:11] == 0))
    reduced <- as.vector(crossprod(fit$scores, G))
    expect_equal(2 * (reduced - reduced[j]), sums - sums[j], tolerance = 0)
    for (lower in c(TRUE, FALSE)) {
      expected <- if (lower) { mean(sums <= sums[j]) } else { mean(sums >= sums[j]) }
      p <- compressed_tail(y, z, block, lower.tail = lower)$p.value
      expect_equal(p, expected, tolerance = 1e-12)
    }
  }
})

test_that("large signed differences do not round before finding the spacing", {
  # 2^53 + 1 is divisible by three. R rounds that difference to 2^53.
  y <- c(-2^52, 2^52 + 1, 2^52 + 4)
  z <- c(0, 1, 0)
  expect_equal(compress_scores(y, z)$spacing, 3)
  for (lower in c(FALSE, TRUE)) {
    expect_equal(compressed_tail(y, z, lower.tail = lower)$p.value, 2/3,
                 tolerance = 1e-12)
  }
  # A large offset chosen from an outlier could make the new scores
  # too large even though the original scores meet fastRI's contract.
  sparse <- c(2^52, 2, 4, 6, 8, 10)
  treated <- c(0, 1, 1, 0, 1, 1)
  reduced <- compress_scores(sparse, treated)
  expect_equal(reduced$spacing, 2)
  expect_true(all(abs(reduced$scores) <= abs(sparse)))
  expect_equal(compressed_tail(sparse, treated)$p.value,
               mean(combn(sparse, 4, sum) >= sum(sparse[treated == 1])), tolerance = 1e-12)
})

test_that("a smaller table fits without changing the p-value or state limit", {
  z <- as.integer(1:64 %in% 21:52)
  reference <- pwilcox(sum(21:52) - sum(1:32) - 1, 32, 32, lower.tail = FALSE)
  for (step in c(1, 8, 32, 2^32 + 1)) {
    y <- step * (1:64) + 1
    original <- tail_prob(y, z, diagnostics = TRUE)
    fit <- compressed_tail(y, z)
    expect_identical(fit$storage, "array")
    expect_equal(fit$p.value, reference, tolerance = 1e-11)
    expect_equal(original$p.value, reference, tolerance = 1e-11)
    if (step >= 32) {
      expect_identical(original$storage, "map")
      bytes <- tail_prob(0:63, z, diagnostics = TRUE)$array_bytes
      expect_gt(bytes, 0)
      expect_equal(fit$array_bytes, bytes)
      fits <- compressed_tail(y, z, max_array_bytes = bytes)
      short <- compressed_tail(y, z, max_array_bytes = bytes - 1)
      expect_identical(fits$storage, "array")
      expect_identical(short$storage, "map")
      expect_equal(short$p.value, reference, tolerance = 1e-11)
    }
    forced <- compressed_tail(y, z, max_array_bytes = 0)
    expect_identical(forced$storage, "map")
    expect_equal(forced$p.value, reference, tolerance = 1e-11)
    expect_error(compressed_tail(y, z, max_states = 1), "max_states")
  }
})

test_that("constant designs, coprime steps and invalid inputs", {
  z <- c(1, 0, 1, 0)
  expect_equal(compressed_tail(rep(7, 4), z)$p.value, 1)
  expect_equal(compressed_tail(1:4, z, c(1, 2, 1, 2))$p.value, 1)
  expect_identical(compress_scores(c(1, 3, 4, 8), z)$scores, c(1, 3, 4, 8))
  expect_error(compressed_tail(c(1, 2.5, 3, 4), z), "whole")
  expect_error(compressed_tail(c(2^52, 2^52, 0, 2), z), "2\\^53")
  expect_error(compressed_tail(c(2^52, 2^52, 1, 2), z), "2\\^53")
})
