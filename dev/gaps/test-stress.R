# Follow-up after the primary comparison. Reuse the frozen rules
# on a new trial so the combined rule has cases on both sides of
# its fitted cutoffs. Never pool these results with the primary cases.
library(testthat)
library(fastRI)
source("predict.R")
source("stress.R")
test_that("vary the gaps without changing the blocked randomization", {
  sets <- stress_cases()
  expect_length(sets, 12)
  b <- rep(1:8, rep(c(2, 4, 5, 6), 2))
  k <- rep(c(1, 3, 1, 2), 2)
  for (step in c(4, 16, 64, 256, 1024, 2048)) {
    for (target in c("near", "cutoff")) {
      d <- sets[[paste(step, target, sep = "_")]]
      expect_identical(d$b, b)
      expect_equal(as.vector(rowsum(matrix(d$z), b)), k)
      expect_true(all(d$z %in% 0:1))
      j <- sequence(rep(c(2, 4, 5, 6), 2))
      expect_equal(d$y, (j - 3) * step + (j == 1))
      sums <- 0
      for (i in 1:8) {
        sums <- as.vector(outer(sums, combn(d$y[b == i], k[i], sum), "+"))
      }
      expect_length(sums, 600^2)
      value <- sum(d$z * d$y)
      p <- mean(sums >= value)
      expect_gt(p, 0)
      expect_equal(d$p, p)
      if (target == "near") {
        expect_equal(max(sums) - value, step - 1)
      } else {
        expect_lte(p, .05)
        expect_gt(mean(sums >= max(sums[sums < value])), .05)
      }
      f <- predict_tail(d$y, d$z, b, rule = c(256, 524288, 4), budget = 2^24)
      expect_equal(f$gap, step)
      expect_lt(abs(f$p / p - 1), 1e-10)
    }
  }
})

test_that("the 16 MiB comparison can separate the two rules", {
  sets <- stress_cases()
  for (threshold in c(524288, 1048576)) {
    decisions <- vapply(sets, function(d) {
      f <- predict_tail(d$y, d$z, d$b, rule = c(256, threshold, 4), budget = 2^24)
      expect_lte(f$full, 2^24)
      f$method
    }, character(1))
    # The thresholds use different bytes per entry on each machine.
    if (threshold == 65536 * .Machine$sizeof.longdouble) {
      expect_setequal(names(decisions)[decisions == "map"], c("1024_cutoff", "2048_cutoff"))
    }
  }
})

test_that("at fixed bytes the two rules can still disagree", {
  # One treated member of each pair. Each half has ten pairs.
  # The same total difference of 16,383 in both halves makes
  # the small array exactly as large as the frozen byte cutoff.
  ds <- equal_bytes()
  expect_setequal(names(ds), c("equal_similar", "equal_jump"))
  for (id in names(ds)) {
    d <- ds[[id]]
    expect_equal(d$b, rep(1:20, each = 2))
    steps <- if (id == "equal_jump") { c(2^(0:8), 15872) } else {
      c(1637, rep(1638, 8), 1642)
    }
    expect_equal(abs(d$y[seq(1, 39, 2)] - d$y[seq(2, 40, 2)]), rep(steps, 2))
    expect_equal(as.vector(rowsum(matrix(d$z), d$b)), rep(1, 20))
    sums <- 0
    for (j in 1:20) { sums <- as.vector(outer(sums, d$y[d$b == j], "+")) }
    observed <- sum(d$y * d$z)
    expect_equal(observed, 16383)
    expect_equal(d$p, mean(sums >= observed))
    size <- predict_tail(d$y, d$z, d$b, rule = c(0, Inf, 4))
    both <- predict_tail(d$y, d$z, d$b, rule = c(256, 65536 * .Machine$sizeof.longdouble, 4))
    expect_equal(c(both$full, both$small), 4 * c(32767, 16384) * .Machine$sizeof.longdouble)
    expect_identical(size$method, "full")
    expect_identical(both$method, if (id == "equal_jump") { "full" } else { "map" })
    expect_identical(size$p, both$p)
    expect_equal(both$p, d$p, tolerance = 1e-12)
  }
})
