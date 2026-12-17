# Test the benchmark, not a new package API. Run once per installation.
library(testthat)
library(fastRI)
source("variance.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("the statistic is the signed difference of sample variances", {
  # The treated values 0, 2 have sample variance 2. The other three
  # values 0, 1, 2 have variance 1. Dividing by group sizes is wrong.
  y <- c(0, 2, 0, 1, 2)
  z <- c(1, 1, 0, 0, 0)
  expect_equal(difference(y, z), 1)
  expect_equal(difference(y, 1 - z), -1)
  expect_equal(difference(rep(2, 5), z), 0)
})

test_that("we keep ties and repeats and count the observation only once extra", {
  # Pairs (1,2) and (3,4) with one treated per pair. Only four of the six
  # ways to treat two units respect the pairing.
  # Treated rows 13, 14, 23, 24 give differences 0, 4, -4, 0.
  y <- -1:2
  z <- c(1, 0, 1, 0)
  all <- cbind(z, c(1, 0, 0, 1), c(0, 1, 1, 0), 1 - z)
  expected <- c(0, 4, -4, 0)
  expect_equal(mean(expected >= 0), 3/4)
  expect_equal(exact_signs(y, z, all), sign(expected))
  # Replay a sample with repeats and a one-column last batch. This is
  # the Monte Carlo p-value, distinct from the exhaustive result.
  j <- c(1, 3, 2, 4, 3)
  for (size in c(1, 2, 5)) {
    set.seed(710)
    state <- .Random.seed
    out <- consume(assignment_batches(all[, j], size), y, z, 5, difference)
    expect_identical(.Random.seed, state)
    expect_equal(out$values, expected[j])
    expect_equal(c(out$observed, out$ties, out$hits), c(0, 2, 3))
    expect_equal(out$p, 4/6)
  }
  # Make the largest difference observed. No resampled draw reaches it.
  miss <- consume(assignment_batches(all[, -2], 2), y, all[, 2], 3, difference)
  expect_equal(miss$p, 1/4)
  tied <- consume(assignment_batches(all, 2), rep(1, 4), z, 4, difference)
  expect_equal(c(tied$ties, tied$p), c(4, 1))
})

test_that("the callback sees every column in order including interleaved blocks", {
  # Same total and different treated fractions. The pooled statistic
  # must include both the pair and the three-unit block.
  y <- c(-2, -1, 0, 1, 2)
  z <- c(1, 1, 0, 1, 0)
  a <- cbind(z, c(0, 0, 1, 1, 1), c(1, 0, 0, 1, 1))
  seen <- list()
  statistic <- function(y, w) {
    seen[[length(seen) + 1]] <<- w
    sum(which(w == 1))
  }
  result <- consume(assignment_batches(a, 2), y, z, 3, statistic)
  expect_equal(result$values, c(7, 12, 10))
  expect_equal(result$observed, 7)
  expect_equal(unname(do.call(cbind, seen)), unname(cbind(z, a)))
  labels <- consume(assignment_batches(a, 2), y, z, 3, NULL)
  expect_null(labels$values)
  expect_equal(labels$draws, 3)
  expect_error(consume(assignment_batches(a, 2), y, z, 4, difference))
})

test_that("sampled variances agree with independent arithmetic for unequal arms", {
  # Compare to the average squared pairwise distance divided by two.
  # The statistic is pooled across strata, not an average within them.
  y <- c(-2, -1, 0, 1, 2)
  z <- c(1, 1, 0, 1, 0)
  cols <- combn(5, 3, function(rows) { as.integer(1:5 %in% rows) })
  pair_var <- function(v) {
    mean(combn(v, 2, function(pair) { diff(pair)^2 })) / 2
  }
  expected <- apply(cols, 2, function(w) {
    pair_var(y[w == 1]) - pair_var(y[w == 0])
  })
  ref <- pair_var(y[z == 1]) - pair_var(y[z == 0])
  out <- consume(assignment_batches(cols, 3), y, z, 10, difference)
  expect_equal(out$values, expected)
  expect_equal(out$observed, ref)
  expect_equal(exact_signs(y, z, cols), sign(round(6 * (expected - ref))))
  expect_equal(out$p, (1 + sum(expected >= ref)) / 11)
})

test_that("replay rejects reordered ties even when p and both totals match", {
  y <- -1:2
  z <- c(1, 0, 1, 0)
  a <- cbind(z, c(1, 0, 0, 1), 1 - z)
  out <- consume(assignment_batches(a, 2), y, z, 3, difference)
  expect_equal(verify_replay(assignment_batches(a, 1), y, z, out), 3)
  out$values <- out$values[c(2, 1, 3)]
  expect_error(verify_replay(assignment_batches(a, 1), y, z, out))
})
