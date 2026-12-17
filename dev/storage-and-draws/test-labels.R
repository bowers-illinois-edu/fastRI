# Run with the installed fastRI package. Match the 10,000 units, scores
# and mixed strata in dev/smaller-group/range/public. Include a sparse arm.
library(testthat)
library(fastRI)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("direct scoring reproduces both sums from the returned labels on every draw", {
  n <- 10000L
  set.seed(63)
  y <- as.numeric(3L - sample.int(5, n, replace = TRUE))
  # Both columns must refer to the same draw, including when we
  # use them to compute a difference in sample variances.
  scores <- cbind(y, y^2)
  for (m in c(100L, 1000L, 4000L, 4800L, 5000L, 5200L, 6000L, 9000L, 5280L)) {
    mixed <- m == 5280L
    if (mixed) {
      sizes <- rep(c(2, 57, 61, 100, 80, 100, 100), 20)
      treated <- rep(c(1, 26, 33, 45, 64, 55, 40), 20)
      blocks <- factor(rep(seq_along(sizes), sizes))
      z <- as.integer(sequence(sizes) <= rep(treated, sizes))
    } else {
      blocks <- NULL
      z <- as.integer(seq_len(n) <= m)
    }
    expect_equal(sum(z), m)
    # Force the default batch of 100 and a final batch of three.
    for (sampler in c("cpp_auto", "cpp_smaller", "R")) {
      set.seed(901)
      draw <- if (mixed) {
        blocked_randomization_batches(z, blocks, 103, sampler = sampler)
      } else {
        complete_randomization_batches(n, m, 103, sampler = sampler)
      }
      a <- draw()
      b <- draw()
      state <- .GlobalEnv$.Random.seed
      expect_null(draw())
      expect_identical(dim(a), c(n, 100L))
      expect_identical(dim(b), c(n, 3L))
      labels <- cbind(a, b)
      expect_true(all(labels == 0 | labels == 1))
      expect_true(all(colSums(labels) == m))
      if (mixed) {
        expect_true(all(rowsum(labels, blocks) == treated))
      }
      # Check the two variance calculations against var() on raw labels.
      # For integer scores in -2:2 these totals are exact in R. Both
      # denominators are fixed across draws of a given design.
      totals <- crossprod(labels, scores)
      k <- n - m
      from_sums <- (m * totals[, 2] - totals[, 1]^2) / (m * (m - 1)) -
        (k * (sum(y^2) - totals[, 2]) - (sum(y) - totals[, 1])^2) / (k * (k - 1))
      from_labels <- apply(labels, 2, function(v) {
        var(y[v == 1]) - var(y[v == 0])
      })
      expect_equal(from_sums, from_labels, tolerance = 1e-11)
      if (sampler != "R") {
        set.seed(901)
        actual <- sample_rank_sums(scores, z, 103, blocks, sampler)
        expect_equal(unname(actual), unname(totals), tolerance = 0)
        expect_identical(.GlobalEnv$.Random.seed, state)
        set.seed(901)
        single <- sample_rank_sums(y, z, 103, blocks, sampler)
        expect_equal(single[, 1], totals[, 1], tolerance = 0)
        expect_identical(.GlobalEnv$.Random.seed, state)
      }
    }
  }
})
