library(fastRI)
library(testthat)
source("methods.R")
source("blocked.R")

test_that("we condition on treated counts in each block at the cutoff and maximum", {
  # Repeated twice. Each group of four blocks has 2*3*10*15=900
  # possible assignments. We can afford all 900^2 sums as a reference.
  n <- rep(c(2, 3, 5, 6), 2)
  k <- rep(c(1, 2, 2, 4), 2)
  b <- rep(seq_along(n), n)
  for (kind in c("ranks", "tied", "spread")) {
    for (target in c("cutoff", "maximum")) {
      d <- trial_design(kind, target)
      if (target == "cutoff") { original <- d$y }
      expect_identical(d$y, original)
      expect_identical(d$b, b)
      expect_equal(as.vector(rowsum(matrix(d$z), b)), k)
      expect_true(all(d$z %in% 0:1))
      expect_true(any(d$y < 0) && any(d$y > 0))
      if (kind == "tied") {
        expect_true(any(vapply(split(d$y, b), function(x) {
          anyDuplicated(x) && diff(range(x)) > 0
        }, logical(1))))
      }
      if (kind == "spread") {
        # The large gaps cannot all be divided out.
        expect_equal(compress_scores(d$y, d$z, b)$spacing, 1)
        expect_gt(diff(range(d$y[b == 4])), 1000)
      }
      sums <- 0
      for (i in seq_along(n)) {
        possible <- combn(d$y[b == i], k[i], sum)
        sums <- as.vector(outer(sums, possible, "+"))
      }
      observed <- sum(d$y[d$z == 1])
      expect_length(sums, 900^2)
      p <- mean(sums >= observed)
      expect_equal(d$p, p, tolerance = 1e-13)
      if (target == "maximum") {
        expect_equal(observed, max(sums))
      } else {
        # Choose the largest attainable inclusive p-value <= .05.
        expect_lte(p, 0.05)
        expect_gt(mean(sums >= max(sums[sums < observed])), 0.05)
      }
      reduced <- compress_scores(d$y, d$z, b)$scores
      span <- 0
      high <- 0
      for (i in seq_along(n)) {
        x <- sort(reduced[b == i])
        high <- high + sum(tail(x, k[i]))
        if (diff(range(x)) > 0) {
          span <- span + sum(pmax(0, tail(x, k[i]))) - sum(pmin(0, head(x, k[i])))
        }
      }
      gap <- high - sum(reduced * d$z)
      columns <- c(map = 0, arrays = span + 1, narrow = gap + 1)
      for (name in c("map", "arrays", "narrow")) {
        fit <- run_blocked(d, name)
        expect_lt(abs(fit$p / p - 1), 1e-11)
        expect_equal(fit$bytes, 2 * (max(k) + 1) * columns[[name]] * .Machine$sizeof.longdouble)
        expect_lte(fit$bytes, 2^24)
        if (name == "narrow" && target == "maximum") {
          expect_equal(fit$bytes, 2 * (max(k) + 1) * .Machine$sizeof.longdouble)
        }
      }
    }
  }
})
