# Additional check after timing. Independent of the timer and its
# tolerance. Recreate an observed tie using the public sampler.
library(fastRI)
library(testthat)
source("designs.R")
source("variance.R")
stopifnot(normalizePath(find.package("fastRI")) == normalizePath("../baseline/fastRI"))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("the paired study at seed 902 counts draw 4142 as a tie", {
  a <- study("pairs")
  set.seed(902)
  draw <- blocked_randomization_batches(a$z, a$block, 10000, 100, "integer", "cpp_rule")
  for (i in 1:42) {
    batch <- draw()
  }
  w <- batch[, 42]
  moments <- function(z) {
    treated <- a$y[z == 1]
    control <- a$y[z == 0]
    c(sum(treated), sum(treated^2), sum(control), sum(control^2))
  }
  expect_equal(moments(w), moments(a$z))
  expect_equal(classify(difference(a$y, w), difference(a$y, a$z)), 0)
  # How often an unadjusted comparison misses a tie can differ across
  # R versions and machines. Report the two p-values without requiring
  # the rounding discrepancy itself to persist.
  set.seed(902)
  result <- run_task(a, "cpp_rule", 10000, 100, "test")
  raw <- (1 + sum(result$values >= result$observed)) / 10001
  delta <- result$values[4142] - result$observed
  print(list(moments = moments(w), delta = delta, raw = raw, checked = result$p))
  expect_equal(result$p, 8114 / 10001)
})
