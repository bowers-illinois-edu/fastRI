# A correct p-value can hide compensating errors in the number of ties
# and the number strictly beyond the observation. Check both separately.
expect_perm_counts <- function(result, observed, strict, ties, total) {
  expect_true(is.list(result))
  expect_true(all(c("statistic", "p.value", "more.extreme", "ties", "total",
                    "method", "alternative", "center", "nperm", "sampler",
                    "batch_size") %in% names(result)))
  expect_equal(result$statistic, observed)
  expect_equal(result$more.extreme, strict)
  expect_equal(result$ties, ties)
  expect_equal(result$total, total)
  expect_equal(result$p.value, (strict + ties) / total)
}

# This is the researcher's function. Neither argument comes from
# the environment in which the researcher defined the function.
perm_variance_diff <- function(y, z) {
  stats::var(y[z == 1]) - stats::var(y[z == 0])
}
