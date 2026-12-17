# A candidate for strata with 40% or 60% treated. Only the reference
# distribution is under test here. We have not implemented a new sampler.
# See dev/smaller-group/near-balance/test-unequal.R for the fair start.
library(testthat)

test_that("starting at three eighths and correcting gives uniform final sets", {
  # Three independent fair bits give eight equally probable outcomes.
  # Mark a unit if the first bit is one and either other bit is one.
  # At 60% treated the mark denotes a control.
  bits <- expand.grid(a = 0:1, b = 0:1, c = 0:1)
  marked <- with(bits, a == 1 & (b == 1 | c == 1))
  expect_equal(sum(marked), 3)

  # Compute the frequency of every initial labeling from all 8^5
  # equally likely choices. Initial labelings now have unequal weights.
  inputs <- as.matrix(expand.grid(rep(list(1:8), 5)))
  powers <- 2^(0:4)
  start <- matrix(marked[inputs], ncol = 5)
  weights <- tabulate(1 + drop(start %*% powers), nbins = 32)
  starts <- as.matrix(expand.grid(rep(list(0:1), 5)))
  expect_equal(weights, 3^rowSums(starts) * 5^(5 - rowSums(starts)))

  # Under independent uniform proposals with replacement, all 120
  # orders of first visits are equally likely. No unit can switch twice.
  orders <- as.matrix(expand.grid(rep(list(1:5), 5)))
  orders <- orders[apply(orders, 1, function(x) { !anyDuplicated(x) }), ]
  expect_equal(nrow(orders), factorial(5))
  for (m in 2:3) {
    counts <- numeric(32)
    for (i in seq_len(nrow(starts))) {
      z <- if (m == 2) { starts[i, ] } else { 1 - starts[i, ] }
      change <- m - sum(z)
      for (j in seq_len(nrow(orders))) {
        visit <- orders[j, ]
        eligible <- visit[z[visit] == (change < 0)]
        switched <- head(eligible, abs(change))
        final <- z
        final[switched] <- 1 - final[switched]
        index <- 1 + sum(powers * final)
        counts[index] <- counts[index] + weights[i]
      }
    }
    # Every subset of the required size has the same probability.
    # All other subsets have probability zero.
    total <- 8^5 * factorial(5)
    valid <- rowSums(starts) == m
    expect_equal(sum(counts), total)
    expect_true(all(counts[!valid] == 0))
    expect_true(all(counts[valid] == total / choose(5, m)))

    # On scores 1:5, two treated pairs tie at 6. Their complements
    # tie at 9. Both inclusive tails contain six of the ten subsets.
    sums <- drop(starts %*% 1:5)
    observed <- if (m == 2) { 6 } else { 9 }
    expect_equal(sum(counts[sums == observed]) / total, 2/10)
    expect_equal(sum(counts[sums >= observed]) / total, 6/10)
    expect_equal(sum(counts[sums <= observed]) / total, 6/10)
  }
})
