# Two different numeric labels can print alike. If we merge the pairs,
# a draw can treat both members of one pair and neither of the other.
test_that("numeric block IDs stay distinct even when R prints them alike", {
  z <- c(1, 0, 0, 1)
  pair <- c(2, 1, 2, 1)
  ids <- 1e15 + (pair - 1)
  for (sampler in c("R", "cpp")) {
    set.seed(427)
    expected <- blocked_randomization_batches(z, pair, 100, sampler = sampler)()
    set.seed(427)
    actual <- blocked_randomization_batches(z, ids, 100, sampler = sampler)()
    expect_true(all(colSums(actual[c(1, 3), ]) == 1))
    expect_true(all(colSums(actual[c(2, 4), ]) == 1))
    expect_identical(actual, expected)
    if (sampler == "cpp") {
      cpp_draws <- expected
    }
  }
  # Each subset has a distinct sum of powers of two.
  scores <- cbind(first = as.numeric(pair == 1), code = c(1, 2, 4, 8))
  set.seed(427)
  sums <- sample_rank_sums(scores, z, 100, strata = ids)
  expect_identical(sums, crossprod(cpp_draws, scores))
})
