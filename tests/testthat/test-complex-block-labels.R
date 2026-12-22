# R can convert these two distinct labels to the same text. Specify the
# four assignments by hand so that the reference never groups by label.
# Treat one of units 1 and 2 and one of units 3 and 4, independently.
complex_pairs <- 1e15 + c(0, 0, 1, 1) + 1i
pair_assignments <- cbind(
  c(1, 0, 1, 0), c(1, 0, 0, 1), c(0, 1, 1, 0), c(0, 1, 0, 1)
)

test_that("both inclusive tails respect distinct complex block labels", {
  z <- pair_assignments[, 1]
  # The treated sum is one on all four assignments. If we pool the
  # pairs, the two extra sums are zero and two. Each tail becomes 5/6.
  score <- c(1, 1, 0, 0)
  expect_equal(exact_linear_tail(score, z, complex_pairs), 1)
  expect_equal(exact_linear_tail(score, z, complex_pairs, lower.tail = TRUE), 1)

  # Keeping every unit fixed would also give two tails of one. With
  # these scores the four columns give 0, 1, 2 and 3 with equal probability.
  for (j in 1:4) {
    p <- exact_linear_tail(c(0, 2, 0, 1), pair_assignments[, j],
                           complex_pairs, lower.tail = TRUE)
    expect_equal(p, j / 4)
  }
})

test_that("the null variance and covariance respect the pair restrictions", {
  z <- pair_assignments[, 1]
  fixed <- c(1, 1, 0, 0)
  varying <- c(0, 2, 0, 1)
  # The first sum is constant. The second takes 0, 1, 2 and 3 with
  # equal probability. Its mean is 1.5 and its variance is 5/4.
  one <- fastperm_linear_cgf(fixed, z, complex_pairs)
  both <- fastperm_linear_cgf_mv(cbind(fixed, varying), z, complex_pairs)
  expect_equal(one$variance, 0)
  expect_equal(unname(both$cov), diag(c(0, 5 / 4)))
})

test_that("blocked draws and sampled sums keep the two pairs separate", {
  z <- pair_assignments[, 1]
  for (sampler in c("R", "cpp")) {
    set.seed(427)
    draws <- blocked_randomization_batches(z, complex_pairs, 64, sampler = sampler)()
    expect_true(all(colSums(draws[1:2, ]) == 1), info = sampler)
    expect_true(all(colSums(draws[3:4, ]) == 1), info = sampler)
    # Always picking the same position in both pairs would miss two
    # legal assignments. Check which columns occurred, not their frequencies.
    expect_equal(ncol(unique(draws, MARGIN = 2)), 4, info = sampler)
  }

  set.seed(427)
  sums <- sample_rank_sums(c(1, 1, 0, 0), z, 64, strata = complex_pairs)
  expect_identical(sums, matrix(1, 64, 1))
})

test_that("each district treats one whole school even with complex labels", {
  # The first four pupils represent the four schools in order. The
  # remaining pupils give the schools unequal sizes of 1, 2, 3 and 4.
  school <- c(1:4, 2, 3, 4, 3, 4, 4)
  district <- complex_pairs[school]
  z <- pair_assignments[school, 1]
  set.seed(427)
  pupils <- cluster_randomization_batches(z, school, 64, district)()
  schools <- pupils[1:4, ]
  expect_identical(pupils, schools[school, ])
  expect_true(all(colSums(schools[1:2, ]) == 1))
  expect_true(all(colSums(schools[3:4, ]) == 1))
  # The four possible treated enrollments are 1+3, 1+4, 2+3 and 2+4.
  # Pooling the districts also allows 1+2 and 3+4.
  set.seed(427)
  totals <- sample_rank_sums(rep(1, length(z)), z, 64, strata = district,
                             clusters = school)
  expect_setequal(totals[, 1], c(4, 5, 6))
})

test_that("complex labels retain missing-value checks and existing draw order", {
  z <- pair_assignments[, 1]
  missing_ids <- complex_pairs
  missing_ids[1] <- NA_complex_
  expect_error(blocked_randomization_batches(z, missing_ids, 1), "strata")
  expect_error(exact_linear_tail(1:4, z, missing_ids), "strata")

  # Only the imaginary parts differ. fastRI visits block 1 first
  # even if block 2 occurs first in the data. Preserve those seeded draws.
  pair <- c(2, 2, 1, 1)
  set.seed(427)
  expected <- blocked_randomization_batches(z, pair, 64)()
  set.seed(427)
  actual <- blocked_randomization_batches(z, 1 + pair * 1i, 64)()
  expect_identical(actual, expected)
})
