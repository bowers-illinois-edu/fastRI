# We choose one member of each pair independently by a fair coin flip.
# addNA() gives the last pair its own level. A missing factor code
# would leave us without a block for that person.
na_pairs <- addNA(factor(c("A", "A", NA, NA)))

test_that("both pairs contribute to the exact upper tail", {
  z <- c(1, 0, 0, 1)
  # Treating (1,3), (1,4), (2,3) or (2,4) gives sums 1, 2, 0 or 1.
  score <- c(1, 0, 0, 1)
  expect_equal(exact_linear_tail(score, z, na_pairs), 1 / 4)
})

test_that("the exact tails include ties in all three pairs", {
  blocks <- addNA(factor(c("A", "A", "B", "B", NA, NA)))
  score <- rep(1:0, 3)
  z <- c(1, 0, 1, 0, 0, 1)
  # Each pair contributes zero or one. The eight sums are
  # 0, 1, 1, 1, 2, 2, 2, 3. We observed two. If we omit the last
  # pair, only one of four sums reaches two and none exceeds it.
  expect_equal(exact_linear_tail(score, z, blocks), 4 / 8)
  expect_equal(exact_linear_tail(score, z, blocks, lower.tail = TRUE), 7 / 8)
  expect_equal(exact_linear_tail(score, z, blocks, log.p = TRUE), log(4 / 8))
})

test_that("one explicit NA level alone gives complete randomization", {
  block <- addNA(factor(rep(NA_character_, 4)))
  # Of six possible pairs, only people 3 and 4 attain the maximum sum.
  expect_equal(exact_linear_tail(1:4, c(0, 0, 1, 1), block), 1 / 6)
})

test_that("the second pair contributes to the mean, variance and covariance", {
  z <- c(1, 0, 0, 1)
  score <- c(1, 0, 0, 1)
  second <- c(0, 0, 0, 1)
  # Each pair independently adds zero or one to the first sum.
  # Only the second pair contributes to both sums, so their covariance
  # equals the variance of that pair's contribution, 1/4.
  one <- fastperm_linear_cgf(score, z, na_pairs)
  expect_equal(c(one$supmin, one$mean, one$supmax), c(0, 1, 2))
  expect_equal(one$variance, 1 / 2)
  both <- fastperm_linear_cgf_mv(cbind(score, second), z, na_pairs)
  expect_equal(unname(both$mean), c(1, 1 / 2))
  expect_equal(unname(both$cov), matrix(c(2, 1, 1, 1), 2) / 4)
})

test_that("the linear test counts both pairs at the maximum", {
  # At the maximum fastRI computes the exact probability. Only one
  # of the four assignments treats both people with the higher score.
  z <- c(1, 0, 0, 1)
  fit <- fastperm_spa_linear(c(1, 0, 0, 1), z, na_pairs, "greater")
  expect_equal(fit$p.value, 1 / 4)
})

test_that("relabeling the third pair preserves the two-sided linear approximation", {
  # The observed sum is two, between the mean of 3/2 and the maximum
  # of three. Compare the approximation under two labels for the same
  # pairs because the linear test approximates both tails here.
  blocks <- addNA(factor(c("A", "A", "B", "B", NA, NA)))
  score <- rep(1:0, 3)
  z <- c(1, 0, 1, 0, 0, 1)
  reference <- fastperm_spa_linear(score, z, rep(1:3, each = 2), "two.sided")
  actual <- fastperm_spa_linear(score, z, blocks, "two.sided")
  expect_equal(actual$p.value, reference$p.value)
})

test_that("both quadratic methods use all six pairs", {
  pair <- rep(1:6, 2)
  labels <- addNA(factor(c(1:5, NA)))[pair]
  scores <- matrix(rep(c(1, -1), each = 6), ncol = 1)
  z <- as.numeric(1:12 %in% c(1:5, 12))
  # Five positive scores and one negative give a sum of four.
  # Each pair contributes variance one. Compare approximate p-values
  # only within a method, using the same six pairs with integer labels.
  for (method in c("gaussian", "saddlepoint")) {
    reference <- fastperm_spa_quadratic(scores, z, pair, method = method)
    actual <- fastperm_spa_quadratic(scores, z, labels, method = method)
    expect_equal(actual$statistic, 4^2 / 6)
    expect_equal(actual$p.value, reference$p.value)
  }
})

test_that("blocked draws preserve both pairs and the order of factor levels", {
  # The printed string "NA" and the explicit NA level identify different
  # pairs. The unused level must not change which pair we draw first.
  block <- factor(c("NA", NA, "NA", NA), levels = c(NA, "unused", "NA"),
                  exclude = NULL, ordered = TRUE)
  z <- c(1, 0, 0, 1)
  for (sampler in c("R", "cpp")) {
    set.seed(427)
    expected <- blocked_randomization_batches(z, c(2, 1, 2, 1), 32, sampler = sampler)()
    set.seed(427)
    draws <- blocked_randomization_batches(z, block, 32, sampler = sampler)()
    expect_true(all(colSums(draws[c(1, 3), ]) == 1))
    expect_true(all(colSums(draws[c(2, 4), ]) == 1))
    expect_identical(draws, expected)
  }
})

test_that("every sampled sum includes one treated person in the third pair", {
  blocks <- addNA(factor(c("A", "A", "B", "B", NA, NA)))
  z <- rep(1:0, 3)
  set.seed(427)
  sums <- sample_rank_sums(c(0, 0, 0, 0, 1, 1), z, 32, strata = blocks)
  expect_identical(sums, matrix(1, 32, 1))
})

test_that("we treat one whole school in each district even with NA levels", {
  # The four schools have 1, 2, 3 and 4 pupils. The first four pupils
  # represent the schools in order. Schools 3 and 4 have distinct IDs.
  id <- c(1:4, 2, 3, 4, 3, 4, 4)
  school <- addNA(factor(c("A", "B", "NA", NA)))[id]
  district <- na_pairs[id]
  treated <- c(1, 0, 0, 1)
  z <- treated[id]
  set.seed(427)
  schools <- blocked_randomization_batches(treated, c(1, 1, 2, 2), 32,
                                            sampler = "cpp")()
  set.seed(427)
  pupils <- cluster_randomization_batches(z, school, 32, strata = district,
                                           sampler = "cpp")()
  expect_identical(pupils, schools[id, ])
  expect_true(all(colSums(pupils[1:2, ]) == 1))
  expect_true(all(colSums(pupils[3:4, ]) == 1))

  # The treated enrollment can be 1+3, 1+4, 2+3 or 2+4.
  set.seed(427)
  totals <- sample_rank_sums(rep(1, length(id)), z, 32, strata = district,
                             clusters = school)
  expect_identical(totals[, 1], colSums(schools[id, ]))
})

test_that("a missing factor code remains an error even with an explicit NA level", {
  bad <- na_pairs
  # Rows 3 and 4 have the same treatment. Mistaking the missing code
  # for the explicit level would not cause a treatment conflict.
  is.na(bad)[4] <- TRUE
  z <- c(1, 1, 0, 0)
  expect_error(exact_linear_tail(1:4, z, bad), "missing")
  expect_error(blocked_randomization_batches(z, bad, 1), "missing")
  expect_error(cluster_randomization_batches(z, 1:4, 1, strata = bad), "missing")
  expect_error(cluster_randomization_batches(z, bad, 1), "missing")
  expect_error(sample_rank_sums(1:4, z, 1, clusters = bad), "missing")
})
