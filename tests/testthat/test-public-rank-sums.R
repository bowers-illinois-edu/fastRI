# Exercise the calls another package would make without access to
# fastRI's internal functions. The caller computes the p-value.
test_that("the public sampler keeps both ways to tie the observed rank sum", {
  # The first two outcomes tie. Double the midranks so all scores are
  # whole numbers and the ordering of the sums stays the same.
  y <- c(1, 1, 2, 3)
  z <- c(1, 0, 0, 1)
  scores <- 2 * rank(y)
  observed <- sum(scores[z == 1])
  expect_equal(observed, 11)
  # Treating 1 and 4 or 2 and 4 ties the observation. Only 3 and 4
  # exceed it. The reference uses the public assignment generator.
  set.seed(901)
  draw <- fastRI::complete_randomization_batches(4, 2, 10000, batch_size = 1000,
                                                  sampler = "cpp")
  Z <- do.call(cbind, lapply(seq_len(10), function(i) { draw() }))
  after <- .GlobalEnv$.Random.seed
  tied <- Z[4, ] == 1 & Z[3, ] == 0
  above <- Z[4, ] == 1 & Z[3, ] == 1
  expect_true(any(tied & Z[1, ] == 1))
  expect_true(any(tied & Z[2, ] == 1))

  set.seed(901)
  sums <- fastRI::sample_rank_sums(scores, z, nperm = 10000)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(dim(sums), c(10000L, 1L))
  expect_identical(sums[, 1] == observed, tied)
  expect_identical(sums[, 1] > observed, above)
  # All recurrences count. Only the caller adds the observed assignment.
  expect_equal((1 + sum(sums >= observed)) / 10001,
               (1 + sum(Z[4, ])) / 10001, tolerance = 0)
})

test_that("two scores share each draw with unequal treatment fractions", {
  # Treat one of three in a and two of three in b. Within each block
  # the ranks are 1, 2 and 3. Count the treated top ranks as well.
  block <- factor(rep(c("a", "b"), 3))
  z <- c(0, 1, 1, 0, 0, 1)
  r <- rep(1:3, each = 2)
  scores <- cbind(rank = r, top = as.numeric(r == 3))

  # Each row below gives (rank sum, number of top ranks treated).
  # Within each group of three rows we hold the treated rank in a
  # fixed and treat ranks (1,2), (1,3) or (2,3) in b. A sum of 7
  # can go with either one or two top ranks, so matching just the
  # two marginal distributions would miss a change in the joint test.
  possible <- cbind(rank = c(4, 5, 6, 5, 6, 7, 6, 7, 8),
                    top = c(0, 1, 1, 0, 1, 1, 1, 2, 2))
  set.seed(902)
  choices <- matrix(sample.int(3, 20000, replace = TRUE), nrow = 2)
  index <- 3 * (choices[1, ] - 1) + choices[2, ]
  after <- .GlobalEnv$.Random.seed
  expect_setequal(index, 1:9)

  set.seed(902)
  sums <- fastRI::sample_rank_sums(scores, z, nperm = 10000, strata = block)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums, possible[index, ])
  # Only assignment eight gives a rank sum of seven with two top ranks.
  expect_identical(sums[, "rank"] == 7 & sums[, "top"] == 2, index == 8)
})

test_that("carrying digits after sampling restores a tie without losing a difference of one", {
  # Treat two of four. Unit scores are 2^53 - 1, 1, 2^53 and 0.
  # The first pair ties the last only after carrying. The sum for
  # units 2 and 3 is one larger. Never form that sum as a double.
  base <- 2^32
  parts <- cbind(low = c(base - 1, 1, 0, 0), high = c(2^21 - 1, 0, 2^21, 0))
  z <- c(1, 1, 0, 0)
  set.seed(903)
  draw <- fastRI::complete_randomization_batches(4, 2, 1000, sampler = "cpp")
  Z <- draw()
  set.seed(903)
  sums <- fastRI::sample_rank_sums(parts, z, nperm = 1000)
  # The caller carries the low digits before comparing the two parts.
  high <- sums[, "high"] + sums[, "low"] %/% base
  low <- sums[, "low"] %% base
  expect_identical(high == 2^21 & low == 0, Z[1, ] + Z[2, ] != 1)
  expect_identical(high == 2^21 & low == 1, Z[2, ] + Z[3, ] == 2)
  expect_true(any(sums[, "low"] == base))
  expect_true(any(high == 2^21 & low == 1))
})
