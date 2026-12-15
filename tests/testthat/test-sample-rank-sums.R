# Compare the sums with known assignments before comparing p-values.
# Two columns can have the right marginal distributions even if we
# accidentally draw a different assignment for each score.
test_that("Wilcoxon and Stephenson sums stay paired on every draw", {
  # Treat two of six. The C++ sampler numbers the pairs by increasing
  # binary pattern: 12 13 23 14 24 34 15 25 35 45 16 26 36 46 56.
  # For example, 34 and 16 both sum to 7 but give 4 and 10 for s = 3.
  pairs <- cbind(
    Wilcoxon = c(3, 4, 5, 5, 6, 7, 6, 7, 8, 9, 7, 8, 9, 10, 11),
    Stephenson = c(0, 1, 1, 3, 3, 4, 6, 6, 7, 9, 10, 10, 11, 13, 16)
  )
  set.seed(615)
  which_pair <- sample.int(15, 1000, replace = TRUE)
  expected <- pairs[which_pair, ]
  after <- .GlobalEnv$.Random.seed
  expect_setequal(which_pair, 1:15)

  # We treated ranks 1 and 6. Include this pair whenever it recurs
  # without inserting an extra row for the observed assignment.
  z <- c(1, 0, 0, 0, 0, 1)
  scores <- cbind(Wilcoxon = 1:6, Stephenson = choose(0:5, 2))
  set.seed(615)
  actual <- sample_rank_sums(scores, z, 1000)
  expect_identical(actual, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_equal(sum(actual[, 1] == 7 & actual[, 2] == 10), sum(which_pair == 11))
})

test_that("interleaved blocks give the same signed sums as the C++ assignments", {
  # With 11, 62 and 57 units the sampler uses three different methods.
  # The last two blocks contribute a fixed score and zero respectively.
  # Permute the rows so that scoring in block order would use wrong units.
  block <- rep(1:5, c(11, 62, 57, 2, 1))
  z <- c(rep(1:0, c(2, 9)), rep(1:0, 31), rep(1:0, c(55, 2)), 1, 1, 0)
  order_rows <- order(sequence(table(block)), block)
  block <- block[order_rows]
  z <- z[order_rows]
  ranks <- seq_along(z)
  scores <- cbind(signed = ranks - 67L, squared = (ranks - 67L)^2,
                  fixed = as.numeric(block == 4), control = as.numeric(block == 5))
  set.seed(193)
  draw <- blocked_randomization_batches(z, block, 41, 20, sampler = "cpp")
  assignments <- cbind(draw(), draw(), draw())
  expected <- crossprod(assignments, scores)
  after <- .GlobalEnv$.Random.seed
  set.seed(193)
  actual <- sample_rank_sums(scores, z, 41, strata = block)
  expect_identical(actual, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_true(all(actual[, "fixed"] == 2 & actual[, "control"] == 0))
})

test_that("large balanced studies preserve all draws across calls", {
  # The default assignment batch at this size has ten columns.
  # The caller may split the same simulation after any draw.
  z <- rep(1:0, each = 50000)
  scores <- cbind(rank = 1:100000, top = as.integer(1:100000 > 99000))
  set.seed(303)
  draw <- complete_randomization_batches(100000, 50000, 11, sampler = "cpp")
  expected <- rbind(crossprod(draw(), scores), crossprod(draw(), scores))
  after <- .GlobalEnv$.Random.seed
  set.seed(303)
  actual <- rbind(sample_rank_sums(scores, z, 3), sample_rank_sums(scores, z, 8))
  expect_identical(actual, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("large scores stay in separate columns until the caller carries digits", {
  # The scores of units 3 and 4 differ by one above 2^53. Adding
  # their parts as a single double would erase that difference.
  base <- 2^32
  scores <- cbind(low = c(base - 1, 1, 0, 1), high = c(0, 0, 2^21, 2^21))
  set.seed(302)
  sums <- sample_rank_sums(scores, c(1, 1, 0, 0), 1000)
  # Pairs 12, 13, 23, 14, 24, 34. Pair 14 requires a carry.
  possible <- cbind(low = c(base, base - 1, 1, base, 2, 1),
                    high = c(0, rep(2^21, 4), 2^22))
  set.seed(302)
  expect_identical(sums, possible[sample.int(6, 1000, replace = TRUE), ])
})

test_that("fixed treatment and zero draws leave the next random number alone", {
  set.seed(406)
  before <- .GlobalEnv$.Random.seed
  expect_identical(sample_rank_sums(1:3, c(1, 0, 1), 0), matrix(numeric(), 0, 1))
  expect_identical(sample_rank_sums(1:3, c(1, 1, 1), 2), matrix(6, 2, 1))
  expect_identical(sample_rank_sums(1:3, c(0, 0, 0), 1), matrix(0, 1, 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("unsafe sums or a mismatched design fail before sampling", {
  z <- c(1, 0, 1, 0)
  set.seed(731)
  before <- .GlobalEnv$.Random.seed
  # One unsafe column would compromise the entire combined test.
  for (value in c(0.1, NA_real_, Inf, 2^53)) {
    expect_error(sample_rank_sums(cbind(1:4, c(1, 2, 3, value)), z, 9), "whole|score")
  }
  expect_error(sample_rank_sums(c(2^52, 2^52, 1, 0), z, 9), "2\\^53")
  # Apply the same absolute sum limit as exact_rank_sums() even if
  # positive and negative scores could cancel in the final sum.
  expect_error(sample_rank_sums(c(2^52, -2^52, 1, 0), z, 9), "2\\^53")
  expect_error(sample_rank_sums(1:3, z, 9), "score|row|unit")
  expect_error(sample_rank_sums(1:4, c(1, 2, 0, 0), 9), "treatment")
  expect_error(sample_rank_sums(1:4, z, 9, strata = c(1, 1, NA, 2)), "strata")
  expect_error(sample_rank_sums(1:4, z, 1.5), "nperm")
  expect_identical(.GlobalEnv$.Random.seed, before)

  # One below the limit we can still distinguish consecutive integers.
  scores <- c(2^52 - 1, -2^52, 1, 0)
  set.seed(435)
  expected <- crossprod(complete_randomization_batches(4, 2, 100, sampler = "cpp")(),
                        scores)
  set.seed(435)
  expect_identical(sample_rank_sums(scores, z, 100), expected)
})

test_that("direct sums also require uniform integer draws", {
  # A caller can change the method for sampling integers independently
  # of the random number generator. Reject the old rounding method.
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()[3]
  on.exit({
    suppressWarnings(RNGkind(sample.kind = kind))
    if (is.null(old)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  before <- .GlobalEnv$.Random.seed
  expect_error(sample_rank_sums(1:6, c(1, 1, 0, 0, 0, 0), 5), "Rejection")
  expect_identical(.GlobalEnv$.Random.seed, before)
})
