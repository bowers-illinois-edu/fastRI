# Run this script in a fresh R session with the private fastRI build first
# on the library path. Only that build changes the C++ partial shuffle.
# The current samplers must remain available to reproduce previous draws.
library(testthat)
library(fastRI)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("each assignment treating 55 of 57 arises in two equally likely orders", {
  # At 57 units the C++ sampler first uses a partial shuffle. Every
  # ordered pair of controls has probability 1 / (57 * 56). Use a fixed
  # stream long enough to see both orders of every pair. We never judge
  # uniformity by how often a pair happens to recur in the stream.
  B <- 60000L
  set.seed(343)
  controls <- replicate(B, sample.int(57L, 2L))
  after <- .GlobalEnv$.Random.seed
  once <- !duplicated(controls, MARGIN = 2)
  expect_equal(sum(once), 57 * 56)

  set.seed(343)
  draw <- complete_randomization_batches(57, 55, B, batch_size = B,
                                         storage = "integer", sampler = "cpp")
  actual <- draw()
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_type(actual, "integer")
  expect_identical(dim(actual), c(57L, B))
  expect_true(all(actual %in% 0:1))
  expect_true(all(colSums(actual) == 55))
  # Check every column against the two control indices R drew, including
  # repeated assignments. Treating 55 directly would use a different stream.
  expect_true(all(actual[cbind(controls[1, ], seq_len(B))] == 0L))
  expect_true(all(actual[cbind(controls[2, ], seq_len(B))] == 0L))

  # Keep one column per ordered choice. Each of choose(57, 2) treatment
  # vectors must now occur twice, once for each order of the controls.
  by_order <- actual[, once, drop = FALSE]
  pairs <- apply(by_order, 2, function(column) {
    paste(which(column == 0L), collapse = ",")
  })
  expect_equal(length(unique(pairs)), choose(57, 2))
  expect_true(all(table(pairs) == 2L))
})

test_that("switching the majority reverses each label with the same seed", {
  # The smallest possible minority has one unit. The largest in an
  # odd stratum differs from the majority by just one unit.
  for (minority in c(1L, 28L)) {
    set.seed(346)
    selected <- replicate(31, {
      as.numeric(1:57 %in% sample.int(57, minority))
    })
    after <- .GlobalEnv$.Random.seed
    set.seed(346)
    few <- complete_randomization_batches(57, minority, 31, sampler = "cpp")
    expect_identical(few(), selected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(346)
    many <- complete_randomization_batches(57, 57 - minority, 31, sampler = "cpp")
    expect_identical(many(), 1 - selected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("interleaved strata use independent choices across batch boundaries", {
  # The four large strata have the unequal allocations in the speed study.
  # Interleave the rows so the sampler has to return each chosen label
  # to its original unit. The final two strata consume no random numbers.
  widths <- c(2L, 57L, 100L, 100L, 123L, 2L, 1L)
  treated <- c(1L, 19L, 10L, 90L, 87L, 0L, 1L)
  position <- sequence(widths)
  block <- rep(seq_along(widths), widths)
  order_rows <- order(position, decreasing = TRUE)
  z <- as.integer(position <= treated[block])[order_rows]
  block <- block[order_rows]
  id <- seq_along(z)
  scores <- cbind(signed = 2 * id - length(z), squared = id^2,
                  fixed = as.numeric(block == 7L))
  B <- 41L

  for (sampler in c("cpp", "cpp_pairs")) {
    # Reconstruct each stratum in its own row order. A shared random
    # choice for the two groups of 100 could preserve both treated counts
    # but change the joint distribution of the scores.
    set.seed(344)
    expected <- matrix(0, length(z), B)
    for (j in seq_len(B)) {
      if (sampler == "cpp_pairs") {
        # The pair uses only the low bit of a fresh 30-bit word.
        member <- 1 + (sample.int(2^30, 1, replace = TRUE) - 1) %% 2
      } else {
        member <- sample.int(2, 1, replace = TRUE)
      }
      expected[block == 1, j] <- as.numeric(1:2 == member)
      expected[block == 2, j] <- as.numeric(1:57 %in% sample.int(57, 19))
      expected[block == 3, j] <- as.numeric(1:100 %in% sample.int(100, 10))
      controls <- sample.int(100, 10)
      expected[block == 4, j] <- as.numeric(!(1:100 %in% controls))
      controls <- sample.int(123, 36)
      expected[block == 5, j] <- as.numeric(!(1:123 %in% controls))
      expected[block == 7, j] <- 1
      if (j == 7L) {
        after_seven <- .GlobalEnv$.Random.seed
      }
    }
    after <- .GlobalEnv$.Random.seed
    expect_true(all(rowsum(expected, block) == treated))
    totals <- crossprod(expected, scores)

    set.seed(344)
    whole <- blocked_randomization_batches(z, block, B, B, sampler = sampler)
    expect_identical(whole(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)

    # Different sets can have the same sums and sums of squares.
    # One indicator per unit recovers every label from the sums alone.
    set.seed(344)
    labels <- sample_rank_sums(diag(length(z)), z, B, block, sampler)
    expect_identical(unname(labels), t(expected))
    expect_identical(.GlobalEnv$.Random.seed, after)

    set.seed(344)
    draw <- blocked_randomization_batches(z, block, B, 20, "integer", sampler)
    first <- draw(7)
    expect_identical(draw(0), matrix(integer(), length(z), 0L))
    expect_identical(.GlobalEnv$.Random.seed, after_seven)
    middle <- draw()
    last <- draw()
    expect_identical(c(ncol(first), ncol(middle), ncol(last)), c(7L, 20L, 14L))
    expect_null(draw())
    storage.mode(expected) <- "integer"
    expect_identical(cbind(first, middle, last), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)

    # Every score must use the same assignment, even across separate calls.
    set.seed(344)
    a <- sample_rank_sums(scores, z, 7, block, sampler)
    expect_identical(.GlobalEnv$.Random.seed, after_seven)
    b <- sample_rank_sums(scores, z, B - 7, block, sampler)
    expect_identical(rbind(a, b), totals)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("drawing ten controls preserves both inclusive tails at a large tie", {
  # Treat 90 of 100. The observed treated set includes unit 1.
  # If treated, its score plus 89 ones gives 2^53 - 1. Otherwise the
  # sum is 90. The total over all units is 2^53 + 9, which R cannot
  # store exactly. Subtracting the controls from that total can lose ties.
  z <- as.numeric(1:100 <= 90)
  score <- c(2^53 - 90, rep(1, 99))
  observed <- 2^53 - 1
  B <- 1000L
  set.seed(345)
  tied <- replicate(B, { !(1L %in% sample.int(100, 10)) })
  after <- .GlobalEnv$.Random.seed
  expect_true(any(tied) && any(!tied))
  expected <- ifelse(tied, observed, 90)
  # The exact upper tail is 90/100. For these particular draws the
  # Monte Carlo p-value includes each tie and the observation once more.
  p <- (1 + sum(tied)) / (B + 1)

  set.seed(345)
  sums <- sample_rank_sums(score, z, B, sampler = "cpp")
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums[, 1], expected)
  expect_identical(sums[, 1] == observed, tied)
  expect_equal((1 + sum(sums[, 1] >= observed)) / (B + 1), p, tolerance = 0)

  # Reversing the score turns the same ties into lower-tail ties.
  set.seed(345)
  both <- sample_rank_sums(cbind(up = score, down = -score), z, B,
                           strata = rep(1, 100), sampler = "cpp_pairs")
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(both, cbind(up = expected, down = -expected))
  expect_equal((1 + sum(both[, "down"] <= -observed)) / (B + 1), p, tolerance = 0)
})
