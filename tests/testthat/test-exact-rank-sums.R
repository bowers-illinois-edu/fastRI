# These tests compare the assignments and their scores without requiring
# a particular order of enumeration. Each row of the result represents one
# possible assignment, including when two assignments give the same sums.
test_that("complete randomization visits every subset once at each treated count", {
  # With one indicator per unit, the sums recover the treatment labels.
  # This catches missing assignments even when all the rank sums tie.
  n <- 7L
  labels <- as.matrix(expand.grid(rep(list(0:1), n)))
  encode <- function(x) {
    sort(drop(x %*% 2^(0:(n - 1))))
  }
  set.seed(39)
  before <- .GlobalEnv$.Random.seed
  for (m in 0:n) {
    expected <- labels[rowSums(labels) == m, , drop = FALSE]
    actual <- exact_rank_sums(diag(n), m)
    expect_equal(dim(actual), dim(expected))
    expect_true(all(actual %in% 0:1))
    expect_equal(encode(actual), encode(expected))
  }
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("the upper tail includes all ties and the observed assignment once", {
  # Treat ranks 1 and 4. Pairs 14 and 23 both sum to 5. Two more pairs
  # exceed 5. No Monte Carlo correction applies when we list all six.
  sums <- exact_rank_sums(1:4, m = 2)
  expect_equal(dim(sums), c(6L, 1L))
  expect_equal(sort(sums[, 1]), c(3, 4, 5, 5, 6, 7))
  expect_equal(mean(sums[, 1] >= 5), 4 / 6)
  expect_equal(mean(sums[, 1] >= 7), 1 / 6)
  expect_equal(exact_rank_sums(rep(3, 4), 2), matrix(6, 6, 1))
})

test_that("one score or one assignment retains the score column", {
  scores <- cbind(Wilcoxon = 1:4)
  for (m in c(0, 1, 4)) {
    sums <- exact_rank_sums(scores, m)
    expect_true(is.matrix(sums) && is.numeric(sums))
    expect_equal(dim(sums), c(choose(4, m), 1))
    expect_identical(colnames(sums), "Wilcoxon")
  }
  # R keeps the column name on a scalar extracted from this matrix.
  expect_equal(exact_rank_sums(scores, 4)[1, 1], c(Wilcoxon = 10))
})

test_that("CMRSS can combine rank sums computed on the same assignment", {
  r <- 1:6
  scores <- cbind(Wilcoxon = r, Stephenson = choose(r - 1, 2))
  sums <- exact_rank_sums(scores, 2)
  expect_identical(colnames(sums), colnames(scores))
  # For treated ranks 1 and 6 the Stephenson sum is 10. Its upper tail
  # contains the five pairs including rank 6. The combined test also
  # includes pair 45 via Wilcoxon. Sorting scores separately loses it.
  shares <- apply(sums, 2, function(x) {
    rank(-x, ties.method = "max") / length(x)
  })
  observed <- sums[, 1] == 7 & sums[, 2] == 10
  expect_equal(sum(observed), 1)
  minima <- pmin(shares[, 1], shares[, 2])
  expect_equal(minima[observed], 5 / 15)
  expect_equal(mean(minima <= minima[observed]), 6 / 15)
  # Compare pairs as well as the final p-value, since an error in one
  # assignment need not change this particular upper tail.
  expected <- t(combn(r, 2, function(pair) {
    colSums(scores[pair, , drop = FALSE])
  }))
  pairs <- function(x) { sort(paste(x[, 1], x[, 2], sep = "/")) }
  expect_identical(pairs(sums), pairs(expected))
})

test_that("separate columns preserve differences of one above 2^53", {
  # A large score is high * 2^32 + low. The caller handles any carry.
  # Scores are 0, 1, 2^53 and 2^53 + 1. Joining the parts before
  # summation would turn the last two scores into the same R number.
  scores <- cbind(low = c(0, 1, 0, 1), high = c(0, 0, 2^21, 2^21))
  sums <- exact_rank_sums(scores, 2)
  at_least <- sums[, "high"] > 2^21 |
    (sums[, "high"] == 2^21 & sums[, "low"] >= 2)
  expect_equal(mean(at_least), 2 / 6)
  # fastRI adds the columns independently, leaving the base to the caller.
  expect_equal(max(exact_rank_sums(c(2^32 - 1, 2, 0), 2)), 2^32 + 1,
               tolerance = 0)
})

test_that("a carry can create a tie across two assignments", {
  base <- 2^32
  scores <- cbind(low = c(base - 1, 1, 0, 0), high = c(0, 0, 1, 0))
  sums <- exact_rank_sums(scores, 2)
  # Pairs 12 and 34 both total 2^32. Before carrying the digits the
  # first has parts (2^32, 0) and the second has parts (0, 1).
  expect_equal(sum(sums[, "low"] == base & sums[, "high"] == 0), 1)
  expect_equal(sum(sums[, "low"] == 0 & sums[, "high"] == 1), 1)
  high <- sums[, "high"] + floor(sums[, "low"] / base)
  expect_equal(mean(high >= 1), 4 / 6)
})

test_that("we do not round scores or truncate an impossible treatment count", {
  for (bad in list(c(1, 1.5), c(1, NA), c(1, Inf), c(1, 2^53), numeric())) {
    expect_error(exact_rank_sums(bad, 1), "scores")
  }
  expect_error(exact_rank_sums(rep(2^52, 3), 2), "scores|sum")
  for (m in c(-1, 2.5, NA, 5)) {
    expect_error(exact_rank_sums(1:4, m), "m")
  }
})

test_that("the output limit accounts for every score on every assignment", {
  scores <- cbind(1:4, 4:1)
  # Six assignments, two sums each. A partial list would change the test.
  expect_error(exact_rank_sums(scores, 2, max_entries = 11), "max_entries")
  expect_equal(dim(exact_rank_sums(scores, 2, max_entries = 12)), c(6, 2))
  expect_error(exact_rank_sums(1:100, 50), "max_entries|too many")
})
