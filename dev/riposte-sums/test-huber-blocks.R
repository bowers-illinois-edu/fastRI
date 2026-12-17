# Use the frozen riposte inputs described in README.md. The reference
# multiplies each exact score by the treatment indicator for that unit.
library(testthat)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")
source("dev/riposte-sums/huber-blocks.R")

test_that("different block contributions can cancel exactly or almost exactly", {
  # For (1-p, 0, 1, p) the median is 1/2 and the MAD before scaling
  # is p/2. The middle scores are +/- 1/(1.4826*p). The outer scores
  # are clipped to +/- 1.345. Reversing the signs of the middle scores
  # in the first two blocks changes the total by less than 1e-18.
  # The last two blocks have identical scales, so swapping their
  # contributions leaves an exact tie.
  p <- 1e10
  scales <- c(p, p + 2, 1009, 1009)
  y <- unlist(lapply(scales, function(k) { c(1 - k, 0, 1, k) }))
  block <- rep(1:4, each = 4)
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  z <- as.numeric(seq_along(y) %in% c(3, 6, 12, 15))
  set.seed(103)
  draw <- blocked_randomization_batches(z, block, 10000, sampler = "cpp")
  G <- cbind(z, draw(), deparse.level = 0)
  stopifnot(ncol(G) == 10001)
  # Compare every possible assignment once when calculating the
  # randomization distribution. Keep repeated draws for the sum check.
  code <- drop(crossprod(2^(0:15), G))
  keep <- !duplicated(code)
  expect_equal(sum(keep), 4^4)
  ref <- exact_sums(scores$huber, G)
  set.seed(103)
  x <- huber_by_block(scores$huber, z, block, 10000, batch_size = 237)
  expect_true(inherits(x, "bigq"))
  expect_length(x, ncol(G))
  expect_true(all(x == ref))
  index <- function(units) { match(sum(2^(units - 1)), code) }
  near <- index(c(2, 7, 12, 15))
  tied <- index(c(3, 6, 11, 16))
  gap <- gmp::as.bigq(40000, 14826) / gmp::as.bigq(p) / gmp::as.bigq(p + 2)
  expect_true(x[1] - x[near] == gap)
  expect_true(x[1] == x[tied])
  for (alt in c("greater", "less", "two.sided")) {
    for (rule in c("midp", "randomization")) {
      expected <- exact_pvalues(ref[keep], alt, rule)
      actual <- exact_shares(list(huber = x[keep]), alt, rule)
      expect_identical(actual[, 1], expected)
    }
  }
})

test_that("the Huber sum belongs to the same draw as the other five scores", {
  # Interleave unequal blocks. Block a has zero median absolute
  # deviation. Block c is fixed. Block d has constant outcomes.
  block <- factor(c("b", "a", "c", "b", "a", "b", "a", "c", "a", "b", "a", "d", "d"),
                  levels = c("d", "c", "a", "b"))
  z <- c(1, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 1, 0)
  y <- c(-9, 0, 1, -2, 0, 1, 0, 2, 2, 7, 33, 9, 9)
  scores <- exact_scores_all(exact_decimals(y / 10, 1), block)
  set.seed(702)
  draw <- blocked_randomization_batches(z, block, 113, sampler = "cpp")
  G <- cbind(z, draw(), deparse.level = 0)
  after <- .GlobalEnv$.Random.seed
  ref <- lapply(scores, exact_sums, G = G)
  expected <- vapply(ref, exact_pvalues, numeric(ncol(G)))
  combine <- function(p) {
    minima <- apply(p, 1, min)
    rank(minima, ties.method = "max") / length(minima)
  }
  for (batch in c(1, 17, 113)) {
    set.seed(702)
    x <- huber_by_block(scores$huber, z, block, 113, batch_size = batch)
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_length(x, ncol(G))
    expect_true(all(x == ref$huber))
    set.seed(702)
    other <- direct_exact_sums(scores[1:5], z, block, 113)
    expect_identical(.GlobalEnv$.Random.seed, after)
    # Opposite signed totals have the same two-sided p-value.
    for (name in names(other)) {
      expect_length(other[[name]], ncol(G))
      expect_true(all(other[[name]] == ref[[name]]), info = name)
    }
    actual <- exact_shares(c(other, list(huber = x)), "two.sided", "midp")
    expect_identical(actual, expected)
    expect_identical(combine(actual), combine(expected))
  }
})

test_that("one block's denominator does not enlarge every other block's scores", {
  # Each of these blocks needs just one integer per unit on its own.
  # Together the denominators require more than one column per unit.
  # Count stored score entries separately from peak process memory.
  k <- seq(1001, 1201, by = 2)
  y <- unlist(lapply(k, function(p) { c(1 - p, 0, 1, p) }))
  block <- rep(seq_along(k), each = 4)
  z <- rep(c(1, 1, 0, 0), length(k))
  h <- exact_scores_all(gmp::as.bigq(y), block)$huber
  global <- prepare_parts(list(huber = h), z)
  local <- prepare_huber_blocks(h, z, block)
  expect_gt(length(global$parts), length(z))
  expect_equal(length(local$parts), length(z))
  set.seed(116)
  G <- cbind(z, blocked_randomization_batches(z, block, 31, sampler = "cpp")(),
             deparse.level = 0)
  set.seed(116)
  x <- huber_by_block(h, z, block, 31, batch_size = 7)
  expect_length(x, ncol(G))
  expect_true(all(x == exact_sums(h, G)))
})

test_that("parts of a long numerator stay with the right block", {
  # One large balanced block and one unbalanced block require different
  # sampling algorithms. A block of four lies between them. Only its
  # scores fit in one column. Its labels must stay distinct from the
  # next block's labels even when R prints them alike.
  block <- rep(1e15 + 0:2, c(60, 4, 60))
  z <- c(rep(1:0, 30), 1, 0, 0, 0, rep(1:0, c(40, 20)))
  four <- function(p) { rep(c(1 - p, 0, 1, p), each = 15) }
  y <- c(four(2^52 - 1), 1:4, four(2^52 - 3))
  label <- rep(1:3, c(60, 4, 60))
  h <- exact_scores_all(gmp::as.bigq(y), label)$huber
  groups <- split(seq_along(block), label)
  widths <- vapply(groups, function(i) {
    ncol(prepare_parts(list(huber = h[i]), z[i])$parts)
  }, integer(1))
  expect_identical(unname(widths), c(2L, 1L, 2L))
  local <- prepare_huber_blocks(h, z, block)
  expect_equal(unname(local$widths), unname(widths))
  expect_equal(length(local$parts), 60 * 2 + 4 + 60 * 2)
  # Use small integer labels for the reference so both methods
  # cannot agree by merging the same large numeric labels.
  set.seed(886)
  G <- cbind(z, blocked_randomization_batches(z, label, 71, sampler = "cpp")(),
             deparse.level = 0)
  set.seed(886)
  x <- huber_by_block(h, z, block, 71, batch_size = 13)
  expect_length(x, ncol(G))
  expect_true(all(x == exact_sums(h, G)))
})
