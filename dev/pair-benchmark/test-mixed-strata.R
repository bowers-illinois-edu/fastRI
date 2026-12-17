# Proposed isolated comparison. Run from the fastRI root after review.
# The prototype will leave the public functions and their seeded draws alone.
library(testthat)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
source("dev/pair-benchmark/pairs.R")

# pair_batches(z, strata, nperm, batch_size, storage) returns draw(k).
# pair_sums(scores, z, nperm, strata) returns draws by score columns.
# For each assignment draw the pair choices first, in block order. Use
# successive low bits, 0 for the first row and 1 for the second. Discard
# unused bits. Then sample all remaining strata in their usual order.
# Each word uses R_unif_index(1U << 30), as in the R replay minus one.    

test_that("two pairs and two triples give the right joint test with ties", {
  # The pairs are rows (3,8) and (1,6). Treat one of (2,5,9) and two
  # of (4,7,10). Factor order, row order and alphabetical order differ.
  strata <- factor(c("b", "c", "a", "d", "c", "b", "d", "a", "c", "d"),
                   levels = c("d", "a", "c", "b"))
  z <- as.numeric(1:10 %in% c(1, 7, 8, 9, 10))
  scores <- cbind(top = as.numeric(1:10 %in% c(8, 6, 9, 10)),
                  signed = 2 * (1:10) - 11)

  # Enumerate independently. Each assignment has probability 1/36.
  # In src/assignment_batch.cpp, numbered_subset uses ascending masks.
  # For two of three these are 3, 5 and 6, hence (4,7), (4,10), (7,10).
  choices <- expand.grid(a = c(3, 8), b = c(1, 6), one = c(2, 5, 9),
                         omit = c(10, 7, 4))
  possible <- vapply(seq_len(nrow(choices)), function(i) {
    pick <- choices[i, ]
    treated <- c(pick$a, pick$b, pick$one, setdiff(c(4, 7, 10), pick$omit))
    as.numeric(1:10 %in% treated)
  }, numeric(10))
  exact <- crossprod(possible, scores)
  observed <- sum(z * scores[, "top"])
  expect_equal(observed, 3)
  # There are nine ways to treat three top units and two to treat all four.
  expect_equal(sum(exact[, "top"] == observed), 9)
  expect_equal(mean(exact[, "top"] >= observed), 11 / 36)

  # Both assignments with all four top units and three of the nine
  # tied at three also reach the observed signed sum.
  signed <- sum(z * scores[, "signed"])
  expect_equal(signed, 15)
  joint <- exact[, "top"] >= observed & exact[, "signed"] >= signed
  expect_equal(mean(joint), 5 / 36)
  # Here the largest signed sums all have at least three top units.
  # Reverse one inequality so dropping either condition changes the event.
  # The two assignments tied at 15 belong to both events. These joint
  # frequencies test the pairing of scores, not a combined p-value rule.
  opposite <- exact[, "top"] >= observed & exact[, "signed"] <= signed
  expect_equal(sum(joint & opposite), 2)
  expect_equal(mean(opposite), 8 / 36)
  expect_true(any(exact[, "signed"] <= signed & !opposite))

  # Predict *which* assignments occur and how often each repeats. A
  # sampler that uses the same bit for both pairs could get both
  # marginal treatment probabilities right and still omit half the rows.
  B <- 10000L
  set.seed(901)
  index <- replicate(B, {
    pair <- (sample.int(2^30, 1L, replace = TRUE) - 1) %% 4
    triples <- sample.int(3L, 2L, replace = TRUE) - 1L
    # The factor puts d before c, but expand.grid varies c first.
    1 + pair + 4 * triples[2] + 12 * triples[1]
  })
  after <- .GlobalEnv$.Random.seed
  expect_setequal(index, 1:36)
  expected <- possible[, index]
  expect_true(sum(colSums(expected != z) == 0) > 1)

  set.seed(901)
  draw <- pair_batches(z, strata, B, batch_size = B, storage = "double")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(901)
  sums <- pair_sums(scores, z, B, strata)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums, exact[index, ])
  expect_identical(sums[, "top"] >= observed & sums[, "signed"] >= signed,
                   joint[index])
  expect_identical(sums[, "top"] >= observed & sums[, "signed"] <= signed,
                   opposite[index])
  # Use the same plus-one convention on both sets of sampled sums.
  # We do not expect the Monte Carlo result to equal 11/36 exactly.
  hits <- exact[index, "top"] >= observed
  expect_equal((1 + sum(sums[, "top"] >= observed)) / (B + 1),
               (1 + sum(hits)) / (B + 1), tolerance = 0)
})

test_that("each pair has its own bit, including across groups of 30", {
  for (p in c(1L, 29L, 30L, 31L, 60L, 61L)) {
    # All first members precede all second members. The two smallest
    # numeric IDs look the same if converted to text.
    strata <- rep(1e15 + seq_len(p) - 1, 2)
    z <- rep(1:0, each = p)
    set.seed(902)
    expected <- replicate(97, {
      words <- sample.int(2^30, ceiling(p / 30), replace = TRUE) - 1L
      bits <- matrix(as.integer(intToBits(words)), nrow = 32L)
      second <- bits[1:30, , drop = FALSE][seq_len(p)]
      c(1L - second, second)
    })
    after <- .GlobalEnv$.Random.seed
    set.seed(902)
    draw <- pair_batches(z, strata, 97L, batch_size = 48L, storage = "integer")
    a <- draw()
    b <- draw()
    last <- draw()
    expect_identical(dim(a), c(2L * p, 48L))
    expect_identical(dim(b), c(2L * p, 48L))
    expect_identical(dim(last), c(2L * p, 1L))
    actual <- cbind(a, b, last)
    expect_identical(actual, expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_null(draw())
    if (p == 31L) {
      set.seed(902)
      whole <- pair_batches(z, strata, 97L, batch_size = 97L, storage = "integer")
      expect_identical(whole(), actual)
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("pair choices coexist with large strata and fixed treatment", {
  # Split the 31 pairs around the other strata. The two fixed pairs
  # must consume no bits. Include the old cutoff at 56 and both large
  # block algorithms, with treatment fractions above and below one half.
  # A singleton contributes its score on every draw.
  widths <- c(rep(2L, 14), 56L, 2L, 57L, 58L, 2L, 100L, 100L, 1L, rep(2L, 17))
  counts <- c(rep(1L, 14), 12L, 0L, 19L, 29L, 2L, 10L, 90L, 1L, rep(1L, 17))
  # Interleave units by their positions within blocks.
  position <- sequence(widths)
  order_rows <- order(position, decreasing = TRUE)
  strata <- rep(seq_along(widths), widths)[order_rows]
  z <- as.integer(position <= rep(counts, widths))[order_rows]
  rows <- split(seq_along(z), strata)
  paired <- which(widths == 2L & counts == 1L)
  first <- vapply(rows[paired], function(i) { i[1] }, integer(1))
  second <- vapply(rows[paired], function(i) { i[2] }, integer(1))
  rest <- which(!strata %in% paired)
  B <- 41L

  # The nonpair part already has independent tests in test-compiled-batches.R.
  # Replay it one column at a time, interspersing the two pair integers.
  # Check the entire assignment, since correct totals alone can hide a
  # dependence between choices in different strata.
  set.seed(903)
  other <- fastRI::blocked_randomization_batches(
    z[rest], strata[rest], B, batch_size = 1L, sampler = "cpp")
  expected <- matrix(0, length(z), B)
  for (j in seq_len(B)) {
    words <- sample.int(2^30, 2, replace = TRUE) - 1
    bits <- c(floor(words[1] / 2^(0:29)) %% 2, words[2] %% 2)
    expected[first, j] <- 1 - bits
    expected[second, j] <- bits
    expected[rest, j] <- other()
    if (j == 7L) {
      after_seven <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed

  set.seed(903)
  draw <- pair_batches(z, strata, B, batch_size = 20L, storage = "double")
  a <- draw(7L)
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  expect_identical(draw(0), matrix(numeric(), length(z), 0L))
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  b <- draw()
  last <- draw()
  expect_identical(dim(a), c(length(z), 7L))
  expect_identical(dim(b), c(length(z), 20L))
  expect_identical(dim(last), c(length(z), 14L))
  actual <- cbind(a, b, last)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(actual, expected)
  expect_true(all(actual %in% 0:1))
  expect_true(all(rowsum(actual, strata) == counts))
  expect_null(draw())

  # A single draw and a single score should still give a matrix.
  set.seed(903)
  one <- pair_sums(seq_along(z), z, 1L, strata)
  expect_identical(one, crossprod(expected[, 1, drop = FALSE], seq_along(z)))

  # Scores depend on original row positions. A misplaced pair or a
  # dropped fixed treated block changes the result. Split after draw 7.
  id <- seq_along(z)
  scores <- cbind(signed = 2 * id - length(z), squared = id^2,
                  paired = as.numeric(id %in% second))
  set.seed(903)
  first_sums <- pair_sums(scores, z, 7L, strata)
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  sums <- rbind(first_sums, pair_sums(scores, z, B - 7L, strata))
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums, crossprod(expected, scores))
})

test_that("without a varying pair the current C++ draws stay unchanged", {
  strata <- rep(1:4, c(2, 3, 4, 100))
  z <- as.numeric(sequence(c(2, 3, 4, 100)) <= c(0, 2, 1, 90)[strata])
  set.seed(904)
  original <- fastRI::blocked_randomization_batches(
    z, strata, 33L, batch_size = 33L, sampler = "cpp")()
  after <- .GlobalEnv$.Random.seed
  set.seed(904)
  draw <- pair_batches(z, strata, 33L, batch_size = 33L, storage = "double")
  expect_identical(draw(), original)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(904)
  sums <- pair_sums(seq_along(z), z, 33L, strata)
  expect_identical(sums, crossprod(original, seq_along(z)))
  expect_identical(.GlobalEnv$.Random.seed, after)
})
