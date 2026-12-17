# At 45% through 55% treated, cpp_auto extends the equal-group method
# above 56 units. For the exact five-unit argument see the private
# experiment in dev/smaller-group/near-balance/test-unequal.R.
# Read 30 independent fair labels per integer. Record distinct eligible
# proposals against the original labels, then make all changes at once.
corrected_labels <- function(n, m) {
  words <- sample.int(2^30, ceiling(n / 30), replace = TRUE) - 1L
  bits <- matrix(as.integer(intToBits(words)), nrow = 32L)
  initial <- bits[1:30, , drop = FALSE][seq_len(n)]
  change <- m - sum(initial)
  selected <- integer()
  while (length(selected) < abs(change)) {
    i <- sample.int(n, 1, replace = TRUE)
    if (initial[i] == (change < 0) && !(i %in% selected)) {
      selected <- c(selected, i)
    }
  }
  initial[selected] <- 1L - initial[selected]
  initial
}

test_that("auto selects a uniform fixed-size subset near half on either side", {
  # A target of 26 out of 57 requires rounding the lower cutoff up.
  # Include 60 and 61 units to expose leakage of unused high bits.
  cases <- list(c(57, 26), c(57, 31), c(60, 27), c(60, 33), c(61, 31),
                c(100, 49), c(100, 51), c(10000, 4500), c(10000, 5500))
  for (design in cases) {
    n <- design[1]
    m <- design[2]
    set.seed(841)
    expected <- replicate(9, { corrected_labels(n, m) })
    after <- .GlobalEnv$.Random.seed
    expect_true(all(colSums(expected) == m))

    set.seed(841)
    draw <- complete_randomization_batches(n, m, 9, 4, "integer", "cpp_auto")
    expect_identical(draw(), expected[, 1:4, drop = FALSE])
    expect_identical(draw(), expected[, 5:8, drop = FALSE])
    expect_identical(draw(), expected[, 9, drop = FALSE])
    expect_null(draw())
    expect_identical(.GlobalEnv$.Random.seed, after)

    # The one-stratum call and all score columns must use the same labels.
    z <- as.integer(seq_len(n) <= m)
    scores <- cbind(ranks = seq_len(n), signed = (seq_len(n) %% 5) - 2)
    storage.mode(expected) <- "double"
    set.seed(841)
    single <- blocked_randomization_batches(z, rep(1, n), 9, sampler = "cpp_auto")
    expect_identical(single(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(841)
    sums <- sample_rank_sums(scores, z, 9, sampler = "cpp_auto")
    expect_identical(sums, crossprod(expected, scores))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("auto keeps the existing streams for pairs, small blocks and other allocations", {
  # One unit below and above each cutoff, no fraction rounded to 45%
  # or 55% may enter the new method. Exactly half was already supported.
  for (design in list(c(2, 1), c(56, 27), c(57, 25), c(57, 32), c(60, 30),
                      c(10000, 4499), c(10000, 5501))) {
    n <- design[1]
    m <- design[2]
    set.seed(842)
    expected <- complete_randomization_batches(n, m, 5, sampler = "cpp_smaller")()
    after <- .GlobalEnv$.Random.seed
    set.seed(842)
    actual <- complete_randomization_batches(n, m, 5, sampler = "cpp_auto")()
    expect_identical(actual, expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("existing samplers retain their draws inside the new interval", {
  # Use the old R choices as a reference. Comparing two C++ methods
  # alone would miss an accidental change to both.
  for (m in c(45L, 55L)) {
    for (sampler in c("cpp", "cpp_pairs", "cpp_smaller")) {
      set.seed(843)
      expected <- replicate(7, {
        if (sampler == "cpp_smaller" && m == 55L) {
          as.numeric(!(1:100 %in% sample.int(100, 45)))
        } else {
          as.numeric(1:100 %in% sample.int(100, m))
        }
      })
      after <- .GlobalEnv$.Random.seed
      z <- as.integer(1:100 <= m)
      set.seed(843)
      draw <- blocked_randomization_batches(z, rep(1, 100), 7, sampler = sampler)
      expect_identical(draw(), expected)
      expect_identical(.GlobalEnv$.Random.seed, after)
      set.seed(843)
      sums <- sample_rank_sums(1:100, z, 7, sampler = sampler)
      expect_identical(sums, crossprod(expected, 1:100))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("auto chooses independently within each stratum, including interleaved rows", {
  # Two equal strata require separate corrections. The 80% stratum
  # samples controls. The 40% stratum samples treated units. The pair
  # is drawn first even though it is the third stratum.
  n <- c(100L, 100L, 2L, 100L, 61L, 100L, 1L, 2L)
  m <- c(45L, 45L, 1L, 80L, 31L, 40L, 1L, 0L)
  rows <- order(sequence(n), decreasing = TRUE)
  block <- rep(seq_along(n), n)[rows]
  z <- as.integer(sequence(n)[rows] <= m[block])
  B <- 17L
  set.seed(844)
  before <- .GlobalEnv$.Random.seed
  expected <- matrix(0, length(z), B)
  for (j in seq_len(B)) {
    second <- (sample.int(2^30, 1, replace = TRUE) - 1L) %% 2L
    expected[block == 3, j] <- c(1L - second, second)
    expected[block == 1, j] <- corrected_labels(100, 45)
    expected[block == 2, j] <- corrected_labels(100, 45)
    expected[block == 4, j] <- !(1:100 %in% sample.int(100, 20))
    expected[block == 5, j] <- corrected_labels(61, 31)
    expected[block == 6, j] <- 1:100 %in% sample.int(100, 40)
    expected[block == 7, j] <- 1
    if (j == 8) {
      early <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed
  expect_true(any(expected[block == 1, ] != expected[block == 2, ]))
  expect_equal(unname(rowsum(expected, block)), matrix(m, length(n), B))

  set.seed(844)
  draw <- blocked_randomization_batches(z, block, B, 9, sampler = "cpp_auto")
  expect_identical(draw(0), matrix(numeric(), length(z), 0))
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_identical(draw(8), expected[, 1:8])
  expect_identical(.GlobalEnv$.Random.seed, early)
  expect_identical(draw(), expected[, 9:17])
  expect_null(draw())
  expect_identical(.GlobalEnv$.Random.seed, after)

  # A separate score for every unit reveals even a swap between units
  # with identical outcomes. Split the requests at the same point.
  scores <- diag(length(z))
  set.seed(844)
  first <- sample_rank_sums(scores, z, 8, block, "cpp_auto")
  expect_identical(unname(first), t(expected[, 1:8]))
  expect_identical(.GlobalEnv$.Random.seed, early)
  last <- sample_rank_sums(scores, z, 9, block, "cpp_auto")
  expect_identical(unname(last), t(expected[, 9:17]))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("both inclusive tails preserve ties for large scores near half", {
  # With the first unit treated and the last untreated we tie the
  # observed maximum. The grand total is odd and exceeds 2^53.
  # Subtracting the control sum from a rounded total could lose ties.
  for (m in c(45L, 55L)) {
    y <- c(2^53 - m, rep(1, 98), 0)
    z <- as.integer(1:100 <= m)
    observed <- 2^53 - 1
    set.seed(845)
    ends <- replicate(250, { corrected_labels(100, m)[c(1, 100)] })
    expect_setequal(ends[1, ] + 2L * ends[2, ], 0:3)
    tied <- ends[1, ] == 1L & ends[2, ] == 0L
    p <- (1 + sum(tied)) / 251

    set.seed(845)
    sums <- sample_rank_sums(cbind(up = y, down = -y), z, 250, sampler = "cpp_auto")
    expected <- ifelse(ends[1, ] == 1L, observed, m) - ends[2, ]
    expect_identical(sums, cbind(up = expected, down = -expected))
    expect_identical(sums[, "up"] == observed, tied)
    expect_identical(sums[, "up"] >= observed - 1, ends[1, ] == 1L)
    expect_identical(sums[, "up"] <= observed - 1, !tied)
    expect_identical((1 + sum(sums[, "up"] >= observed)) / 251, p)
    expect_identical((1 + sum(sums[, "down"] <= -observed)) / 251, p)
  }
})

test_that("a long call preserves the stream across an interrupt check", {
  # At 10,000 units C++ saves and restores R's random state after 100
  # assignments. Compare with the uninterrupted sequence of R draws.
  set.seed(847)
  expected <- replicate(101, { sum(which(corrected_labels(10000, 4900) == 1L)) })
  after <- .GlobalEnv$.Random.seed
  set.seed(847)
  z <- as.integer(1:10000 <= 4900)
  sums <- sample_rank_sums(1:10000, z, 101, sampler = "cpp_auto")
  expect_equal(sums[, 1], expected, tolerance = 0)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("fixed blocks and empty requests use no random numbers", {
  set.seed(846)
  before <- .GlobalEnv$.Random.seed
  z <- rep(0:1, each = 100)
  draw <- blocked_randomization_batches(z, z, 2, sampler = "cpp_auto")
  expect_identical(draw(), matrix(z, 200, 2) * 1)
  expect_identical(sample_rank_sums(1:200, z, 0, sampler = "cpp_auto"),
                   matrix(numeric(), 0, 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
})
