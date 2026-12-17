# Reference for a single large block. See dev/storage-and-draws/range.
# Decode the eight possible triples instead of copying C++ bit operations.
# Keep the original labels fixed while collecting distinct eligible rows.
rule_reference <- function(n, treated, start) {
  if (start == "direct") {
    rows <- sample.int(n, min(treated, n - treated))
    chosen <- seq_len(n) %in% rows
    return(as.integer(if (treated > n / 2) { !chosen } else { chosen }))
  }
  groups <- ceiling(n / 30)
  size <- if (start == "half") { groups } else { 3 * groups }
  words <- sample.int(2^30, size, replace = TRUE) - 1L
  bits <- matrix(as.integer(intToBits(words)), 32L)[1:30, , drop = FALSE]
  if (start == "half") {
    labels <- bits[seq_len(n)]
  } else {
    j <- seq(1, size, by = 3)
    triples <- bits[, j] + 2L * bits[, j + 1] + 4L * bits[, j + 2]
    labels <- as.integer(triples[seq_len(n)] %in% c(3L, 5L, 7L))
    if (treated > n / 2) {
      labels <- 1L - labels
    }
  }
  change <- treated - sum(labels)
  selected <- integer()
  while (length(selected) < abs(change)) {
    i <- sample.int(n, 1, replace = TRUE)
    if (labels[i] == (change < 0) && !(i %in% selected)) {
      selected <- c(selected, i)
    }
  }
  labels[selected] <- 1L - labels[selected]
  labels
}

test_that("cpp_rule uses the smaller group without rounding either cutoff", {
  # Specify the expected methods by hand. 159/500 and 216/500 would
  # both enter the 3/8 interval if we rounded to whole percentages.
  cases <- data.frame(
    n = c(57, 57, 61, 100, 100, 100, 100, 500, 500, 500, 500),
    small = c(18, 19, 24, 31, 32, 43, 44, 159, 160, 215, 216),
    start = c("direct", "three", "three", "direct", "three", "three",
              "half", "direct", "three", "three", "half")
  )
  for (i in seq_len(nrow(cases))) {
    n <- cases$n[i]
    for (m in c(cases$small[i], n - cases$small[i])) {
      set.seed(951)
      expected <- replicate(11, { rule_reference(n, m, cases$start[i]) })
      after <- .GlobalEnv$.Random.seed
      expect_true(all(colSums(expected) == m))
      set.seed(951)
      draw <- complete_randomization_batches(n, m, 11, 6, "integer", "cpp_rule")
      expect_identical(cbind(draw(5), draw()), expected)
      expect_null(draw())
      expect_identical(.GlobalEnv$.Random.seed, after)
      z <- as.integer(seq_len(n) <= m)
      set.seed(951)
      single <- blocked_randomization_batches(z, rep(1, n), 11, sampler = "cpp_rule")
      expect_identical(single(), expected * 1)
      expect_identical(.GlobalEnv$.Random.seed, after)
      set.seed(951)
      sums <- sample_rank_sums(seq_len(n), z, 11, sampler = "cpp_rule")
      expect_identical(sums, crossprod(expected, seq_len(n)))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("each stratum keeps its own count and every score sees the same draw", {
  # Two identical designs still require fresh draws. Interleave the rows
  # so assigning scores in sampling order would give wrong unit identities.
  n <- c(61L, 61L, 2L, 100L, 100L, 100L, 1L, 2L)
  m <- c(24L, 24L, 1L, 60L, 44L, 80L, 1L, 0L)
  rows <- order(sequence(n))
  block <- rep(seq_along(n), n)[rows]
  z <- as.integer(sequence(n)[rows] <= m[block])
  set.seed(952)
  expected <- replicate(13, {
    label <- numeric(length(z))
    second <- (sample.int(2^30, 1, replace = TRUE) - 1L) %% 2L
    label[block == 3] <- c(1L - second, second)
    label[block == 1] <- rule_reference(61, 24, "three")
    label[block == 2] <- rule_reference(61, 24, "three")
    label[block == 4] <- rule_reference(100, 60, "three")
    label[block == 5] <- rule_reference(100, 44, "half")
    label[block == 6] <- rule_reference(100, 80, "direct")
    label[block == 7] <- 1
    label
  })
  after <- .GlobalEnv$.Random.seed
  set.seed(952)
  draw <- blocked_randomization_batches(z, block, 13, 8, sampler = "cpp_rule")
  actual <- cbind(draw(), draw())
  expect_identical(actual, expected)
  expect_equal(unname(rowsum(actual, block)), matrix(m, length(m), 13))
  expect_identical(.GlobalEnv$.Random.seed, after)
  # Indicator scores recover each unit even when ranks tie.
  set.seed(952)
  scores <- diag(length(z))
  first <- sample_rank_sums(scores, z, 5, block, "cpp_rule")
  last <- sample_rank_sums(scores, z, 8, block, "cpp_rule")
  expect_identical(unname(rbind(first, last)), t(expected))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("marking controls preserves ties in both inclusive tails", {
  # The maximum treated sum is exactly representable. The sum over
  # everyone is 2^53 + 37. R rounds it before subtracting controls.
  y <- c(2^53 - 60, rep(1, 98), -1)
  z <- as.integer(1:100 <= 60)
  observed <- 2^53 - 1
  expect_identical(sum(y[z == 1]), observed)
  expect_true(sum(y) - sum(y[z == 0]) != observed)
  set.seed(953)
  tied <- replicate(101, {
    labels <- rule_reference(100, 60, "three")
    labels[1] == 1 && labels[100] == 0
  })
  expect_true(any(tied) && any(!tied))
  set.seed(953)
  sums <- sample_rank_sums(cbind(up = y, down = -y), z, 101, sampler = "cpp_rule")
  expect_identical(sums[, "up"] == observed, tied)
  expect_identical(sums[, "up"] >= observed, tied)
  expect_identical(sums[, "down"] <= -observed, tied)
})

test_that("small strata retain their streams and fixed draws consume no randomness", {
  for (n in c(2, 56)) {
    set.seed(954)
    old <- complete_randomization_batches(n, round(0.4 * n), 11, sampler = "cpp_auto")()
    after <- .GlobalEnv$.Random.seed
    set.seed(954)
    draw <- complete_randomization_batches(n, round(0.4 * n), 11, sampler = "cpp_rule")
    expect_identical(draw(), old)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
  set.seed(955)
  before <- .GlobalEnv$.Random.seed
  z <- rep(0:1, each = 100)
  draw <- blocked_randomization_batches(z, z, 2, sampler = "cpp_rule")
  expect_identical(draw(), matrix(as.numeric(z), 200, 2))
  expect_identical(sample_rank_sums(1:200, z, 0, sampler = "cpp_rule"),
                   matrix(numeric(), 0, 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("the new option leaves every previous large-block sampler unchanged", {
  # The private benchmark forced different starts under existing names.
  # Compare against sample.int so a shared change cannot go unnoticed.
  for (m in c(40, 44, 56, 60)) {
    z <- as.integer(1:100 <= m)
    for (method in c("cpp", "cpp_pairs", "cpp_smaller", "cpp_auto")) {
      set.seed(956)
      expected <- replicate(7, {
        if (method %in% c("cpp", "cpp_pairs")) {
          as.integer(1:100 %in% sample.int(100, m))
        } else {
          rule_reference(100, m, "direct")
        }
      })
      after <- .GlobalEnv$.Random.seed
      set.seed(956)
      draw <- blocked_randomization_batches(z, rep(1, 100), 7, 7, "integer", method)
      expect_identical(draw(), expected)
      expect_identical(.GlobalEnv$.Random.seed, after)
      set.seed(956)
      sums <- sample_rank_sums(1:100, z, 7, rep(1, 100), method)
      expect_identical(sums, crossprod(expected, 1:100))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})
