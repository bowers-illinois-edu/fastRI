# At the two cutoffs, compare with fresh R samples. A score of one
# for even units gives frequent ties at the observed number treated.
test_that("the partial shuffle keeps the seeded draws and ties at both cutoffs", {
  for (design in list(c(2047, 40), c(2048, 40), c(2048, 41),
                      c(2500, 50), c(2500, 51), c(4096, 81), c(4096, 82))) {
    n <- design[1]
    k <- design[2]
    unit <- seq_len(n)
    z <- unit <= k
    scores <- cbind(even = as.numeric(unit %% 2 == 0), unit = unit)
    observed <- sum(scores[z, "even"])
    set.seed(951)
    reference <- t(replicate(101, {
      colSums(scores[sample.int(n, k), , drop = FALSE])
    }))
    after <- .GlobalEnv$.Random.seed
    expect_true(any(reference[, "even"] == observed))
    expect_true(any(reference[, "even"] > observed))
    expect_true(any(reference[, "even"] < observed))

    set.seed(951)
    sums <- sample_rank_sums(scores, z, 101, sampler = "cpp_smaller")
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_identical(sums, reference)
    expect_identical(sums[, "even"] >= observed, reference[, "even"] >= observed)
  }
})

test_that("rank sums identify the complete treated set after each restoration", {
  # Give each group of 32 units a separate column. Within a column
  # powers of two distinguish every subset without a square score matrix.
  n <- 2048L
  unit <- seq_len(n) - 1L
  scores <- matrix(0, n, n / 32)
  scores[cbind(unit + 1L, unit %/% 32L + 1L)] <- 2^(unit %% 32L)
  set.seed(952)
  expected <- t(replicate(23, {
    colSums(scores[sample.int(n, 40), , drop = FALSE])
  }))
  after <- .GlobalEnv$.Random.seed
  set.seed(952)
  actual <- sample_rank_sums(scores, unit < 40, 23, sampler = "cpp_smaller")
  expect_identical(actual, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("mixed strata preserve assignments across list sizes and split calls", {
  # Put an ordinary shuffle between two that reuse the list. Try
  # each list as the wider one. Include controls sampled instead of
  # treated units, a pair, a fixed stratum and interleaved unit rows.
  for (middle in c(2500L, 5000L)) {
    widths <- c(2L, 4096L, middle, 2500L, 2100L, 3L)
    counts <- c(1L, 81L, middle %/% 50L + 1L, 50L, 2099L, 0L)
    block <- rep(seq_along(widths), widths)
    z <- sequence(widths) <= counts[block]
    index <- order(sequence(widths))
    block <- block[index]
    z <- z[index]
    unit <- seq_along(z)
    scores <- cbind(rank = 2 * rank(unit %% 11), signed = unit - 5000, block = block)

    set.seed(953)
    draw <- blocked_randomization_batches(z, block, 31, 20, "integer", "cpp_smaller")
    labels <- cbind(draw(11), draw())
    after <- .GlobalEnv$.Random.seed
    expect_true(all(labels %in% 0:1))
    expect_true(all(rowsum(labels, block) == counts))
    expected <- crossprod(labels, scores)
    sums <- function(size) {
      sample_rank_sums(scores, z, size, block, "cpp_smaller")
    }
    set.seed(953)
    expect_identical(sums(31), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(953)
    expect_identical(rbind(sums(1), sums(30)), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})
