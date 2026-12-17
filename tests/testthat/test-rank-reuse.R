# Keep the original 2% examples. At 2.5% the last eligible counts
# are 51 of 2048, 62 of 2500, 102 of 4096 and exactly 125 of 5000.
# Counting treated even units gives ties on both sides of each boundary.
test_that("the partial shuffle keeps the seeded draws and ties at both cutoffs", {
  for (design in list(c(2047, 40), c(2048, 40), c(2048, 41),
                      c(2047, 51), c(2048, 51), c(2048, 52),
                      c(2500, 50), c(2500, 51), c(2500, 62), c(2500, 63),
                      c(4096, 81), c(4096, 82), c(4096, 102), c(4096, 103),
                      c(5000, 125), c(5000, 126))) {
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
  # At 40 we already restored the list. At 51 we now restore it.
  # At 52 we still rebuild it. All three must match fresh R samples.
  for (k in c(40L, 51L, 52L)) {
    set.seed(952)
    expected <- t(replicate(23, {
      colSums(scores[sample.int(n, k), , drop = FALSE])
    }))
    after <- .GlobalEnv$.Random.seed
    set.seed(952)
    actual <- sample_rank_sums(scores, unit < k, 23, sampler = "cpp_smaller")
    expect_identical(actual, expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("mixed strata preserve assignments across list sizes and split calls", {
  # The two earlier examples now reuse three times in succession.
  # In the last two, we rebuild the list between two restorations.
  # Try each list as the wider one and keep the pair and fixed block.
  cases <- list(c(2500L, 81L, 51L, 50L), c(5000L, 81L, 101L, 50L),
                c(2500L, 102L, 63L, 62L), c(5000L, 102L, 126L, 62L))
  for (design in cases) {
    widths <- c(2L, 4096L, design[1], 2500L, 2100L, 3L)
    counts <- c(1L, design[2:4], 2099L, 0L)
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
