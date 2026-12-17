# Run from a scratch directory with two installations. The public library
# must run first so we can compare labels, score sums and RNG states exactly.
library(testthat)
library(fastRI)
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("baseline", "reuse"))
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("..", build, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("each assignment starts with the same unit list as sample.int", {
  # sample.int starts afresh. A leftover change can preserve the number
  # treated yet substitute the wrong unit in the second or a later column.
  for (d in list(c(57, 1), c(57, 28), c(100, 10), c(10000, 2), c(2049, 820))) {
    n <- d[1]
    k <- d[2]
    set.seed(612)
    sets <- replicate(67, { as.integer(seq_len(n) %in% sample.int(n, k)) })
    after <- .Random.seed
    following <- runif(5)
    for (m in c(k, n - k)) {
      expected <- if (m == k) { sets } else { 1L - sets }
      set.seed(612)
      draw <- complete_randomization_batches(n, m, 67, 67, "integer", "cpp_smaller")
      expect_identical(draw(), expected)
      expect_identical(.Random.seed, after)
      expect_identical(runif(5), following)
      # A caller can request fewer columns or use double storage.
      set.seed(612)
      chunks <- complete_randomization_batches(n, m, 67, 31, "double", "cpp_smaller")
      expect_identical(chunks(0), matrix(numeric(), n, 0))
      expect_identical(cbind(chunks(1), chunks(4), chunks(), chunks()), expected * 1)
      expect_null(chunks())
      expect_identical(.Random.seed, after)
    }
  }
})

test_that("the same workspace serves wide and narrow interleaved strata", {
  # Visit a large stratum, then a smaller one, then a large one again.
  # Include a pair, a small numbered subset, equal arms and fixed groups
  # so some strata bypass the shared list. Alternate the minority arm.
  sizes <- c(1000, 57, 2, 56, 58, 100, 1000, 61, 3, 100)
  counts <- c(400, 29, 1, 12, 29, 90, 2, 0, 3, 10)
  block <- rep(seq_along(sizes), sizes)[order(sequence(sizes))]
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= counts[block])
  scores <- cbind(row = seq_along(z), tied = seq_along(z) %% 4)
  streams <- list()
  for (method in c("cpp_smaller", "cpp", "cpp_pairs", "cpp_auto", "cpp_rule")) {
    set.seed(613)
    draw <- blocked_randomization_batches(z, block, 81, 81, "integer", method)
    labels <- draw()
    after <- .Random.seed
    expect_true(all(labels %in% 0:1))
    expect_true(all(rowsum(labels, block) == counts))
    set.seed(613)
    split <- blocked_randomization_batches(z, block, 81, 40, "integer", method)
    expect_identical(cbind(split(), split(1), split()), labels)
    expect_identical(.Random.seed, after)
    set.seed(613)
    sums <- sample_rank_sums(scores, z, 81, block, method)
    expect_identical(sums, crossprod(labels, scores))
    expect_identical(.Random.seed, after)
    streams[[method]] <- list(labels, after, sums, runif(5))
  }
  if (build == "baseline") {
    saveRDS(streams, "original.rds")
  } else {
    expect_identical(streams, readRDS("original.rds"))
  }
})

test_that("we add treated scores before restoring positions changed by controls", {
  # Subtracting the controls from the rounded total could lose a tie.
  # Restoring too soon could also admit the high score after excluding it.
  set.seed(614)
  high <- replicate(501, { !(1L %in% sample.int(100, 10)) })
  after <- .Random.seed
  expect_true(any(high) && any(!high))
  set.seed(614)
  sums <- sample_rank_sums(c(2^53 - 90, rep(1, 99)), 1:100 <= 90, 501,
                           sampler = "cpp_smaller")
  expect_identical(sums[, 1], ifelse(high, 2^53 - 1, 90))
  expect_identical(.Random.seed, after)
})
