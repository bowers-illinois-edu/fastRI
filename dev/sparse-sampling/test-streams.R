# Run once per isolated installation. Only cpp_smaller may differ
# from the package sources. cpp provides an unchanged reference.
library(testthat)
library(fastRI)
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("baseline", "numbered", "batched"))
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("..", build, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

labels <- function(n, m, B, sampler = "cpp_smaller") {
  complete_randomization_batches(n, m, B, B, "integer", sampler)()
}

test_that("unchanged designs preserve the old assignments and next random draw", {
  designs <- list(c(56, 12), c(58, 29), c(99, 0), c(99, 99), c(57, 1))
  if (build != "batched") {
    designs <- c(designs, list(c(100, 14), c(10000, 10)))
  } else {
    # No two choices fit at the start. The first draw leaves 32768
    # options, but we only need one more choice.
    designs <- c(designs, list(c(32769, 2)))
  }
  for (d in designs) {
    set.seed(103)
    expected <- labels(d[1], d[2], 19, "cpp")
    after <- .Random.seed
    set.seed(103)
    expect_identical(labels(d[1], d[2], 19), expected)
    expect_identical(.Random.seed, after)
  }
})

if (build == "numbered") {
  test_that("R draws one subset number per assignment including repeats", {
    pairs <- t(combn(57, 2))
    pairs <- pairs[order(pairs[, 2], pairs[, 1]), ]
    set.seed(104)
    selected <- pairs[sample.int(1596, 2000, replace = TRUE), ]
    after <- .Random.seed
    expected <- apply(selected, 1, function(ids) { as.integer(1:57 %in% ids) })
    set.seed(104)
    expect_identical(labels(57, 2, 2000), expected)
    expect_identical(.Random.seed, after)
  })

  test_that("the sampler uses all 53 bits when selecting 13 of 100", {
    # Reconstruct R's Rejection draws from 16-bit pieces (RNG.c).
    # Keep the low five bits of the leading piece before assembling
    # 53 bits. Forming a 64-bit integer in R first would lose digits.
    set.seed(105)
    ranks <- replicate(99, {
      repeat {
        words <- floor(runif(4) * 65536)
        words[1] <- words[1] %% 32
        x <- sum(words * 65536^(3:0))
        if (x < 7110542499799200) { break }
      }
      x
    })
    after <- .Random.seed
    set.seed(105)
    z <- labels(100, 13, 99)
    expect_identical(.Random.seed, after)
    # Count sets preceding each selected set using Pascal's rule.
    counts <- matrix(0, 101, 14)
    counts[, 1] <- 1
    for (i in 1:100) {
      counts[i + 1, 2:14] <- counts[i, 1:13] + counts[i, 2:14]
    }
    expect_true(all(colSums(z) == 13))
    expect_equal(apply(z, 2, function(a) {
      sum(counts[cbind(which(a == 1), 2:14)])
    }), ranks, tolerance = 0)
  })
}

if (build == "batched") {
  test_that("after one single choice the remaining pair fits in 30 bits", {
    # 32769 * 32768 exceeds 2^30. For the next two choices there
    # are 32768 * 32767 possibilities with 32768 inputs left over.
    set.seed(110)
    expected <- replicate(11, {
      first <- sample.int(32769, 1)
      repeat {
        x <- sample.int(2^30, 1, replace = TRUE) - 1
        second <- floor(x / 32768) + 1
        product <- (x %% 32768) * 32767
        if (product %% 32768 >= 1) { break }
      }
      third <- floor(product / 32768) + 1
      pool <- 1:32769
      pool[first] <- 32769L
      ids <- c(first, pool[second])
      pool[second] <- pool[32768]
      as.integer(1:32769 %in% c(ids, pool[third]))
    })
    after <- .Random.seed
    set.seed(110)
    expect_identical(labels(32769, 3, 11), expected)
    expect_identical(.Random.seed, after)
  })

  test_that("we retry the whole group before removing any selected unit", {
    # For 820 * 819 * 818 positions nearly half the inputs require
    # retrying. Count accepted ordered triples as one mixed-radix
    # number, independently of the successive C++ multiplications.
    total <- 820 * 819 * 818
    set.seed(106)
    attempts <- 0L
    expected <- matrix(0L, 820, 53)
    for (draw in 1:53) {
      repeat {
        x <- sample.int(2^30, 1, replace = TRUE) - 1
        attempts <- attempts + 1L
        # Split at 15 bits so no intermediate integer exceeds 2^53.
        high <- floor(x / 32768) * total
        low <- (high %% 32768) * 32768 + (x %% 32768) * total
        if (low %% 2^30 >= 2^30 %% total) { break }
      }
      code <- floor(high / 32768) + floor(low / 2^30)
      indices <- c(floor(code / (819 * 818)), floor(code / 818) %% 819, code %% 818)
      # One choice remains after the triple. Draw it directly from R.
      indices <- c(indices, sample.int(817, 1) - 1)
      pool <- 1:820
      chosen <- integer(820)
      for (j in indices + 1) {
        chosen[pool[j]] <- 1L
        pool[j] <- pool[length(pool)]
        pool <- pool[-length(pool)]
      }
      expected[, draw] <- chosen
    }
    expect_gt(attempts, 53)
    after <- .Random.seed
    set.seed(106)
    expect_identical(labels(820, 4, 53), expected)
    expect_identical(.Random.seed, after)
  })
}

test_that("selecting controls preserves the treated sum and its ties", {
  for (n in c(100, 10000)) {
    set.seed(107)
    z <- labels(n, 10, 31)
    expect_true(all(z %in% 0:1) && all(colSums(z) == 10))
    after <- .Random.seed
    set.seed(107)
    expect_identical(labels(n, n - 10, 31), 1L - z)
    expect_identical(.Random.seed, after)
  }
  # Subtracting ten controls from a rounded total can miss the tie.
  score <- c(2^53 - 90, rep(1, 99))
  set.seed(108)
  majority <- labels(100, 90, 101)
  after <- .Random.seed
  set.seed(108)
  sums <- sample_rank_sums(score, 1:100 <= 90, 101, sampler = "cpp_smaller")
  expect_identical(.Random.seed, after)
  expect_equal(sums[, 1], ifelse(majority[1, ] == 1, 2^53 - 1, 90), tolerance = 0)
})

test_that("interleaved strata get separate draws in the original unit order", {
  sizes <- c(2, 57, 100, 100, 4, 100, 3)
  treated <- c(1, 2, 10, 90, 0, 14, 3)
  block <- rep(seq_along(sizes), sizes)
  block <- block[order(sequence(sizes))]
  rows <- split(seq_along(block), block)
  z <- integer(length(block))
  for (b in seq_along(rows)) { z[head(rows[[b]], treated[b])] <- 1L }
  set.seed(109)
  expected <- replicate(23, {
    one <- integer(length(z))
    for (b in seq_along(rows)) {
      one[rows[[b]]] <- labels(sizes[b], treated[b], 1)
    }
    one
  })
  after <- .Random.seed
  set.seed(109)
  draw <- blocked_randomization_batches(z, block, 23, 10, "integer", "cpp_smaller")
  expect_identical(cbind(draw(3), draw(), draw()), expected)
  expect_null(draw())
  expect_identical(.Random.seed, after)
  scores <- cbind(rank = seq_along(z), tied = seq_along(z) %% 3)
  set.seed(109)
  sums <- sample_rank_sums(scores, z, 23, block, "cpp_smaller")
  expect_identical(sums, crossprod(expected, scores))
  expect_identical(.Random.seed, after)
})

test_that("private changes leave all other C++ samplers reproducible", {
  # Run the baseline first in the same scratch directory. Capture the
  # original labels as well as sums and the RNG state after each call.
  streams <- list()
  for (m in c(2, 55)) {
    z <- 1:57 <= m
    for (method in c("cpp", "cpp_auto", "cpp_rule", "cpp_pairs")) {
      set.seed(111)
      draw <- blocked_randomization_batches(z, rep(1, 57), 37, 37, "integer", method)
      assignments <- draw()
      after <- .Random.seed
      set.seed(111)
      sums <- sample_rank_sums(1:57, z, 37, sampler = method)
      expect_identical(.Random.seed, after)
      expect_identical(sums, crossprod(assignments, 1:57))
      streams[[paste(m, method)]] <- list(assignments, after, sums)
    }
  }
  if (build == "baseline") {
    saveRDS(streams, "original.rds")
  } else {
    expect_identical(streams, readRDS("original.rds"))
  }
})
