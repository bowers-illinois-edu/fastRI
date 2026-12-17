# Run the baseline first. Each R process loads its own temporary build.
library(testthat)
library(fastRI)
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("baseline", "greedy", "planned"))
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("..", build, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

labels <- function(n, m, B, sampler = "cpp_smaller") {
  complete_randomization_batches(n, m, B, B, "integer", sampler)()
}

# Read a single ordered choice number, then recover positions by division.
# The native converter instead multiplies each remainder by the next width.
reference <- function(n, groups, B) {
  rejected <- integer(length(groups))
  result <- matrix(0L, n, B)
  for (draw in seq_len(B)) {
    pool <- seq_len(n)
    left <- n
    for (g in seq_along(groups)) {
      widths <- left + 1 - seq_len(groups[g])
      if (length(widths) == 1) {
        index <- sample.int(left, 1) - 1
      } else {
        ways <- prod(widths)
        repeat {
          x <- sample.int(2^30, 1, replace = TRUE) - 1
          # Split the product into pieces small enough to store exactly in R.
          high <- floor(x / 32768) * ways
          low <- (high %% 32768) * 32768 + (x %% 32768) * ways
          if (low %% 2^30 >= 2^30 %% ways) { break }
          rejected[g] <- rejected[g] + 1L
        }
        index <- floor(high / 32768) + floor(low / 2^30)
      }
      for (i in seq_along(widths)) {
        remaining <- prod(widths[-seq_len(i)])
        j <- 1 + floor(index / remaining) %% widths[i]
        result[pool[j], draw] <- 1L
        pool[j] <- pool[left]
        left <- left - 1
      }
    }
  }
  list(z = result, rejected = rejected)
}

test_that("we choose the intended groups and discard all positions on a retry", {
  # The two methods differ at 820. At 10000 both should use a pair.
  # The rank sampler reuses its list at 10000, unlike the label sampler.
  for (d in list(c(820, 4), c(10000, 2), c(10000, 4), c(4096, 2))) {
    n <- d[1]
    k <- d[2]
    groups <- rep(1L, k)
    if (build == "greedy") {
      groups <- if (n == 820) { c(3, 1) } else { rep(2, k / 2) }
    } else if (build == "planned" && n != 4096) {
      groups <- rep(2, k / 2)
    }
    set.seed(106)
    expected <- reference(n, groups, 201)
    after <- .Random.seed
    if (n == 10000 && build != "baseline") {
      # A rejected second pair must leave the first pair in place.
      expect_true(all(expected$rejected > 0))
    }
    for (m in c(k, n - k)) {
      z <- if (m == k) { expected$z } else { 1L - expected$z }
      set.seed(106)
      expect_identical(labels(n, m, 201), z)
      expect_identical(.Random.seed, after)
      scores <- cbind(unit = seq_len(n), tied = seq_len(n) %% 3)
      set.seed(106)
      sums <- sample_rank_sums(scores, seq_len(n) <= m, 201, sampler = "cpp_smaller")
      expect_identical(.Random.seed, after)
      expect_identical(sums, crossprod(z, scores))
    }
  }
})

# In separate instrumented copies, count actual calls to restore and
# actual refills of the ordinary list. Keep counters out of the timings.
if (build != "baseline") {
  test_that("the two grouped builds still reuse lists only for sparse rank sums", {
    counts <- function() {
      .Call(fastRI:::C_group_counts_and_reset)
    }
    for (m in c(100, 101)) {
      counts()
      set.seed(401)
      z <- labels(4000, m, 23)
      expect_identical(counts(), c(restored = 0L, refilled = 23L))
      set.seed(401)
      sums <- sample_rank_sums(1:4000, 1:4000 <= m, 23, sampler = "cpp_smaller")
      expected <- if (m == 100) {
        c(restored = 23L, refilled = 0L)
      } else {
        c(restored = 0L, refilled = 23L)
      }
      expect_identical(counts(), expected)
      expect_identical(sums, crossprod(z, 1:4000))
    }
  })
}

test_that("changing the list size or switching lists preserves the design", {
  # 100/4000 is exactly 2.5%. At 101/4000 we start a new list.
  # Use one pair first because fastRI draws the paired labels first.
  sizes <- c(2, 4000, 4000, 10000, 820, 2048, 58, 56, 3, 4)
  treated <- c(1, 100, 101, 2, 816, 5, 29, 11, 3, 0)
  block <- rep(seq_along(sizes), sizes)[order(sequence(sizes))]
  rows <- split(seq_along(block), block)
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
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
  actual <- cbind(draw(3), draw(), draw())
  expect_identical(actual, expected)
  expect_null(draw())
  expect_identical(.Random.seed, after)
  expect_true(all(actual %in% 0:1) && all(rowsum(actual, block) == treated))
  scores <- cbind(rank = seq_along(z), tied = seq_along(z) %% 3)
  set.seed(109)
  sums <- sample_rank_sums(scores, z, 23, block, "cpp_smaller")
  expect_identical(sums, crossprod(actual, scores))
  expect_identical(.Random.seed, after)
})

test_that("choosing controls preserves ties when the grand total rounds", {
  score <- c(2^53 - 90, rep(1, 99))
  set.seed(108)
  majority <- labels(100, 90, 101)
  after <- .Random.seed
  set.seed(108)
  sums <- sample_rank_sums(score, 1:100 <= 90, 101, sampler = "cpp_smaller")
  expect_identical(.Random.seed, after)
  expect_equal(sums[, 1], ifelse(majority[1, ] == 1, 2^53 - 1, 90), tolerance = 0)
})

test_that("the other samplers and ungrouped cases keep their original streams", {
  streams <- list()
  for (d in list(c(2, 1), c(56, 12), c(58, 29), c(99, 0), c(99, 99),
                 c(57, 1), c(32769, 2), c(820, 4), c(820, 816), c(10000, 2))) {
    n <- d[1]
    m <- d[2]
    methods <- c("cpp", "cpp_auto", "cpp_rule", "cpp_pairs")
    if (n != 820 && n != 10000) { methods <- c(methods, "cpp_smaller") }
    for (method in methods) {
      set.seed(111)
      draw <- blocked_randomization_batches(seq_len(n) <= m, rep(1, n),
                                            19, 19, "integer", method)
      assignments <- draw()
      after <- .Random.seed
      set.seed(111)
      sums <- sample_rank_sums(seq_len(n), seq_len(n) <= m, 19, sampler = method)
      expect_identical(.Random.seed, after)
      expect_identical(sums, crossprod(assignments, seq_len(n)))
      streams[[paste(n, m, method)]] <- list(assignments, after, sums)
    }
  }
  if (build == "baseline") {
    saveRDS(streams, "original.rds")
  } else {
    expect_identical(streams, readRDS("original.rds"))
  }
})
