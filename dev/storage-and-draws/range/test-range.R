# Only for the private build. Reuse the previous C++ routines, forcing
# a method for each stratum in the study. The public versions of cpp and
# cpp_auto mean something different. The five-unit test in test-start.R
# exercises the 3/8 routine by itself in the earlier study.
library(testthat)
library(fastRI)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
methods <- c(direct = "cpp_smaller", fair = "cpp", eighths = "cpp_auto")

# The fair sampler starts by labeling treated units. The 3/8 sampler
# starts with the smaller arm, then complements for a treated majority.
# Use a lookup table for the eight triples, independent of the bitwise
# formula in C++. Draw corrections with replacement, ignoring repeats.
one_draw <- function(n, m, method) {
  if (method == "direct") {
    selected <- seq_len(n) %in% sample.int(n, min(m, n - m))
    return(as.integer(if (2 * m > n) { !selected } else { selected }))
  }
  groups <- ceiling(n / 30)
  words <- if (method == "fair") { groups } else { 3 * groups }
  draws <- sample.int(2^30, words, replace = TRUE) - 1L
  bits <- matrix(as.integer(intToBits(draws)), 32)[1:30, , drop = FALSE]
  if (method == "fair") {
    target <- m
    initial <- bits[seq_len(n)]
  } else {
    target <- min(m, n - m)
    i <- seq(1, words, by = 3)
    code <- bits[, i] + 2L * bits[, i + 1] + 4L * bits[, i + 2]
    initial <- as.integer(code[seq_len(n)] %in% c(3L, 5L, 7L))
  }
  delta <- target - sum(initial)
  eligible <- initial == (delta < 0)
  needed <- abs(delta)
  while (needed > 0) {
    j <- sample.int(n, 1L, replace = TRUE)
    if (eligible[j]) {
      eligible[j] <- FALSE
      needed <- needed - 1
    }
  }
  changed <- (initial == (delta < 0)) & !eligible
  initial[changed] <- 1L - initial[changed]
  if (method == "eighths" && m > n - m) {
    initial <- 1L - initial
  }
  initial
}

# Record the untouched numbered-subset stream from the original build.
small <- list()
for (m in c(18L, 38L)) {
  for (sampler in methods) {
    set.seed(909)
    draw <- complete_randomization_batches(56, m, 13, 13, "integer", sampler)
    labels <- draw()
    small[[paste(m, sampler)]] <- list(labels, .GlobalEnv$.Random.seed)
  }
}
if (identical(commandArgs(TRUE), "--save")) {
  saveRDS(small, "small.rds")
  quit(save = "no")
}
test_that("the forced methods begin above 56 units", {
  expect_identical(small, readRDS("small.rds"))
  for (m in c(18L, 39L)) {
    for (method in names(methods)) {
      set.seed(909)
      expected <- replicate(13, { one_draw(57, m, method) })
      after <- .GlobalEnv$.Random.seed
      set.seed(909)
      draw <- complete_randomization_batches(57, m, 13, 13, "integer", methods[[method]])
      expect_identical(draw(), expected)
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("every allocation gives the requested labels, sums and RNG stream", {
  # At 45% both corrections are meaningful choices. Check both there
  # and at 55%, where public cpp_auto normally uses half. Include one
  # draw at the timed size for every allocation to detect fallback.
  for (percent in c(30:45, 55:70)) {
    for (n in c(100L, 10000L)) {
      B <- if (n == 100L) { 11L } else { 1L }
      m <- n * percent / 100
      z <- as.integer(seq_len(n) <= m)
      y <- cbind(rank = seq_len(n), tied = seq_len(n) %% 5 - 2)
      for (method in names(methods)) {
        set.seed(901)
        expected <- replicate(B, { one_draw(n, m, method) })
        state <- .GlobalEnv$.Random.seed
        expect_true(all(colSums(expected) == m))
        set.seed(901)
        get <- complete_randomization_batches(n, m, B, B, "integer", methods[[method]])
        labels <- if (B == 1L) { get() } else { cbind(get(4), get()) }
        expect_true(identical(labels, expected), info = paste(method, n, m))
        expect_null(get())
        expect_identical(.GlobalEnv$.Random.seed, state)
        set.seed(901)
        actual <- sample_rank_sums(y, z, B, sampler = methods[[method]])
        expect_identical(actual, crossprod(expected, y))
        expect_identical(.GlobalEnv$.Random.seed, state)
      }
    }
  }
})

test_that("unequal strata use fresh choices and preserve the input order", {
  # A complete 30-bit word ends at 60. Five positions survive in the
  # last word for 65 units. Include two identically configured strata.
  widths <- c(60L, 65L, 65L, 100L, 100L, 1L, 2L)
  counts <- c(18L, 45L, 45L, 37L, 62L, 1L, 0L)
  order_rows <- order(sequence(widths), decreasing = TRUE)
  block <- rep(seq_along(widths), widths)[order_rows]
  z <- as.integer(sequence(widths)[order_rows] <= counts[block])
  for (method in names(methods)) {
    set.seed(907)
    expected <- matrix(0, length(z), 13)
    for (j in 1:13) {
      for (b in 1:5) {
        expected[block == b, j] <- one_draw(widths[b], counts[b], method)
      }
      expected[block == 6, j] <- 1
    }
    after <- .GlobalEnv$.Random.seed
    expect_true(any(expected[block == 2, ] != expected[block == 3, ]))
    set.seed(907)
    draw <- blocked_randomization_batches(z, block, 13, 9, sampler = methods[[method]])
    labels <- cbind(draw(), draw())
    expect_identical(labels, expected)
    expect_equal(unname(rowsum(labels, block)), matrix(counts, length(widths), 13))
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(907)
    sums <- sample_rank_sums(diag(length(z)), z, 13, block, methods[[method]])
    expect_identical(unname(sums), t(expected))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

# Test the timed function itself. Each method returns the sums in
# order, the observed value, the number of ties and the adjusted p-value.
source("trial.R")
test_that("all four tests count ties and add the observed draw only once", {
  for (m in c(30, 31, 37, 40, 45, 55, 56, 60, 63, 70)) {
    z <- as.numeric(1:100 <= m)
    # Keep the observed sum at zero or one. Nonconstant scores
    # let us distinguish ties from strict inequalities on both sides.
    y <- rep(c(1, -1, 0, 0, 0), 20)
    labels <- factor(rep(1, 100))
    for (method in c(names(methods), "libcoin")) {
      set.seed(902)
      out <- trial(method, y, z, labels, 401L)
      after <- .GlobalEnv$.Random.seed
      expect_equal(out$observed, sum(y[z == 1]))
      if (method != "libcoin") {
        set.seed(902)
        expected <- replicate(401, { sum(y[one_draw(100, m, method) == 1]) })
        expect_identical(.GlobalEnv$.Random.seed, after)
      } else {
        # libcoin draws a different stream. Check its returned sums
        # against a separate call to the specified individual-row test.
        set.seed(902)
        fit <- libcoin::LinStatExpCov(matrix(z), matrix(y), block = labels,
                                      nresample = 401L)
        expected <- as.numeric(fit$PermutedLinearStatistic)
        expect_identical(.GlobalEnv$.Random.seed, after)
      }
      expect_identical(out$sums, expected)
      ties <- sum(expected == out$observed)
      strict <- sum(expected > out$observed)
      expect_true(ties > 0 && strict > 0 && strict + ties < 401)
      expect_equal(out$ties, ties)
      expect_equal(out$p, (1 + strict + ties) / 402, tolerance = 1e-14)
      if (m %in% c(40, 60)) {
        # Adding one to every score adds m to every sum. This must
        # preserve the tail and catch a hard-coded cutoff of zero.
        set.seed(902)
        shifted <- trial(method, y + 1, z, labels, 401L)
        expect_equal(shifted$observed, m)
        expect_identical(shifted$sums, expected + m)
        expect_equal(shifted$ties, ties)
        expect_equal(shifted$p, out$p, tolerance = 1e-14)
        expect_identical(.GlobalEnv$.Random.seed, after)
      }
    }
  }
})
