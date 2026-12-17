# Run in the private switching build only. The probe returns -1 for
# R's current method and the rejection threshold for the 15-bit method.
library(testthat)
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) == normalizePath("switch/fastRI"))
dyn.load(paste0("policy", .Platform$dynlib.ext))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("we change methods only for a strict reduction in rejection", {
  n <- 1:32768
  old <- 1 - n / 2^ceiling(log2(n))
  new <- (32768 %% n) / 32768
  expected <- ifelse(new < old, 32768 %% n, -1)
  expect_equal(.Call("policy_for", n, PACKAGE = "policy"), expected)
  expect_equal(sum(new < old), 8656)
  # At 3640 there are nine inputs per row instead of eight. At
  # 3641 there are only eight. Large blocks must not overflow.
  sizes <- c(2048L, 2049L, 3640L, 3641L, 10922L, 10923L, 65537L, .Machine$integer.max)
  expect_equal(.Call("policy_for", sizes, PACKAGE = "policy"),
               c(-1, 2033, 8, -1, 2, -1, -1, -1))
})

# Reuse the reviewed independent R reconstruction of initial marks and
# eligible rows. It takes the last floor(32768/n) inputs per interval.
source("reference.R")
row15_reference <- reference_row
reference_row <- function(s) {
  # Hand-selected cases, independent of the formula used in the probe.
  if (s %in% c(57, 61, 2049, 3640, 10922)) {
    return(row15_reference(s))
  }
  sample.int(s, 1, replace = TRUE)
}

test_that("both starts follow the selected stream, including at equal rates", {
  # For the direct case, even when the row count shrinks below 2049 the
  # new method should never be used. Make that reference explicit.
  for (n in c(2047, 2048, 2049, 3640, 3641, 10922, 10923, 16385)) {
    for (fraction in c(0.4, 0.55)) {
      k <- round(n * fraction)
      start <- if (fraction == 0.4) { "eighths" } else { "half" }
      set.seed(713)
      expected <- replicate(3, { one_assignment(n, k, start) })
      state <- .Random.seed
      set.seed(713)
      draw <- complete_randomization_batches(n, k, 3, 3, "integer", "cpp_rule")
      expect_identical(draw(), expected)
      expect_identical(.Random.seed, state)
    }
  }
  set.seed(712)
  expected <- replicate(6, { as.integer(1:2049 %in% sample.int(2049, 10)) })
  state <- .Random.seed
  set.seed(712)
  draw <- complete_randomization_batches(2049, 10, 6, 6, "integer", "cpp_rule")
  expect_identical(draw(), expected)
  expect_identical(.Random.seed, state)
})

test_that("one batch can mix both conversions, direct selection and fixed blocks", {
  # Combine an unchanged direct block, a pair, both switched starts,
  # an unchanged marked block and fixed units. Interleave their rows.
  widths <- c(64, 2, 61, 3641, 57, 1, 3)
  treated <- c(5, 1, 24, 1456, 26, 1, 0)
  block <- rep(seq_along(widths), widths)[order(sequence(widths))]
  z <- as.integer(sequence(widths)[order(sequence(widths))] <= treated[block])
  set.seed(714)
  expected <- replicate(11, {
    x <- integer(length(z))
    bit <- (sample.int(2^30, 1, replace = TRUE) - 1L) %% 2L
    x[block == 2] <- c(1L - bit, bit)
    x[block == 1] <- as.integer(1:64 %in% sample.int(64, 5))
    x[block == 3] <- one_assignment(61, 24, "eighths")
    x[block == 4] <- one_assignment(3641, 1456, "eighths")
    x[block == 5] <- one_assignment(57, 26, "half")
    x[block == 6] <- 1L
    x
  })
  state <- .Random.seed
  set.seed(714)
  draw <- blocked_randomization_batches(z, block, 11, 7, "integer", "cpp_rule")
  x <- cbind(draw(4), draw())
  expect_identical(x, expected)
  expect_true(all(rowsum(x, block) == treated))
  expect_identical(.Random.seed, state)
  i <- seq_along(z)
  scores <- cbind(tied = i %% 3, id = i, last = as.numeric(i == length(i)))
  set.seed(714)
  expect_identical(sample_rank_sums(scores, z, 11, block, "cpp_rule"),
                   crossprod(expected, scores))
  expect_identical(.Random.seed, state)
})
