# Run only against the temporary fastRI build. The probe calls the same
# header as the private assignment code. Row numbers are one-based here.
library(testthat)
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) == normalizePath("candidate/fastRI"))
dyn.load(paste0("probe", .Platform$dynlib.ext))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
words <- 0:32767
convert <- function(s) {
  .Call("convert15", words, as.integer(s), PACKAGE = "probe")
}

test_that("every possible row gets the same number of accepted inputs", {
  # Each input must be accounted for, including the rejected ones (zero).
  # The code must work when the number of remaining rows changes by one.
  for (s in c(1, 2, 3, 5, 57, 63:65, 2047:2049, 2304, 3072, 3840, 10923, 16383:16384)) {
    out <- convert(s)
    expect_length(out, 32768)
    expect_true(all(out %in% 0:s))
    expect_equal(tabulate(out + 1L, s + 1), c(32768 %% s, rep(32768 %/% s, s)))
  }
  # In Algorithm 5 the first input is rejected for five rows. The first
  # accepted row occupies the next 6553 positions, including the endpoint.
  expect_equal(convert(5)[c(1, 2, 6554, 6555, 32768)], c(0, 1, 1, 0, 5))
})

# For row j, Lemire keeps the last floor(32768/s) integers x in
# [(j-1)*32768/s, j*32768/s). Work backwards from the right endpoint
# instead of using a low-bit comparison like the implementation.
reference_row <- function(s) {
  if (s > 16384 || s %in% 2^(0:14)) {
    return(sample.int(s, 1, replace = TRUE))
  }
  repeat {
    x <- sample.int(32768, 1, replace = TRUE) - 1
    j <- 1 + floor(x * s / 32768)
    if (x >= ceiling(j * 32768 / s) - floor(32768 / s)) {
      return(as.integer(j))
    }
  }
}

test_that("retries and fallbacks consume exactly the intended R draws", {
  # Include powers of two, large counts and counts just outside the fast
  # range. Even if rejection probabilities agree, the seed may not.
  sizes <- rep(c(1L, 5L, 57L, 2048:2049, 10923L, 16383:16385, 32767:32769,
                 65537L, .Machine$integer.max), 60)
  set.seed(943)
  expected <- vapply(sizes, reference_row, integer(1))
  after <- .Random.seed
  set.seed(943)
  expect_identical(.Call("draw_rows", sizes, PACKAGE = "probe"), expected)
  expect_identical(.Random.seed, after)
})

test_that("all assignments in a pair and a 57-unit stratum have equal weight", {
  # Treat one per block. Enumerate all accepted inputs to the new row
  # conversion crossed with both pair outcomes. Unit 57 ties with 56.
  # The observed sum is the maximum. Two of 114 assignments tie there.
  rows <- convert(57)
  score <- pmin(1:57, 56)
  sums <- outer(score[rows[rows != 0]], c(0, 1), "+")
  exact <- outer(score, c(0, 1), "+")
  expect_equal(mean(sums >= 57), 2 / 114)
  expect_equal(tabulate(sums, 57) / length(sums), tabulate(exact, 57) / 114)
  # The actual blocked generator must use the pair bit first and draw
  # the other row afresh. Compare the full sequence including tied scores.
  z <- as.integer(1:59 %in% c(2, 59))
  block <- c(1L, 1L, rep(2L, 57))
  set.seed(941)
  expected <- replicate(400, {
    second <- (sample.int(2^30, 1, replace = TRUE) - 1) %% 2
    second + score[reference_row(57)]
  })
  after <- .Random.seed
  set.seed(941)
  observed <- sample_rank_sums(c(0, 1, score), z, 400, block, "cpp_rule")
  expect_equal(as.vector(observed), expected)
  expect_identical(.Random.seed, after)
})

# Independent references for the three large-block starts used by cpp_rule.
# After a direct selection, the last remaining row fills the vacated slot.
# With marks, keep the initial labels fixed and record distinct changes.
one_assignment <- function(n, k, start) {
  if (start == "direct") {
    pool <- seq_len(n)
    for (s in n:(n - min(k, n - k) + 1)) {
      j <- reference_row(s)
      pool[c(j, s)] <- pool[c(s, j)]
    }
    selected <- seq_len(n) %in% tail(pool, min(k, n - k))
    return(as.integer(if (k > n / 2) { !selected } else { selected }))
  }
  groups <- ceiling(n / 30)
  size <- if (start == "half") { groups } else { 3 * groups }
  w <- sample.int(2^30, size, replace = TRUE) - 1L
  b <- matrix(as.integer(intToBits(w)), 32)[1:30, , drop = FALSE]
  if (start == "half") {
    marks <- b[seq_len(n)]
  } else {
    i <- seq(1, size, by = 3)
    triples <- b[, i] + 2 * b[, i + 1] + 4 * b[, i + 2]
    marks <- as.integer(triples[seq_len(n)] %in% c(3, 5, 7))
    if (k > n / 2) {
      marks <- 1L - marks
    }
  }
  delta <- k - sum(marks)
  change <- integer()
  while (length(change) < abs(delta)) {
    j <- reference_row(n)
    if (marks[j] == (delta < 0) && !j %in% change) {
      change <- c(change, j)
    }
  }
  marks[change] <- 1L - marks[change]
  marks
}

test_that("direct selection and both corrections use the new conversion", {
  # Direct selection crosses 2048 and 16384. Marking always proposes
  # from the whole block, including rows that cannot change treatment.
  for (case in list(c(2049, 5), c(16386, 6), c(57, 21), c(61, 28), c(2049, 820))) {
    n <- case[1]
    start <- switch(as.character(case[2]), "5" = "direct", "6" = "direct",
                    "21" = "eighths", "28" = "half", "820" = "eighths")
    for (k in c(case[2], n - case[2])) {
      set.seed(945)
      expected <- replicate(9, { one_assignment(n, k, start) })
      after <- .Random.seed
      set.seed(945)
      draw <- complete_randomization_batches(n, k, 9, 6, "integer", "cpp_rule")
      expect_identical(cbind(draw(3), draw()), expected)
      expect_identical(.Random.seed, after)
    }
  }
})

test_that("interleaved strata preserve counts and scores across batch sizes", {
  widths <- c(2, 4, 57, 61, 61, 65, 1, 3)
  k <- c(1, 2, 54, 24, 24, 30, 1, 0)
  block <- rep(seq_along(widths), widths)[order(sequence(widths))]
  z <- as.integer(sequence(widths)[order(sequence(widths))] <= k[block])
  i <- seq_along(z)
  scores <- cbind(tie = i %% 3, id = i, top = as.numeric(i == 58))
  labels <- function(size) {
    set.seed(946)
    draw <- blocked_randomization_batches(z, block, 37, size, "integer", "cpp_rule")
    do.call(cbind, replicate(ceiling(37 / size), draw(), simplify = FALSE))
  }
  x <- labels(37)
  after <- .Random.seed
  expect_identical(labels(6), x)
  expect_identical(.Random.seed, after)
  expect_true(all(x %in% 0:1))
  expect_true(all(rowsum(x, block) == k))
  expect_false(identical(x[block == 4, ], x[block == 5, ]))
  set.seed(946)
  expect_identical(sample_rank_sums(scores, z, 37, block, "cpp_rule"), crossprod(x, scores))
  expect_identical(.Random.seed, after)
  set.seed(946)
  expect_identical(sample_rank_sums(scores[, 1], z, 37, block, "cpp_rule"),
                   crossprod(x, scores[, 1]))
  expect_identical(.Random.seed, after)
})
