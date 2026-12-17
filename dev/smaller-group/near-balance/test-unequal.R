# Run with Rscript --vanilla in a fresh session. In the private copy only,
# cpp_smaller uses fair labels for every varying stratum larger than a pair.
# This lets us exercise the same C++ routine at five and at 10,000 units.
# --reference-only checks the examples without loading any package build.
library(testthat)
reference_only <- identical(commandArgs(TRUE), "--reference-only")
if (!reference_only) {
  library(fastRI)
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# As in dev/outcome-tests/test-fair-bits.R, reproduce the random choices
# in R. Keep the initial labels fixed. Only distinct eligible proposals
# count, even when the same unit comes up several times.
reference_draw <- function(n, m) {
  words <- sample.int(2^30, ceiling(n / 30), replace = TRUE) - 1L
  bits <- matrix(as.integer(intToBits(words)), 32L)
  start <- bits[1:30, , drop = FALSE][seq_len(n)]
  delta <- m - sum(start)
  eligible <- which(start == (delta < 0))
  switched <- integer()
  ineligible <- repeated <- FALSE
  while (length(switched) < abs(delta)) {
    unit <- sample.int(n, 1L, replace = TRUE)
    if (!(unit %in% eligible)) {
      ineligible <- TRUE
    } else if (unit %in% switched) {
      repeated <- TRUE
    } else {
      switched <- c(switched, unit)
    }
  }
  z <- start
  z[switched] <- 1L - start[switched]
  list(z = z, start = start, switched = switched, ineligible = ineligible,
       repeated = repeated)
}

# With five units each index has one digit. The first five digits
# identify the starting labels. The rest identify the switches in order.
path <- function(start, switched) {
  paste(c(start, switched), collapse = "")
}

test_that("every two- or three-unit treated set has probability one tenth", {
  # Under independent uniform proposals, the order in which we first
  # visit the five units is uniform. Later visits cannot switch a unit.
  # Give equal weight to all 32 starts crossed with all 120 visit orders.
  starts <- as.matrix(expand.grid(rep(list(0:1), 5)))
  orders <- as.matrix(expand.grid(rep(list(1:5), 5)))
  orders <- orders[apply(orders, 1, function(x) { !anyDuplicated(x) }), ]
  expect_equal(c(nrow(starts), nrow(orders)), c(32, 120))

  for (m in 2:3) {
    # Use the seed only to find an actual draw for each possible path.
    # We never use the frequency of a path in these draws as its weight.
    B <- 32768L
    set.seed(829)
    keys <- character(B)
    expected <- matrix(0L, 5L, B)
    ineligible <- repeated <- logical(B)
    for (j in seq_len(B)) {
      x <- reference_draw(5, m)
      keys[j] <- path(x$start, x$switched)
      expected[, j] <- x$z
      ineligible[j] <- x$ineligible
      repeated[j] <- x$repeated
    }
    after <- .GlobalEnv$.Random.seed
    expect_true(any(ineligible))
    expect_true(any(repeated))
    if (!reference_only) {
      set.seed(829)
      draw <- complete_randomization_batches(5, m, B, B, "integer", "cpp_smaller")
      actual <- draw()
      expect_identical(.GlobalEnv$.Random.seed, after)
      expect_identical(actual, expected)
    } else {
      actual <- expected
    }

    # Reconstruct the switches from a permutation, independently of the
    # R loop that draws rows with replacement. Check each final set too.
    all_paths <- character(32 * 120)
    final <- matrix(0L, 5, length(all_paths))
    j <- 0L
    for (i in seq_len(nrow(starts))) {
      start <- starts[i, ]
      delta <- m - sum(start)
      for (r in seq_len(nrow(orders))) {
        visit <- orders[r, ]
        candidates <- visit[start[visit] == (delta < 0)]
        changed <- head(candidates, abs(delta))
        j <- j + 1L
        all_paths[j] <- path(start, changed)
        final[, j] <- start
        final[changed, j] <- as.integer(delta > 0)
      }
    }
    index <- match(all_paths, keys)
    expect_false(anyNA(index))
    weighted <- actual[, index, drop = FALSE]
    expect_identical(weighted, final)
    expect_true(all(colSums(weighted) == m))
    # Distinct binary masks identify distinct sets even when sums tie.
    masks <- drop(crossprod(2^(0:4), weighted))
    possible <- combn(2^(0:4), m, sum)
    expect_setequal(masks, possible)
    expect_true(all(table(masks) == 32 * 120 / choose(5, m)))

    # With Y = 1,...,5 the pairs (1,5) and (2,4) tie at 6. The
    # complementary triples tie at 9. Only (1,5) spans four ranks.
    sums <- drop(crossprod(1:5, weighted))
    observed <- if (m == 2) { 6 } else { 9 }
    expect_equal(mean(sums == observed), 2/10)
    expect_equal(mean(sums >= observed), 6/10)
    expect_equal(mean(sums <= observed), 6/10)
    minority <- if (m == 2) { weighted } else { 1L - weighted }
    expect_equal(mean(minority[1, ] == 1 & minority[5, ] == 1), 1/10)
  }
})

test_that("complete randomization stops at the requested count on either side of half", {
  # Exercise both ends of a 30-label word, odd block sizes and the
  # actual benchmark. The last draw must never borrow unused labels.
  for (n in c(3L, 57L, 59L, 60L, 61L, 10000L)) {
    low <- floor(0.49 * n)
    for (m in unique(c(low, n - low, floor(n/2), ceiling(n/2)))) {
      set.seed(830)
      expected <- replicate(13, { reference_draw(n, m)$z })
      after <- .GlobalEnv$.Random.seed
      expect_true(all(colSums(expected) == m))
      if (!reference_only) {
        set.seed(830)
        draw <- complete_randomization_batches(n, m, 13, 6, "integer", "cpp_smaller")
        expect_identical(draw(), expected[, 1:6, drop = FALSE])
        expect_identical(draw(), expected[, 7:12, drop = FALSE])
        expect_identical(draw(), expected[, 13, drop = FALSE])
        expect_null(draw())
        expect_identical(.GlobalEnv$.Random.seed, after)

        set.seed(830)
        z <- as.integer(seq_len(n) <= m)
        y <- (seq_len(n) %% 5) - 2
        sums <- sample_rank_sums(y, z, 13, sampler = "cpp_smaller")
        expect_identical(sums, crossprod(expected, y))
        expect_identical(.GlobalEnv$.Random.seed, after)
      }
    }
  }
})

test_that("a long call preserves the stream across an interrupt check", {
  # At 10,000 units C++ saves R's random state after 100 assignments.
  # Compare the sums on both sides with one continuous sequence in R.
  set.seed(833)
  expected <- replicate(101, { sum(which(reference_draw(10000, 4900)$z == 1L)) })
  after <- .GlobalEnv$.Random.seed
  expect_true(expected[100] != expected[101])
  if (!reference_only) {
    set.seed(833)
    z <- as.integer(1:10000 <= 4900)
    sums <- sample_rank_sums(1:10000, z, 101, sampler = "cpp_smaller")
    expect_equal(sums[, 1], expected, tolerance = 0)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("separate strata keep independent draws, shared across all scores", {
  # The first two strata have the same size and target. Reusing labels
  # would preserve both counts but give the wrong joint distribution.
  # Interleave units so an error in restoring the row order is visible.
  widths <- c(100L, 100L, 2L, 61L, 1L, 2L, 59L)
  treated <- c(49L, 49L, 1L, 31L, 1L, 0L, 0L)
  order_rows <- order(sequence(widths), decreasing = TRUE)
  block <- rep(seq_along(widths), widths)[order_rows]
  z <- as.integer(sequence(widths)[order_rows] <= treated[block])
  scores <- cbind(signed = seq_along(z) - 100, square = seq_along(z)^2,
                  fixed = as.numeric(block == 5))
  B <- 41L
  set.seed(831)
  before <- .GlobalEnv$.Random.seed
  expected <- matrix(0, length(z), B)
  for (j in seq_len(B)) {
    # The pair is drawn first, even though it is the third stratum.
    second <- (sample.int(2^30, 1, replace = TRUE) - 1L) %% 2L
    expected[block == 3, j] <- c(1L - second, second)
    for (b in c(1, 2, 4)) {
      expected[block == b, j] <- reference_draw(widths[b], treated[b])$z
    }
    expected[block == 5, j] <- 1
    if (j == 7) {
      early <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed
  expect_equal(unname(rowsum(expected, block)), matrix(treated, length(widths), B))
  expect_true(any(expected[block == 1, ] != expected[block == 2, ]))
  if (!reference_only) {
    set.seed(831)
    draw <- blocked_randomization_batches(z, block, B, 17, sampler = "cpp_smaller")
    expect_identical(draw(0), matrix(numeric(), length(z), 0))
    expect_identical(.GlobalEnv$.Random.seed, before)
    first <- draw(7)
    expect_identical(.GlobalEnv$.Random.seed, early)
    expect_identical(first, expected[, 1:7, drop = FALSE])
    expect_identical(draw(), expected[, 8:24, drop = FALSE])
    expect_identical(draw(), expected[, 25:41, drop = FALSE])
    expect_null(draw())
    expect_identical(.GlobalEnv$.Random.seed, after)

    set.seed(831)
    whole <- blocked_randomization_batches(z, block, B, B, "integer", "cpp_smaller")
    expect_identical(whole(), matrix(as.integer(expected), length(z), B))
    expect_identical(.GlobalEnv$.Random.seed, after)

    # Different treated sets can have the same sum and sum of squares.
    # Scoring each unit separately reveals every label used for the sums.
    set.seed(831)
    labels <- sample_rank_sums(diag(length(z)), z, B, block, "cpp_smaller")
    expect_identical(unname(labels), t(expected))
    expect_identical(.GlobalEnv$.Random.seed, after)

    set.seed(831)
    first <- sample_rank_sums(scores, z, 7, block, "cpp_smaller")
    expect_identical(.GlobalEnv$.Random.seed, early)
    rest <- sample_rank_sums(scores, z, B - 7, block, "cpp_smaller")
    totals <- crossprod(expected, scores)
    expect_identical(first, totals[1:7, , drop = FALSE])
    expect_identical(rest, totals[8:41, , drop = FALSE])
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("large scores preserve ties in both tails at 49% and 51% treated", {
  # Adapt dev/smaller-group/test-smaller-group.R. Treating unit 1 but
  # not unit 100 gives 2^53 - 1. Subtracting controls from the total can
  # lose a tie because the full total exceeds 2^53 and is odd.
  for (m in c(49L, 51L)) {
    z <- as.integer(1:100 <= m)
    score <- c(2^53 - m, rep(1, 98), 0)
    observed <- 2^53 - 1
    B <- 1000L
    set.seed(832)
    ends <- replicate(B, { reference_draw(100, m)$z[c(1, 100)] })
    tied <- ends[1, ] == 1L & ends[2, ] == 0L
    after <- .GlobalEnv$.Random.seed
    expect_true(any(tied) && any(!tied))
    expect_setequal(ends[1, ] + 2L * ends[2, ], 0:3)
    expected <- ifelse(ends[1, ] == 1L, observed, m) - ends[2, ]
    p <- (1 + sum(tied)) / (B + 1)
    if (!reference_only) {
      set.seed(832)
      both <- sample_rank_sums(cbind(up = score, down = -score), z, B,
                               sampler = "cpp_smaller")
      expect_identical(.GlobalEnv$.Random.seed, after)
      expect_identical(both, cbind(up = expected, down = -expected))
      expect_identical(both[, "up"] == observed, tied)
      # One below the maximum, the two tails differ. The upper tail
      # includes exactly the draws with unit 1 treated. The lower tail
      # excludes only the draws at the maximum.
      expect_identical(both[, "up"] >= observed - 1, ends[1, ] == 1L)
      expect_identical(both[, "up"] <= observed - 1, !tied)
      expect_equal((1 + sum(both[, "up"] >= observed)) / (B + 1), p, tolerance = 0)
      expect_equal((1 + sum(both[, "down"] <= -observed)) / (B + 1), p, tolerance = 0)
    }
  }
})
