# Run only against the isolated build. Its cpp_auto uses the proposed
# start for exactly 40% and 60% above 56 units and also at five units
# so we can check every final assignment. No change to the public build.
# --reference-only checks the examples without loading fastRI.
library(testthat)
reference_only <- identical(commandArgs(TRUE), "--reference-only")
if (!reference_only) {
  library(fastRI)
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Decode three draws per 30 units. Use a lookup of qualifying triples
# rather than bitwise arithmetic. Keep the initial labels fixed to check
# eligibility. An eligible repeat cannot count as a second switch.
reference <- function(n) {
  words <- sample.int(2^30, 3 * ceiling(n / 30), replace = TRUE) - 1L
  bits <- matrix(as.integer(intToBits(words)), 32L)[1:30, , drop = FALSE]
  groups <- seq(1L, ncol(bits), by = 3L)
  code <- bits[, groups] + 2L * bits[, groups + 1L] + 4L * bits[, groups + 2L]
  initial <- as.integer(code[seq_len(n)] %in% c(3L, 5L, 7L))
  delta <- 2L * n / 5L - sum(initial)
  chosen <- integer()
  repeat_hit <- ineligible <- FALSE
  while (length(chosen) < abs(delta)) {
    i <- sample.int(n, 1L, replace = TRUE)
    if (initial[i] != (delta < 0)) {
      ineligible <- TRUE
    } else if (i %in% chosen) {
      repeat_hit <- TRUE
    } else {
      chosen <- c(chosen, i)
    }
  }
  z <- initial
  z[chosen] <- 1L - initial[chosen]
  list(z = z, initial = initial, chosen = chosen, repeat_hit = repeat_hit,
       ineligible = ineligible)
}

test_that("each final pair and its complementary triple have probability 1/10", {
  # Adapt dev/smaller-group/near-balance/test-unequal.R. Each marked
  # unit can arise in three ways and each unmarked one in five ways.
  # For each start cross all 120 first-visit orders. A unit can switch
  # at most once, so the order of first appearances suffices.
  starts <- as.matrix(expand.grid(rep(list(0:1), 5)))
  orders <- as.matrix(expand.grid(rep(list(1:5), 5)))
  orders <- orders[apply(orders, 1, function(x) { !anyDuplicated(x) }), ]
  key <- function(start, change) { paste(c(start, change), collapse = "") }
  paths <- character(32 * 120)
  final <- matrix(0L, 5, length(paths))
  weights <- numeric(length(paths))
  j <- 0L
  for (i in seq_len(nrow(starts))) {
    start <- starts[i, ]
    k <- sum(start)
    for (r in seq_len(nrow(orders))) {
      j <- j + 1L
      visit <- orders[r, ]
      change <- head(visit[start[visit] == (k > 2)], abs(2 - k))
      paths[j] <- key(start, change)
      final[, j] <- start
      final[change, j] <- as.integer(k < 2)
      weights[j] <- 3^k * 5^(5 - k)
    }
  }
  expect_equal(sum(weights), 8^5 * factorial(5))
  # Find a draw of the compiled routine for every start and ordered
  # sequence of switches. Never use simulated frequencies as weights.
  set.seed(938)
  B <- 131072L
  expected <- matrix(0L, 5, B)
  keys <- character(B)
  repeated <- rejected <- FALSE
  for (b in seq_len(B)) {
    x <- reference(5)
    expected[, b] <- x$z
    keys[b] <- key(x$initial, x$chosen)
    repeated <- repeated || x$repeat_hit
    rejected <- rejected || x$ineligible
    if (b %% 4096 == 0 && all(paths %in% keys[seq_len(b)])) {
      break
    }
  }
  after <- .GlobalEnv$.Random.seed
  expect_true(repeated && rejected)
  index <- match(paths, keys[seq_len(b)])
  expect_false(anyNA(index))
  expect_identical(expected[, index], final)
  for (m in 2:3) {
    actual <- expected[, seq_len(b)]
    if (m == 3) {
      actual <- 1L - actual
    }
    if (!reference_only) {
      set.seed(938)
      draw <- complete_randomization_batches(5, m, b, b, "integer", "cpp_auto")
      labels <- draw()
      expect_identical(labels, actual)
      expect_identical(.GlobalEnv$.Random.seed, after)
      actual <- labels
    }
    sets <- actual[, index]
    masks <- drop(crossprod(2^(0:4), sets))
    expect_setequal(masks, combn(2^(0:4), m, sum))
    expect_true(all(tapply(weights, masks, sum) == sum(weights) / 10))
    # With ranks 1:5, two pairs tie at six and two triples at nine.
    s <- drop(crossprod(1:5, sets))
    obs <- 3 * m
    expect_equal(sum(weights[s == obs]) / sum(weights), 2/10)
    expect_equal(sum(weights[s >= obs]) / sum(weights), 6/10)
    expect_equal(sum(weights[s <= obs]) / sum(weights), 6/10)
  }
})

test_that("both arms use the same minority set across word and batch boundaries", {
  # In 65 units the last word has just five valid positions. In 10,000
  # units a scoring call of 101 draws also crosses the interrupt check at 100.
  for (n in c(60L, 65L, 100L, 10000L)) {
    B <- if (n == 10000L) { 101L } else { 13L }
    set.seed(939)
    minority <- replicate(B, { reference(n)$z })
    after <- .GlobalEnv$.Random.seed
    expect_true(all(colSums(minority) == 2 * n / 5))
    if (!reference_only) {
      for (m in c(2, 3) * n / 5) {
        expected <- if (2 * m < n) { minority } else { 1L - minority }
        set.seed(939)
        draw <- complete_randomization_batches(n, m, B, B, "integer", "cpp_auto")
        expect_identical(cbind(draw(7), draw()), expected)
        expect_null(draw())
        expect_identical(.GlobalEnv$.Random.seed, after)
        y <- cbind(rank = seq_len(n), signed = seq_len(n) %% 5 - 2)
        z <- as.integer(seq_len(n) <= m)
        set.seed(939)
        expect_identical(sample_rank_sums(y, z, B, sampler = "cpp_auto"),
                         crossprod(expected, y))
        expect_identical(.GlobalEnv$.Random.seed, after)
      }
    }
  }
})

test_that("each interleaved stratum gets fresh draws in the original row order", {
  widths <- c(65L, 65L, 2L, 100L, 100L, 100L, 1L, 2L)
  counts <- c(26L, 26L, 1L, 60L, 39L, 61L, 1L, 0L)
  rows <- order(sequence(widths), decreasing = TRUE)
  block <- rep(seq_along(widths), widths)[rows]
  z <- as.integer(sequence(widths)[rows] <= counts[block])
  set.seed(940)
  before <- .GlobalEnv$.Random.seed
  expected <- matrix(0, length(z), 17)
  for (j in 1:17) {
    second <- (sample.int(2^30, 1, replace = TRUE) - 1L) %% 2L
    expected[block == 3, j] <- c(1L - second, second)
    expected[block == 1, j] <- reference(65)$z
    expected[block == 2, j] <- reference(65)$z
    expected[block == 4, j] <- 1L - reference(100)$z
    # 39% and 61% still use the partial shuffle in the private build.
    expected[block == 5, j] <- 1:100 %in% sample.int(100, 39)
    expected[block == 6, j] <- !(1:100 %in% sample.int(100, 39))
    expected[block == 7, j] <- 1
    if (j == 8) {
      early <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed
  expect_true(any(expected[block == 1, ] != expected[block == 2, ]))
  expect_equal(unname(rowsum(expected, block)), matrix(counts, length(counts), 17))
  if (!reference_only) {
    set.seed(940)
    draw <- blocked_randomization_batches(z, block, 17, 9, sampler = "cpp_auto")
    expect_identical(draw(0), matrix(numeric(), length(z), 0))
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_identical(draw(8), expected[, 1:8])
    expect_identical(.GlobalEnv$.Random.seed, early)
    expect_identical(draw(), expected[, 9:17])
    expect_identical(.GlobalEnv$.Random.seed, after)
    # Identity scores reveal every label, including swaps between ties.
    set.seed(940)
    scores <- diag(length(z))
    first <- sample_rank_sums(scores, z, 8, block, "cpp_auto")
    expect_identical(.GlobalEnv$.Random.seed, early)
    last <- sample_rank_sums(scores, z, 9, block, "cpp_auto")
    expect_identical(unname(rbind(first, last)), t(expected))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("ties survive direct scoring even when the grand total rounds", {
  set.seed(941)
  ends <- replicate(250, { reference(100)$z[c(1, 100)] })
  for (m in c(40, 60)) {
    y <- c(2^53 - m, rep(1, 98), -1)
    z <- as.integer(1:100 <= m)
    obs <- 2^53 - 1
    # The full total exceeds 2^53 by 57 or 37. Subtraction loses a tie.
    expect_identical(sum(y[z == 1]), obs)
    expect_false(sum(y) - sum(y[z == 0]) == obs)
    labels <- if (m == 40) { ends } else { 1L - ends }
    tied <- labels[1, ] == 1L & labels[2, ] == 0L
    expect_setequal(labels[1, ] + 2L * labels[2, ], 0:3)
    expected <- ifelse(labels[1, ] == 1L, obs, m) - 2 * labels[2, ]
    if (!reference_only) {
      set.seed(941)
      sums <- sample_rank_sums(cbind(up = y, down = -y), z, 250, sampler = "cpp_auto")
      expect_identical(sums, cbind(up = expected, down = -expected))
      p <- (1 + sum(tied)) / 251
      expect_identical((1 + sum(sums[, "up"] >= obs)) / 251, p)
      expect_identical((1 + sum(sums[, "down"] <= -obs)) / 251, p)
    }
  }
})
