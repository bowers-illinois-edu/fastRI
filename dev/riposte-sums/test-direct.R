# Run in a fresh process with an isolated fastRI and riposte installation.
# RIPOSTE_EXACT_HELPER names a frozen copy of riposte's helper-exact.R.
# That file supplies the exact input scores and an independent matrix
# calculation. fastRI should do no rounding or scoring of outcomes.
library(testthat)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/direct.R")

test_that("all six signed sums agree on each draw and its ties", {
  # Two interleaved blocks. In the first data set four equal values
  # force Huber's fallback for a zero median absolute deviation.
  block <- factor(rep(c("b", "a"), 6))
  z <- rep(c(1, 0, 0, 1), 3)
  recorded <- c(0, -7, 0, -4, 0, 1, 0, 1, 3, 6, 9, 21)
  set.seed(37)
  continuous <- rnorm(12)
  outcomes <- list(exact_decimals(recorded / 10, 1), exact_read15(continuous),
                   gmp::as.bigq(continuous))
  for (y in outcomes) {
    scores <- exact_scores_all(y, block)
    expect_identical(names(scores), names(riposte::riposte_reps_default()))
    set.seed(615)
    draw <- blocked_randomization_batches(z, block, 81, 40, sampler = "cpp")
    G <- cbind(z, draw(), draw(), draw(), deparse.level = 0)
    after <- .GlobalEnv$.Random.seed
    reference <- lapply(scores, exact_sums, G = G)
    set.seed(615)
    sums <- direct_exact_sums(scores, z, block, 81)
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_identical(names(sums), names(scores))
    for (name in names(scores)) {
      x <- sums[[name]]
      expect_true(inherits(x, "bigq"))
      expect_length(x, ncol(G))
      expect_true(all(x == reference[[name]]), info = name)
    }
    # Compare every row. A wrong tie on an unobserved assignment can
    # change a combined p-value even when every observed share agrees.
    for (alt in c("two.sided", "greater", "less")) {
      for (rule in c("midp", "randomization")) {
        expected <- vapply(reference, exact_pvalues, numeric(ncol(G)),
                           alternative = alt, rule = rule)
        expect_identical(exact_shares(sums, alt, rule), expected)
      }
    }
  }
})

test_that("a cent still separates two sums when one gift is a billion dollars", {
  # Treat the two highest outcomes. The current tolerance near half
  # a billion dollars is about $7.45. Here the three sums including
  # the gift differ by one or two cents. Only ranks 3 and 4 reach
  # the observed sum. With two sides, ranks 1 and 2 tie them.
  cents <- c(1e11, 1, 2, 0)
  block <- rep(1, 4)
  z <- c(1, 0, 1, 0)
  scores <- exact_scores_all(gmp::as.bigq(cents, 100), block)
  set.seed(45)
  sums <- direct_exact_sums(scores, z, block, 1000)
  set.seed(45)
  draw <- complete_randomization_batches(4, 2, 1000, sampler = "cpp")
  G <- cbind(z, draw(), deparse.level = 0)
  # Twice the centered sum in cents is an integer even if the
  # block mean is a fraction of a cent.
  twice <- 2 * drop(crossprod(G, cents)) - sum(cents)
  expect_equal(length(unique(twice)), 6L)
  expect_true(all(sums$raw * 200 == gmp::as.bigq(twice)))
  # Selecting the named raw column keeps its name on the scalar.
  upper <- c(raw = mean(twice >= twice[1]))
  both <- c(raw = mean(abs(twice) >= abs(twice[1])))
  expect_equal(exact_shares(sums, "greater", "randomization")[1, "raw"],
               upper, tolerance = 0)
  expect_equal(exact_shares(sums, "two.sided", "randomization")[1, "raw"],
               both, tolerance = 0)
  expect_equal(exact_shares(sums, "two.sided", "midp")[1, "raw"],
               both / 2, tolerance = 0)
})

test_that("the six component p-values and their combination survive a change of units", {
  # These blocks have different sizes, treated counts and Huber scales.
  # On this design there are only 4 * 15 assignments. Repetition is
  # unavoidable. The first row represents the observed assignment.
  block <- rep(1:2, c(4, 6))
  z <- c(1, 0, 0, 0, 0, 1, 1, 0, 0, 0)
  y <- c(3, 4, 5, 40, 3, 7, 18, 9, 12, 22)
  set.seed(51)
  G <- cbind(z, blocked_randomization_batches(z, block, 1000, sampler = "cpp")(),
             deparse.level = 0)
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  reference <- lapply(scores, exact_sums, G = G)
  # No quadratic component here. This check isolates the role of ties
  # in the six sums before a downstream package adds other statistics.
  expected <- vapply(reference, exact_pvalues, numeric(ncol(G)))
  minima <- apply(expected, 1, min)
  combined <- mean(minima <= minima[1])
  for (den in c(1, 100, 2^30)) {
    set.seed(51)
    sums <- direct_exact_sums(exact_scores_all(gmp::as.bigq(y, den), block),
                              z, block, 1000)
    actual <- exact_shares(sums, "two.sided", "midp")
    expect_identical(actual, expected)
    smallest <- apply(actual, 1, min)
    expect_equal(mean(smallest <= smallest[1]), combined, tolerance = 0)
  }
})

test_that("a constant block and complementary draws retain their ties", {
  # All six ways to treat two of four are equally likely. The fixed
  # block contributes zero to each centered sum.
  block <- rep(1:2, c(4, 3))
  z <- c(1, 1, 0, 0, 1, 1, 1)
  scores <- exact_scores_all(exact_decimals(c(0.1, 0.2, 0.3, 0.4, 7, 7, 7), 1), block)
  set.seed(191)
  draw <- blocked_randomization_batches(z, block, 100, sampler = "cpp")
  G <- cbind(z, draw(), deparse.level = 0)
  set.seed(191)
  sums <- direct_exact_sums(scores, z, block, 100)
  # 0.1 + 0.4 and 0.2 + 0.3 both equal the expected sum, 0.5.
  zero <- G[1, ] + G[4, ] != 1
  expect_true(any(zero))
  expect_identical(as.logical(sums$raw == 0), zero)
  code <- drop(crossprod(2^(0:3), G[1:4, ]))
  partner <- match(15 - code, code)
  expect_false(anyNA(partner))
  for (x in sums) {
    expect_true(all(x == -x[partner]))
  }
  p <- exact_shares(sums, "two.sided", "midp")
  expect_identical(p, p[partner, , drop = FALSE])
})

test_that("converting the reconstructed sums to doubles would create a false tie", {
  block <- rep(1, 4)
  z <- c(1, 0, 1, 0)
  scores <- exact_scores_all(gmp::as.bigq(c(2^56, 1, 2, -4)), block)
  set.seed(181)
  G <- cbind(z, complete_randomization_batches(4, 2, 100, sampler = "cpp")(),
             deparse.level = 0)
  # Pairs 13 and 12 have centered sums 2^55 + 2.5 and 2^55 + 1.5.
  # R stores both as 2^55. The first pair alone reaches the higher sum.
  lower <- which(G[1, ] == 1 & G[2, ] == 1)
  expect_gt(length(lower), 0)
  set.seed(181)
  sums <- direct_exact_sums(scores, z, block, 100)
  expect_true(all(sums$raw[1] - sums$raw[lower] == 1))
  p <- exact_shares(sums, "greater", "randomization")[, "raw"]
  expect_equal(p[1], mean(G[1, ] == 1 & G[3, ] == 1), tolerance = 0)
  expect_true(all(p[lower] > p[1]))
})

test_that("different Huber scales can require more than 53 bits", {
  # Within each block the median is 1/2 and the median absolute
  # deviation is p/2. Thus the inner two Huber scores have magnitude
  # 1/(1.4826*p). A common denominator must contain all six primes.
  primes <- c(1009, 1013, 1019, 1021, 1031, 1033)
  y <- unlist(lapply(primes, function(p) { c(1 - p, 0, 1, p) }))
  block <- rep(seq_along(primes), each = 4)
  z <- rep(c(1, 1, 0, 0), length(primes))
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  set.seed(45)
  G <- cbind(z, blocked_randomization_batches(z, block, 100, sampler = "cpp")(),
             deparse.level = 0)
  set.seed(45)
  sums <- direct_exact_sums(scores, z, block, 100)
  expect_true(all(sums$huber == exact_sums(scores$huber, G)))
})

test_that("a large balanced draw ties its complement on all six components", {
  # Repeat each of four outcomes 5,000 times. The centered midranks
  # scale by 5,000. Each distance to a different outcome occurs 5,000
  # times and we divide the sum by 19,999 instead of 3. This avoids
  # computing all pairwise distances in riposte's small test helper.
  copies <- 5000L
  n <- 4L * copies
  four <- exact_block_scores(gmp::as.bigq(c(0, 1, 4, 30)))
  ratio <- gmp::as.bigq(3L * copies, n - 1L)
  four$rank <- four$rank * copies
  four$mean_dist <- four$mean_dist * ratio
  four$mean_rank_dist <- four$mean_rank_dist * ratio * copies
  scores <- lapply(four, function(x) { (x - sum(x) / 4)[rep(1:4, copies)] })
  # Set the observed assignment to the complement of the first draw.
  # Its treatment count is unchanged, so resetting the seed reproduces it.
  set.seed(608)
  draws <- complete_randomization_batches(n, n / 2, 9, sampler = "cpp")()
  z <- 1 - draws[, 1]
  counts <- rowsum(cbind(z, draws), rep(1:4, copies))
  set.seed(608)
  sums <- direct_exact_sums(scores, z, rep(1, n), 9)
  for (name in names(four)) {
    x <- sums[[name]]
    expect_length(x, ncol(counts))
    centered <- four[[name]] - sum(four[[name]]) / 4
    expect_true(all(x == exact_sums(centered, counts)), info = name)
    expect_true(x[1] == -x[2])
  }
  p <- exact_shares(sums, "two.sided", "randomization")
  expect_identical(p[1, ], p[2, ])
})
