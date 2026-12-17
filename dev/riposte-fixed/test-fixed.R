# Run in the isolated library with riposte c6199d6 and fastRI ca7752a.
# Both alternatives use exactly the same cpp_smaller assignments.
library(testthat)
library(fastRI)
library(riposte)
source("compare.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Enumerate comparisons directly. A repeated assignment contributes again.
tail_share <- function(v, mid) {
  vapply(seq_along(v), function(j) {
    (sum(v > v[j]) + (if (mid) { 0.5 } else { 1 }) * sum(v == v[j])) / length(v)
  }, numeric(1))
}

test_that("six signed sums and the quadratic give the same test on the same draws", {
  # Include decimal ties, one pair, a control minority, a fixed stratum
  # and distinct block sizes. Choose the observed assignment separately.
  for (mixed in c(FALSE, TRUE)) {
    y <- c(0.1, 0.2, 0.3, 0.4, 0.4, 0.6, 0.8, 0.9, 1.2, 2, 2, 3, 4, 7)
    block <- if (mixed) {
      factor(c(1, 2, 3, 1, 2, 3, 5, 2, 3, 4, 4, 2, 3, 3))
    } else {
      factor(rep(1, length(y)))
    }
    z <- c(1, 1, 0, 0, 1, 0, 0, 1, 1, 1, 1, 0, 0, 1)
    if (mixed) {
      # Reassign the first row of block 4 to control for a matched pair.
      z[10] <- 0
    }
    # Use the first column for the observed sum exactly once. The draw
    # count leaves a partial batch. Compare actual signed sums
    # with a direct sum of fractions over the treated people.
    B <- 103L
    seed <- 142
    set.seed(seed)
    draw <- blocked_randomization_batches(z, block, B, 50, "integer", "cpp_smaller")
    G <- cbind(z, draw(), draw(), draw())
    after <- .Random.seed
    expect_null(draw())
    qy <- riposte:::riposte_exact_outcomes(y, 2L)
    scores <- riposte:::riposte_exact_scores(qy$value, qy$stored, block)
    expect_identical(names(scores), c("raw", "rank", "mean_dist", "mean_rank_dist",
                                      "max_dist", "huber"))
    exact <- lapply(scores, function(s) {
      do.call(c, lapply(seq_len(ncol(G)), function(j) {
        sum(s[which(G[, j] == 1)])
      }))
    })
    ref <- riposte:::riposte_exact_design_sums(scores, z, block, B, G)$sums
    covariance <- riposte:::riposte_exact_cov(scores, block, z)
    q <- riposte:::riposte_exact_q(ref, covariance)
    values <- c(lapply(exact, abs), list(quadratic = q$num))
    for (rule in c("midp", "randomization")) {
      P <- vapply(values, tail_share, numeric(B + 1L), mid = rule == "midp")
      minima <- apply(P, 1, min)
      p <- mean(minima <= minima[1])
      reference <- riposte:::riposte_minp(scores, z, block, draws = G,
                                           pvalue = rule, quadratic = TRUE)
      expect_equal(reference$p.value, p, tolerance = 0)
      for (method in c("labels", "sums")) {
        set.seed(seed)
        ans <- compare_test(y, z, block, B, method, decimals = 2L, rule = rule,
                            batch = 17L)
        expect_identical(.Random.seed, after)
        expect_identical(names(ans$sums), names(scores))
        for (name in names(scores)) {
          got <- ans$sums[[name]]
          expect_equal(length(got$num), B + 1L)
          expect_true(all(gmp::as.bigq(got$num, got$den) == exact[[name]]))
        }
        expect_identical(ans$q$kept, q$kept)
        expect_true(all(ans$q$num * q$den == q$num * ans$q$den))
        # Compare probabilities before taking logs.
        expect_identical(unname(ans$components), unname(P))
        expect_identical(colnames(ans$components), names(values))
        expect_equal(ans$p.value, p, tolerance = 0)
      }
    }
  }
})

test_that("we preserve ties across batches and large signed integer pieces", {
  # Only two possible sums. Repeated assignments and complementary draws
  # must all tie for the two-sided test. The first row is observed.
  y <- c(-1e18, 1e18)
  for (method in c("labels", "sums")) {
    set.seed(98)
    a <- compare_test(y, 1:0, factor(c(1, 1)), 100L, method, batch = 7)
    expect_equal(length(unique(as.character(a$sums$raw$num))), 2)
    expect_identical(a$q$kept, 1L)
    expect_equal(length(a$q$num), 101)
    expect_true(all(a$q$num == a$q$den))
    expect_true(all(a$components == 0.5))
    expect_equal(a$p.value, 1)
  }
})

test_that("no loss of small differences beside a large treated sum", {
  y <- c(1, 2, 3, 1e18, 1e18, 3e18)
  z <- c(1, 0, 0, 1, 0, 0)
  block <- factor(rep(1, 6))
  set.seed(57)
  a <- compare_test(y, z, block, 150L, "sums", batch = 11L)
  set.seed(57)
  G <- cbind(z, complete_randomization_batches(6, 2, 150, 150, "integer", "cpp_smaller")())
  raw <- a$sums$raw
  # The recorded sums for outcomes 1 and 2 paired with 1e18 differ by 1.
  low <- G[1, ] == 1 & G[4, ] == 1
  high <- G[2, ] == 1 & G[4, ] == 1
  expect_true(any(low) && any(high))
  expect_true(all(raw$num[low] == raw$num[1]))
  expect_true(all(raw$num[high] == raw$num[1] + raw$den))
})
test_that("we recover every treated set when ties could conceal a changed draw", {
  # Encode 32 treatment indicators per additional column. Include the
  # observed assignment first. Keep the extra columns out of timings.
  sizes <- c(2, 5, 7, 60, 70, 356)
  treated <- c(1, 2, 4, 30, 63, 5)
  block <- factor(rep(seq_along(sizes), sizes)[order(sequence(sizes))])
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
  set.seed(97)
  draw <- blocked_randomization_batches(z, block, 103, 51, "integer", "cpp_smaller")
  G <- cbind(z, draw(), draw(), draw())
  after <- .Random.seed
  for (method in c("labels", "sums")) {
    set.seed(97)
    ans <- compare_test(seq_along(z) %% 19, z, block, 103, method, batch = 17, audit = TRUE)
    expect_identical(.Random.seed, after)
    expect_equal(ans$max_batch, 17)
    for (i in seq_along(z)) {
      code <- ans$audit[, 1 + (i - 1) %/% 32]
      expect_equal(unname(floor(code / 2^((i - 1) %% 32)) %% 2), unname(G[i, ]))
    }
  }
})
