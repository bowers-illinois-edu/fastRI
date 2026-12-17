library(testthat)
library(fastRI)
source("worker.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("the timing worker reproduces the intended partial shuffle and inclusive tail", {
  # Use an independent R draw for every assignment. A mistaken choice
  # of arm can give the right treatment count and the wrong seeded labels.
  for (n in c(57, 100, 820, 2049, 10000)) {
    for (k in c(1, (n - 1) %/% 2)) {
      set.seed(730)
      selected <- replicate(213, { as.integer(seq_len(n) %in% sample.int(n, k)) })
      after <- .Random.seed
      for (m in c(k, n - k)) {
        z <- if (m == k) { selected } else { 1L - selected }
        study <- make_study(n, m)
        set.seed(63)
        score <- 2 * rank(sample.int(11, n, replace = TRUE))
        expect_identical(study$score, score)
        expect_equal(study$z, as.integer(seq_len(n) <= m))
        expected <- as.vector(crossprod(score, z))
        observed <- sum(score[seq_len(m)])
        for (task in c("test", "labels")) {
          set.seed(730)
          ans <- measure(study, 213, task)
          expect_identical(.Random.seed, after)
          expect_equal(ans$draws, 213)
          if (task == "test") {
            expect_identical(ans$sums, expected)
            expect_equal(ans$ties, sum(expected == observed))
            expect_equal(ans$p, (1 + sum(expected >= observed)) / 214)
          } else {
            expect_null(ans$sums)
          }
        }
        set.seed(730)
        replay <- verify(study, 213)
        expect_identical(.Random.seed, after)
        expect_identical(replay$sums, expected)
        expect_equal(replay$draws, 213)
        # Hash each ordered batch exactly as returned, including the
        # last short batch. Comparing only sums can conceal transpositions.
        hashes <- vapply(list(1:100, 101:200, 201:213), function(j) {
          digest::digest(z[, j, drop = FALSE], algo = "xxhash64", serializeVersion = 2)
        }, character(1))
        expect_identical(replay$labels, digest::digest(hashes, algo = "sha256",
                                                     serializeVersion = 2))
      }
    }
  }
})

test_that("every assignment tied with the observation belongs in the upper tail", {
  a <- make_study(100, 90)
  a$score[] <- 2
  set.seed(880)
  result <- measure(a, 101, "test")
  expect_equal(result$ties, 101)
  expect_equal(result$hits, 101)
  expect_equal(result$p, 1)
})
