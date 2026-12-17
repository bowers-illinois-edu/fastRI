# Run alongside test-joint.R against the frozen riposte functions.
# These tests isolate the two steps we timed in docs/quadratic-timing.md.
library(testthat)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/joint.R")

test_that("the null covariance agrees with all 18 permitted assignments", {
  # Treat one of three in a, two of four in b, everyone in c and
  # nobody in d. Interleave the blocks and change their factor order.
  block <- factor(c("a", "b", "c", "b", "d", "a", "b", "c", "d", "a", "b"),
                  levels = c("d", "b", "a", "c"))
  y <- c(1, -5, 100, 0, -10, 2, 0, 300, 10, 8, 11)
  scores <- exact_scores_all(gmp::as.bigq(y, 10), block)
  a <- which(block == "a")
  b <- combn(which(block == "b"), 2)
  fixed <- which(block == "c")
  G <- vapply(seq_len(18), function(j) {
    treated <- c(a[1 + (j - 1) %% 3], b[, ceiling(j / 3)], fixed)
    as.numeric(seq_along(y) %in% treated)
  }, numeric(length(y)))
  stopifnot(ncol(unique(G, MARGIN = 2)) == 18)
  # The scores are centered in each block. Average the products of
  # the exact treated sums over the population of assignments.
  totals <- lapply(scores, exact_sums, G = G)
  actual <- cpp_covariance(scores, G[, 1], block)
  expect_equal(dim(actual), c(6, 6))
  for (j in seq_along(scores)) {
    expect_true(sum(totals[[j]]) == 0)
    for (k in seq_along(scores)) {
      expected <- sum(totals[[j]] * totals[[k]]) / 18
      expect_true(actual[j, k] == expected, info = paste(names(scores)[c(j, k)], collapse = "/"))
    }
  }
  # Holding block counts fixed must leave the covariance unchanged.
  expect_true(all(cpp_covariance(scores, G[, 18], block) == actual))
})

test_that("large products cancel without creating or destroying ties", {
  # For two retained sums x and y, use Q = N*(x-y)^2 + x^2.
  # At (1,1) the three large terms cancel down to one. At (0,1)
  # and (1,0) the values are N and N+1. They must stay distinct.
  # Weights follow the lower triangle by columns, with the off-diagonal
  # coefficient already doubled, just as in joint_quadratic().
  N <- gmp::as.bigz(2)^4600
  x <- gmp::as.bigz(c(1, -1, 0, 1, 0, 1))
  y <- gmp::as.bigz(c(1, -1, 1, 0, 0, -1))
  q <- cpp_quadratic(list(x, y), c(N + 1, -2 * N, N))
  expected <- c(gmp::as.bigz(c(1, 1)), N, N + 1, gmp::as.bigz(0), 4 * N + 1)
  expect_true(inherits(q, "bigz"))
  expect_length(q, 6L)
  expect_true(all(q == expected))
  # For either of the first two rows three values are larger and
  # two tie. The two tie conventions therefore give 4/6 and 5/6.
  expect_equal(draft$riposte_exact_p(q, "midp")[1], 4/6, tolerance = 0)
  expect_equal(draft$riposte_exact_p(q, "randomization")[1], 5/6, tolerance = 0)
})

test_that("all cross-products use the right scores when one to six survive", {
  # Q = sum(x_j^2) + (sum(j*x_j))^2. Each weight can be generated
  # separately. Compute the expected result without cross-products.
  values <- lapply(1:6, function(j) {
    gmp::as.bigz(c(j, -j, 0, j - 3, 7 - j)) * gmp::as.bigz(2)^(13 * j)
  })
  # Converting these inputs to doubles would lose the difference of one.
  high <- gmp::as.bigz(2)^80
  values[[1]] <- c(high, high + 1, -high, -high - 1, gmp::as.bigz(0))
  for (k in 1:6) {
    x <- values[seq_len(k)]
    w <- diag(k) + tcrossprod(seq_len(k))
    w[lower.tri(w)] <- 2 * w[lower.tri(w)]
    weights <- gmp::as.bigz(w[lower.tri(w, diag = TRUE)])
    linear <- Reduce("+", Map(function(v, j) { v * j }, x, seq_len(k)))
    expected <- Reduce("+", lapply(x, function(v) { v * v })) + linear * linear
    q <- cpp_quadratic(x, weights)
    expect_length(q, 5L)
    expect_true(all(q == expected), info = paste("retained", k))
  }
})

versions <- list(c(FALSE, FALSE), c(TRUE, FALSE), c(FALSE, TRUE), c(TRUE, TRUE))

test_that("each timing version calls the intended C++ functions", {
  # If both switches were ignored, comparing results alone would pass.
  # Count calls only in a private copy of the functions under test.
  run <- new.env(parent = globalenv())
  sys.source("dev/riposte-sums/joint.R", envir = run)
  covariance <- get("cpp_covariance", envir = run)
  quadratic <- get("cpp_quadratic", envir = run)
  run$cpp_covariance <- function(...) {
    run$cov_calls <- run$cov_calls + 1L
    covariance(...)
  }
  run$cpp_quadratic <- function(...) {
    run$eval_calls <- run$eval_calls + 1L
    quadratic(...)
  }
  for (use in versions) {
    run$cov_calls <- run$eval_calls <- 0L
    set.seed(901)
    run$joint_minp(1:4, c(0, 1, 0, 0), factor(rep(1, 4)), 17L,
                   cpp_cov = use[1], cpp_eval = use[2])
    expect_identical(c(run$cov_calls, run$eval_calls), as.integer(use))
  }
})

check_versions <- function(y, z, block, rule, kept) {
  # test-joint.R separately checks the R reference against exact
  # assignment matrices. Compare every draw, including repeated ones.
  set.seed(901)
  ref <- joint_minp(y, z, block, 257L, rule = rule, cpp_cov = FALSE, cpp_eval = FALSE)
  after <- .GlobalEnv$.Random.seed
  expect_identical(ref$kept, kept)
  expect_equal(ncol(ref$components), 7L)
  for (use in versions[-1]) {
    set.seed(901)
    out <- joint_minp(y, z, block, 257L, rule = rule,
                      cpp_cov = use[1], cpp_eval = use[2])
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_identical(out$kept, kept)
    expect_identical(out$sums, ref$sums)
    expect_length(out$quadratic$num, 258L)
    expect_true(all(out$quadratic$num == ref$quadratic$num))
    expect_length(out$quadratic$den, 1L)
    expect_true(out$quadratic$den == ref$quadratic$den)
    expect_identical(out$components, ref$components)
    expect_identical(out$combined, ref$combined)
    expect_identical(out$p.value, ref$p.value)
  }
}

test_that("changing either calculation preserves the full test", {
  block <- factor(rep(1:3, 12))
  z <- rep(c(1, 0, 1, 0, 1, 0), 6)
  set.seed(101)
  y <- rnorm(length(z))
  for (rule in c("midp", "randomization")) {
    check_versions(y, z, block, rule,
                   c("raw", "rank", "mean_dist", "mean_rank_dist", "max_dist", "huber"))
    # Rank is redundant. The quadratic needs columns one and three.
    check_versions(1:4, c(0, 1, 0, 0), factor(rep(1, 4)), rule, c("raw", "mean_dist"))
  }
  # On either side of riposte's cutoff the fraction of rank variance
  # left after including the raw sum is 1/(a^2 + 1).
  for (a in c(8191, 8192)) {
    y <- as.vector(rbind(rep(0, 4), a + c(-1, -1, 1, 1)))
    kept <- if (a == 8191) { c("raw", "rank") } else { "raw" }
    check_versions(y, rep(1:0, 4), factor(rep(1:4, each = 2)), "midp", kept)
  }
})

test_that("scores excluded from the quadratic still enter the minimum", {
  # Enumerate one treated unit. Put the observed middle outcome first.
  # Its mean rank distance gives mid-p 1/6. Only the highest outcome
  # also reaches 1/6 (via raw), so the combined p-value is 2/3.
  y <- c(0, 1, 3)
  block <- factor(rep(1, 3))
  G <- diag(3)[, c(2, 1, 3)]
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  sums <- lapply(scores, function(score) {
    total <- exact_sums(score, G = G)
    den <- common_denominator(gmp::denominator(total))
    list(num = integer_scores(total, den), den = den)
  })
  for (use in versions) {
    out <- joint_combine(sums, scores, G[, 1], block, rule = "midp",
                         cpp_cov = use[1], cpp_eval = use[2])
    expect_identical(out$kept, c("raw", "rank"))
    expect_equal(unname(out$components[1, "mean_rank_dist"]), 1/6, tolerance = 0)
    expect_equal(unname(out$components[3, "raw"]), 1/6, tolerance = 0)
    expect_equal(out$p.value, 2/3, tolerance = 0)
  }
})
