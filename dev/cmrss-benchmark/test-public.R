# Standalone integration tests on Koelsch. No package namespace changes.
library(testthat)
source("dev/cmrss-benchmark/public.R")

methods_used <- lapply(c(2, 6, 10, 30), function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})

test_that("direct sums preserve every CMRSS statistic for unequal arm sizes", {
  # With 64 units the largest s = 30 score exceeds 2^53.
  # The four scores share assignments. Each carries its own digits.
  expect_gt(ncol(CMRSS:::whole_rank_score(64, methods_used[[4]])), 1L)
  for (m in c(24L, 40L)) {
    set.seed(901)
    draw <- fastRI::complete_randomization_batches(64, m, 1001, batch_size = 1001,
                                                    sampler = "cpp")
    Z <- draw()
    after <- .Random.seed
    ref <- CMRSS:::null_stats_cre(64, m, methods_used, 1001, Z.perm = Z)
    for (engine in c("matrix", "direct")) {
      set.seed(901)
      got <- public_null(64, m, methods_used, 1001, engine = engine)
      # Includes ordered sums, the sort order, sorted sums and scores.
      expect_identical(got, ref)
      expect_identical(.Random.seed, after)
    }
  }
})

check_analysis <- function(treated, quantile, k) {
  y <- 1:64
  z <- as.numeric(y %in% treated)
  B <- 1001L
  set.seed(902)
  counts <- rep(c(length(treated), 64L - length(treated)), 2L)
  assignments <- lapply(counts, function(m) {
    draw <- fastRI::complete_randomization_batches(64, m, B, batch_size = B, sampler = "cpp")
    draw()
  })
  after <- .Random.seed

  # Give unmodified CMRSS each matrix separately. Its set = "all"
  # option would complement a supplied matrix instead of drawing afresh.
  # For set = "all" CMRSS counts k among all 64 units on each side.
  side <- function(treatment, outcome, Z) {
    CMRSS::comb_p_val_cre(treatment, outcome, k, 0, methods_used,
                          nperm = B, Z.perm = Z)
  }
  p1 <- side(z, y, assignments[[1]])
  p2 <- side(1 - z, -y, assignments[[2]])
  expected_p <- min(1, 2 * min(p1, p2))
  if (quantile == 1) {
    expect_gt(expected_p, 0)
    expect_lt(expected_p, 1)
  }

  # CMRSS allocates half of alpha to each group. Compare every lower
  # limit, including any unbounded ones, after pooling the two groups.
  lower <- function(treatment, outcome, Z) {
    CMRSS::com_conf_quant_larger_cre(treatment, outcome, methods_used,
      nperm = B, set = "treat", Z.perm = Z, alpha = 0.025, tol = 0.01)
  }
  expected <- sort(c(lower(z, y, assignments[[3]]),
                     lower(1 - z, -y, assignments[[4]])))
  expect_length(expected, 64L)
  expect_true(any(is.finite(expected)))
  for (engine in c("matrix", "direct")) {
    set.seed(902)
    out <- public_analysis(data.frame(y, z), B, engine, quantile = quantile)
    expect_identical(.Random.seed, after)
    expect_equal(out$counts, counts)
    # Doubling the smaller p-value can hide an error in the larger one.
    expect_equal(out$side_p, c(p1, p2), tolerance = 0)
    expect_equal(out$fit$test$k, k)
    expect_equal(out$fit$test$p.value, expected_p, tolerance = 0)
    expect_identical(out$fit$bounds$k, 1:64)
    expect_identical(out$fit$bounds$proportion, (1:64) / 64)
    expect_identical(out$fit$bounds$lower, expected)
  }
}

test_that("unequal arms use 24, 40, 24 and 40 treated units in order", {
  # Include the four highest ranks to exercise a nonzero upper tail.
  check_analysis(c(seq(2, 59, 3), 61:64), quantile = 1, k = 64)
})

test_that("the balanced design gives the same test and every lower limit", {
  # As in the timed runs, treat half the units and test the 95th percentile.
  # Here floor(0.95 * 64) = 60. Each arm has 32 units.
  check_analysis(c(seq(2, 48, 2), 57:64), quantile = 0.95, k = 60)
})

test_that("the timed versions actually call different public samplers", {
  # The timing adapter binds the public functions in its own environment.
  # Record the calls in a private copy without changing fastRI or CMRSS.
  scope <- new.env(parent = globalenv())
  sys.source("dev/cmrss-benchmark/public.R", envir = scope)
  expect_identical(scope$draw_sums, fastRI::sample_rank_sums)
  expect_identical(scope$draw_matrix, fastRI::complete_randomization_batches)
  scope$draw_sums <- function(scores, treatment, nperm, ...) {
    scope$direct <- c(scope$direct, nperm)
    fastRI::sample_rank_sums(scores, treatment, nperm, ...)
  }
  scope$draw_matrix <- function(n, m, nperm, ...) {
    scope$matrix_calls <- c(scope$matrix_calls, nperm)
    fastRI::complete_randomization_batches(n, m, nperm, ...)
  }
  data <- data.frame(y = 1:40, z = rep(1:0, 20))
  for (engine in c("native", "matrix", "direct")) {
    scope$direct <- scope$matrix_calls <- integer()
    set.seed(903)
    out <- scope$public_analysis(data, 101L, engine)
    four <- rep(101L, 4)
    expect_equal(scope$direct, if (engine == "direct") { four } else { integer() })
    expect_equal(scope$matrix_calls, if (engine == "matrix") { four } else { integer() })
    expect_equal(out$fit$test$k, 38)
    expect_equal(nrow(out$fit$bounds), 40)
    if (engine == "native") {
      after <- .Random.seed
      set.seed(903)
      fit <- CMRSS::cmrss(y ~ z, data = data, quantile = 0.95, c = 0, set = "all",
                          scores = "stephenson", s = c(2, 6, 10, 30), nperm = 101L)
      expect_identical(.Random.seed, after)
      expect_identical(out$fit$test, fit$test)
      expect_identical(out$fit$bounds, fit$bounds)
    }
  }
})
