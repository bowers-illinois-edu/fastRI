# Standalone tests for the proposed private copy of min_p_multiple_rank_sum().
# Both versions of the full analysis already reuse the endpoint values.
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/endpoints.R")
source("dev/cmrss-benchmark/shared-ranks.R")

scores <- lapply(2:5, function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
draws <- combn(8, 3, FUN = function(i) { as.numeric(1:8 %in% i) })

# Use private functions so that a fallback to the original one-ranking-
# per-score loop is counted too. Leave the CMRSS namespace unchanged.
observe_calls <- function(scope) {
  candidate <- shared_min_p
  environment(candidate) <- scope
  for (name in c("pval_cre", "whole_min_stat")) {
    fun <- get(name, envir = asNamespace("CMRSS"))
    environment(fun) <- scope
    scope[[name]] <- fun
  }
  scope$treated_ranks_under_hypothesis <- function(...) {
    ranks <- CMRSS:::treated_ranks_under_hypothesis(...)
    scope$seen <- c(scope$seen, list(ranks))
    ranks
  }
  scope$whole_share_at_least <- function(...) {
    p <- CMRSS:::whole_share_at_least(...)
    scope$tails <- c(scope$tails, p)
    p
  }
  candidate
}

test_that("each hypothesis needs one ranking and four distinct tail calculations", {
  # Enumerate all 56 assignments independently of CMRSS's scoring code.
  # A Stephenson score counts groups in which this rank is the largest.
  points <- vapply(2:5, function(s) { choose(0:7, s - 1) }, numeric(8))
  sums <- crossprod(draws, points)
  null <- CMRSS:::null_stats_cre(8, 3, scores, ncol(draws), Z.perm = draws)
  # Record ranks and all four p-values. Checking just the minimum could
  # miss a wrong answer for every score except the one that wins.
  scope <- new.env(parent = asNamespace("CMRSS"))
  candidate <- observe_calls(scope)
  check <- function(y, k, effect, expected) {
    z <- as.numeric(y %in% c(4, 7, 8))
    scope$seen <- list()
    scope$tails <- numeric()
    got <- candidate(z, y, k, effect, scores, nperm = ncol(draws),
                     stat.null.mult = null)
    expect_length(scope$seen, 1L)
    expect_equal(scope$seen[[1]], expected)
    observed <- colSums(points[expected, , drop = FALSE])
    ref <- vapply(1:4, function(j) {
      mean(sums[, j] >= observed[j])
    }, numeric(1))
    expect_equal(scope$tails, ref, tolerance = 0)
    expect_equal(got, min(ref), tolerance = 0)
  }
  # With k = 8 subtract 1 from each treated outcome. Controls 3 and 6
  # come first in the ties. At 1.01 the two treated units rank lower.
  check(1:8, 8, 1, c(4, 7, 8))
  check(1:8, 8, 1.01, c(3, 6, 8))
  # Reversing row order puts the treated units first in both ties.
  check(8:1, 8, 1, c(8, 6, 3))
  # With k = 7, move the highest treated outcome to the bottom. With
  # k = 6, move two there and break their tie in original row order.
  check(1:8, 8, 0, c(4, 7, 8))
  check(1:8, 7, 0, c(5, 8, 1))
  check(1:8, 6, 0, c(6, 1, 2))
})

test_that("the caller can still supply assignments or numeric null statistics", {
  z <- as.numeric(1:8 %in% c(4, 7, 8))
  # Passing the assignment matrix alone exercises construction of the
  # whole-number nulls inside the minimum-p calculation.
  compare <- function(null, methods, treatment = z, k = 7) {
    evaluate <- function(fun) {
      fun(treatment, 1:8, k, 0, methods, Z.perm = draws, nperm = ncol(draws),
          stat.null.mult = null)
    }
    got <- evaluate(shared_min_p)
    expect_identical(got, evaluate(CMRSS:::min_p_multiple_rank_sum))
    got
  }
  compare(NULL, scores)
  # CMRSS keeps a different tie rule for ordinary numeric nulls.
  # Put one draw just below the observed sum but inside that tolerance.
  ranks <- c(5, 8, 1)
  values <- CMRSS::rank_score(8, scores[[1]])
  observed <- sum(values[ranks])
  numeric_null <- matrix(observed - 1, nrow = 1, ncol = ncol(draws))
  numeric_null[1, 1:2] <- c(observed, observed - 1e-10)
  expect_equal(compare(numeric_null, scores[1]), 2 / 56, tolerance = 0)
  # For r = 3 we sum squared ranks. Of 56 triples, 19 reach
  # 5^2 + 8^2 + 1^2 = 90, while 28 reach the rank sum of 14.
  # Dropping the polynomial would therefore change the minimum.
  expect_equal(sum(crossprod(draws, (1:8)^2) >= 90), 19)
  expect_equal(sum(crossprod(draws, 1:8) >= 14), 28)
  mixed <- list(scores[[1]], list(name = "Polynomial", r = 3, scale = FALSE))
  null <- CMRSS:::null_stats_cre(8, 3, mixed, ncol(draws), Z.perm = draws)
  expect_true(CMRSS:::is_exact_null(null[[2]]))
  # With ranks 4, 5 and 6 the ordinary rank sum gives the smaller
  # p-value. This time dropping the Stephenson score would change it.
  other <- as.numeric(1:8 %in% 4:6)
  expect_equal(sum(crossprod(draws, 1:8) >= 15), 22)
  expect_equal(sum(crossprod(draws, (1:8)^2) >= 77), 28)
  for (idx in list(1:2, 2:1)) {
    expect_equal(compare(null[idx], mixed[idx]), 19 / 56, tolerance = 0)
    expect_equal(compare(null[idx], mixed[idx], other, 8), 22 / 56, tolerance = 0)
  }
})

test_that("the full analysis uses shared ranks for both tests and both sets of limits", {
  # Unequal arm sizes identify the two labelings. These scores include
  # s = 30, whose largest values occupy several whole-number columns.
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  data <- data.frame(y, z)
  set.seed(902)
  ref <- public_analysis(data, 1001L, "direct", quantile = 1, limits = endpoint_limits)
  state <- .Random.seed
  expect_gt(ref$fit$test$p.value, 0)
  expect_lt(ref$fit$test$p.value, 1)

  # The first two calls test k = 64. Smaller k occur only while finding
  # limits. Record them so bypassing the candidate cannot pass unnoticed.
  arms <- indices <- numeric()
  scope <- new.env(parent = asNamespace("CMRSS"))
  candidate <- observe_calls(scope)
  record <- function(Z, Y, k, c, methods.list, ...) {
    scope$seen <- list()
    scope$tails <- numeric()
    p <- candidate(Z, Y, k, c, methods.list, ...)
    # Check every call, including the large scores. Counting entry into
    # the function alone would miss a fallback to four rankings.
    stopifnot(length(scope$seen) == 1L, length(scope$tails) == 4L)
    arms <<- base::c(arms, sum(Z))
    indices <<- base::c(indices, k)
    p
  }
  # Keep the observer's environment when public_analysis rebinds watched.
  watched <- function(...) { NULL }
  body(watched) <- substitute(observe(...), list(observe = record))
  set.seed(902)
  got <- public_analysis(data, 1001L, "direct", quantile = 1,
                         limits = endpoint_limits, min_p = watched)
  expect_equal(head(indices, 2), c(64, 64))
  expect_equal(head(arms, 2), c(24, 40))
  expect_equal(unique(arms[indices < 64]), c(24, 40))
  expect_identical(got$counts, ref$counts)
  expect_identical(got$side_p, ref$side_p)
  expect_identical(got$fit$test, ref$fit$test)
  expect_identical(got$fit$bounds, ref$fit$bounds)
  expect_identical(.Random.seed, state)
})
