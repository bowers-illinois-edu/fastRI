# Standalone tests for the private CMRSS limit search. Only the order of
# the original treated outcomes is constant across hypotheses.
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/endpoints.R")
source("dev/cmrss-benchmark/whole-tail.R")
source("dev/cmrss-benchmark/joint-observed.R")
source("dev/cmrss-benchmark/treated-order.R")

methods_used <- lapply(2:5, function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
assignments <- combn(8, 3, FUN = function(i) { as.numeric(1:8 %in% i) })

test_that("a fixed original order still gives new ranks and tails for each hypothesis", {
  y <- c(9, 1, 5, 10, 4, 2, 7, 3)
  z <- as.numeric(1:8 %in% c(1, 4, 7))
  # The three treated outcomes are 9, 10 and 7 in row order.
  saved <- c(7L, 1L, 4L)
  null <- CMRSS:::null_stats_cre(8, 3, methods_used, 56, Z.perm = assignments)
  points <- vapply(2:5, function(s) { choose(0:7, s - 1) }, numeric(8))
  totals <- crossprod(assignments, points)
  scope <- new.env(parent = asNamespace("CMRSS"))
  candidate <- ordered_min_p
  environment(candidate) <- scope
  # Observe the ranks actually used to compute the sums. Check every
  # p-value since an error in three of them can leave the minimum intact.
  seen <- list()
  tails <- numeric()
  scope$joint_observed <- function(ranks, scores) {
    seen <<- c(seen, list(ranks))
    joint_observed(ranks, scores)
  }
  scope$whole_share_at_least <- function(stat.null, stat.min) {
    p <- cpp_share(stat.null, stat.min)
    tails <<- c(tails, p)
    p
  }
  check <- function(k, effect, ranks) {
    seen <<- list()
    tails <<- numeric()
    got <- candidate(z, y, k, effect, methods_used, nperm = 56,
                     stat.null.mult = null, ind.sort.treat = saved)
    expect_equal(seen, list(ranks))
    observed <- colSums(points[ranks, , drop = FALSE])
    reference <- colSums(sweep(totals, 2, observed, ">=")) / 56
    expect_equal(tails, reference, tolerance = 0)
    expect_identical(got, min(reference))
  }
  check(8, 0, c(7, 8, 6))
  # With k = 7, row 4 drops to rank 1. At effect 3, row 7 ties
  # control row 5 at 4 and ranks after it. At 3.01 it ranks before it.
  check(7, 0, c(8, 1, 7))
  check(7, 3, c(8, 1, 6))
  check(7, 3.01, c(8, 1, 5))
  # With k = 6, rows 1 and 4 take the bottom ranks in row order.
  check(6, 0, c(1, 2, 8))
})

test_that("all and selected limits sort once or accept a supplied order", {
  # For the 210 assignments in test-endpoints.R, we already know the
  # grid transitions at k = 9 and 10. Scramble rows within the treated
  # group so treating row order as outcome order would be incorrect.
  y <- c(1:6, 9, 7, 10, 8)
  z <- as.numeric(y > 6)
  saved <- c(8L, 10L, 7L, 9L)
  draws <- combn(10, 4, FUN = function(i) { as.numeric(1:10 %in% i) })
  methods <- methods_used[c(1, 3)]
  scope <- new.env(parent = asNamespace("CMRSS"))
  limits <- ordered_limits
  minimum <- ordered_min_p
  environment(limits) <- scope
  environment(minimum) <- scope
  scope$joint_observed <- joint_observed
  scope$whole_share_at_least <- cpp_share
  sorts <- 0L
  evaluated <- ranked <- numeric()
  scope$sort_treat <- function(Y, Z) {
    sorts <<- sorts + 1L
    CMRSS::sort_treat(Y, Z)
  }
  scope$min_p_multiple_rank_sum <- function(Z, Y, k, c, ...) {
    evaluated <<- base::c(evaluated, k)
    minimum(Z, Y, k, c, ...)
  }
  # Count calls from inside the rank function too. Forgetting to pass
  # the order would silently sort again and return the correct limits.
  rank_fun <- CMRSS:::treated_ranks_under_hypothesis
  environment(rank_fun) <- scope
  scope$treated_ranks_under_hypothesis <- function(Z, Y, k, c, ind.sort.treat = NULL) {
    stopifnot(identical(ind.sort.treat, saved))
    ranked <<- base::c(ranked, k)
    rank_fun(Z, Y, k, c, ind.sort.treat)
  }
  for (indices in list(NULL, c(10, 8, 9))) {
    for (precomputed in list(NULL, saved)) {
      sorts <- 0L
      evaluated <- ranked <- numeric()
      got <- limits(z, y, methods, k.vec = indices, Z.perm = draws, alpha = 0.1,
                    tol = 0.01, ind.sort.treat = precomputed)
      ref <- endpoint_limits(z, y, methods, k.vec = indices, Z.perm = draws,
                             alpha = 0.1, tol = 0.01)
      expect_identical(got, ref)
      expect_equal(tail(got, 3), c(-Inf, 2.01, 3.01))
      expect_equal(sorts, as.integer(is.null(precomputed)))
      expect_equal(unique(evaluated), if (is.null(indices)) { 10:6 } else { 10:8 })
      expect_identical(ranked, evaluated)
    }
  }
})

test_that("each labeling uses its own order for limits and leaves the test unchanged", {
  # Use the nonzero example with unequal arm sizes from test-joint-observed.R.
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  analyze <- function(limits, minimum) {
    set.seed(902)
    public_analysis(data.frame(y, z), 1001L, "direct", quantile = 1,
                    limits = limits, min_p = minimum, share = cpp_share,
                    observed = joint_observed)
  }
  ref <- analyze(endpoint_limits, joint_min_p)
  state <- .Random.seed
  expect_gt(ref$fit$test$p.value, 0)
  expect_lt(ref$fit$test$p.value, 1)

  # The two tests have no saved order. For the limits CMRSS uses
  # (Z,Y) and then (1-Z,-Y), so the second order runs backwards.
  calls <- ranked <- sorts <- numeric()
  record_sort <- function(Y, Z) {
    sorts <<- c(sorts, sum(Z))
    CMRSS::sort_treat(Y, Z)
  }
  rank_fun <- CMRSS:::treated_ranks_under_hypothesis
  scope <- new.env(parent = environment(rank_fun))
  scope$sort_treat <- record_sort
  environment(rank_fun) <- scope
  record_rank <- function(Z, Y, k, c, ind.sort.treat = NULL) {
    ranked <<- base::c(ranked, sum(Z))
    if (length(ranked) <= 2L) {
      stopifnot(k == 64, is.null(ind.sort.treat))
    } else {
      expected <- if (sum(Z) == 24) { which(z == 1) } else { rev(which(z == 0)) }
      stopifnot(identical(ind.sort.treat, expected))
    }
    rank_fun(Z, Y, k, c, ind.sort.treat)
  }
  record_minimum <- function(Z) {
    calls <<- c(calls, sum(Z))
  }
  # Bind the observers inside private copies. public_analysis replaces
  # the enclosing environments when it connects the CMRSS functions.
  search <- ordered_limits
  body(search) <- substitute({
    sort_treat <- watch_sort
    original
  }, list(watch_sort = record_sort, original = body(search)))
  watched <- ordered_min_p
  body(watched) <- substitute({
    record(Z)
    sort_treat <- watch_sort
    treated_ranks_under_hypothesis <- watch_rank
    original
  }, list(record = record_minimum, watch_sort = record_sort,
          watch_rank = record_rank, original = body(watched)))
  got <- analyze(search, watched)
  expect_identical(ranked, calls)
  expect_equal(head(ranked, 2), c(24, 40))
  expect_equal(rle(ranked[-(1:2)])$values, c(24, 40))
  # Sort once for each test and once for each set of limits.
  expect_equal(sorts, c(24, 40, 24, 40))
  expect_identical(got$counts, ref$counts)
  expect_identical(got$side_p, ref$side_p)
  expect_identical(got$fit$test, ref$fit$test)
  expect_identical(got$fit$bounds, ref$fit$bounds)
  expect_identical(.Random.seed, state)
})
