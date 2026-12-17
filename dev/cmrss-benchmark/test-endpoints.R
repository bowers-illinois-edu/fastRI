# Standalone tests for the proposed private copy of CMRSS 0.2.25.
# endpoint_limits() has the arguments of com_conf_quant_larger_trt().
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/endpoints.R")

stephenson <- function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
}

all_draws <- function(n, m) {
  combn(n, m, FUN = function(i) { as.numeric(seq_len(n) %in% i) })
}

test_that("the limit respects equality at alpha and the order of tied outcomes", {
  # Three of six treated gives 20 assignments. With s = 2 we sum ranks
  # up to an additive constant. Only ranks 4,5,6 give 15. Two assignments
  # give at least 14. At alpha = 1/20 we reject at 15 but not at 14.
  draws <- all_draws(6, 3)
  sums <- as.vector(crossprod(draws, 1:6))
  expect_equal(mean(sums >= 15), 1 / 20)
  expect_equal(mean(sums >= 14), 2 / 20)
  for (y in list(1:6, 6:1)) {
    z <- as.numeric(y > 3)
    limits <- function(alpha) {
      endpoint_limits(z, y, list(stephenson(2)), Z.perm = draws,
                      alpha = alpha, tol = 0.01)
    }
    # Subtracting 1 ties treated Y = 4 with control Y = 3. CMRSS gives
    # the earlier row the lower rank. Reversing the rows moves the first
    # nonrejected grid value from 1.01 to 1.00.
    first <- if (y[1] == 1) { 1.01 } else { 1.00 }
    expect_equal(limits(1 / 20), c(rep(-Inf, 5), first))
    # No assignment has an upper tail smaller than 1/20.
    expect_identical(limits(0.049), rep(-Inf, 6))
  }
})

test_that("each limit uses the current k even when the endpoints recur", {
  y <- 1:10
  z <- as.numeric(y > 6)
  draws <- all_draws(10, 4)
  methods <- list(stephenson(2), stephenson(4))
  # The next search begins with the preceding limit as its upper end.
  # Its p-value can change because we now test a different effect.
  for (indices in list(NULL, c(10, 8, 9))) {
    bounds <- function(fun) {
      fun(z, y, methods, k.vec = indices, Z.perm = draws,
          alpha = 0.10, tol = 0.01)
    }
    ref <- bounds(CMRSS:::com_conf_quant_larger_trt)
    got <- bounds(endpoint_limits)
    expect_identical(got, ref)
    # For k = 8 even the largest possible ranks are 1,2,9,10.
    # All choose(8, 2) = 28 draws containing 9 and 10 match or exceed
    # both scores, so the combined p-value is at least 28/210 > 0.10.
    # For k = 9 and 10 verify the two transitions on the grid below.
    expect_equal(tail(got, 3), c(-Inf, 2.01, 3.01))
    # CMRSS returns selected limits in increasing order of k.
    ks <- if (is.null(indices)) { seq_along(got) } else { sort(indices) }
    for (i in which(is.finite(got))) {
      p <- function(effect) {
        CMRSS::comb_p_val_cre(z, y, ks[i], effect, methods,
                              Z.perm = draws, nperm = ncol(draws))
      }
      expect_gt(p(got[i]), 0.10)
      expect_lte(p(got[i] - 0.01), 0.10)
    }
  }
})

test_that("CMRSS evaluates each endpoint once before the numerical search", {
  # Observe the actual p-value calls in a private copy. Count neither
  # the search itself nor the checks after rounding the returned root.
  probe <- endpoint_limits
  scope <- new.env(parent = environment(probe))
  environment(probe) <- scope
  before <- numeric()
  unbounded <- numeric()
  entered <- FALSE
  scope$min_p_multiple_rank_sum <- function(Z, Y, k, c, ...) {
    if (k == 6 && !entered) {
      before <<- base::c(before, c)
    }
    if (k == 5) {
      unbounded <<- base::c(unbounded, c)
    }
    CMRSS:::min_p_multiple_rank_sum(Z, Y, k, c, ...)
  }
  scope$uniroot <- function(f, interval, ..., f.lower, f.upper) {
    # Force both arguments while still counting. Passing f(lower) as
    # a lazy argument would otherwise look like reusing a stored result.
    expect_false(entered)
    expect_false(missing(f.lower))
    expect_false(missing(f.upper))
    force(f.lower)
    force(f.upper)
    entered <<- TRUE
    expect_equal(sort(before), interval)
    # Check both signs and the exact values after CMRSS adjusts for ties.
    expect_identical(f.lower, f(interval[1]))
    expect_identical(f.upper, f(interval[2]))
    stats::uniroot(f, interval, ..., f.lower = f.lower, f.upper = f.upper)
  }
  for (indices in list(NULL, c(6L, 5L))) {
    entered <- FALSE
    before <- numeric()
    unbounded <- numeric()
    out <- probe(rep(0:1, each = 3), 1:6, list(stephenson(2)),
                 k.vec = indices, Z.perm = all_draws(6, 3),
                 alpha = 0.05, tol = 0.01)
    expect_true(entered)
    expect_equal(tail(out, 2), c(-Inf, 1.01))
    # For k = 5 there is no search. The lower end is 4 - 3 - 0.01.
    # The upper end is the limit just found for k = 6.
    expect_equal(sort(unbounded), c(0.99, 1.01))
  }
})

test_that("the full direct-sum analysis uses the new limits for both arms", {
  # Use the unequal allocation with a nonzero p-value from test-public.R.
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  data <- data.frame(y, z)
  set.seed(902)
  ref <- public_analysis(data, 1001L, "direct", quantile = 1)
  state <- .Random.seed
  expect_gt(ref$fit$test$p.value, 0)
  expect_lt(ref$fit$test$p.value, 1)
  # Identical answers alone would also pass if the caller ignored limits.
  # Embed the observer in a private copy so it keeps its own environment
  # when public_analysis() binds the copy to the CMRSS functions.
  arms <- numeric()
  record <- function(z) {
    arms <<- c(arms, sum(z))
  }
  watched <- endpoint_limits
  body(watched) <- substitute({
    observe(Z)
    original
  }, list(observe = record, original = body(watched)))
  set.seed(902)
  got <- public_analysis(data, 1001L, "direct", quantile = 1,
                         limits = watched)
  expect_identical(arms, c(24, 40))
  expect_identical(.Random.seed, state)
  expect_identical(got$counts, c(24, 40, 24, 40))
  expect_identical(got$side_p, ref$side_p)
  expect_identical(got$fit$test, ref$fit$test)
  expect_identical(got$fit$bounds, ref$fit$bounds)
})
