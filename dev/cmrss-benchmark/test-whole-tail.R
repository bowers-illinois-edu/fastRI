# Standalone tests for a single C++ search of CMRSS's sorted whole numbers.
# The proposed whole_tail_count(sorted, observed) takes RIQITE objects.
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/endpoints.R")
source("dev/cmrss-benchmark/shared-ranks.R")
source("dev/cmrss-benchmark/whole-tail.R")

test_that("the upper tail includes every tie and every repeated draw", {
  check <- function(numbers, cutoffs) {
    sorted <- RIQITE::as_whole(numbers)
    for (cutoff in cutoffs) {
      observed <- RIQITE::as_whole(cutoff)
      expect_equal(whole_tail_count(sorted, observed), sum(numbers >= cutoff))
    }
  }
  # Probe below, at and between runs of ties, and above the maximum.
  check(c(2, 2, 5, 5, 5, 8, 8), 0:9)
  check(0, 0:1)
  check(rep(4, 14), 3:5)
  # A long run of equal values crosses the midpoint of the search.
  check(c(0, rep(1, 9998), 2), 0:3)
})

test_that("comparisons retain low digits and allow unequal numbers of columns", {
  # In base 2^32, adding one to 2^96 - 1 carries across three columns.
  # Ordinary doubles would lose the differences between these neighbors.
  base <- gmp::as.bigz(2)^32
  high <- base^3
  exact <- high + gmp::as.bigz(c(-2, -1, 0, 0, 1, 3))
  sorted <- RIQITE::as_whole(exact)
  for (offset in -3:4) {
    cutoff <- high + offset
    expect_equal(whole_tail_count(sorted, RIQITE::as_whole(cutoff)),
                 sum(exact >= cutoff))
  }
  # Keep the top and bottom digits fixed. Change each middle digit alone.
  for (j in 1:2) {
    middle <- high + base^j * gmp::as.bigz(c(0, 1, 1, 2))
    expect_equal(whole_tail_count(RIQITE::as_whole(middle),
                                  RIQITE::as_whole(high + base^j)), 3)
  }

  # RIQITE stores "5" in one column but numeric 5 in two. Missing
  # high columns are zeros. A nonzero extra high column wins outright.
  narrow <- RIQITE::as_whole(c("0", "5", "5"))
  wide <- RIQITE::as_whole(c(0, 5, 5))
  expect_lt(ncol(narrow), ncol(wide))
  expect_equal(whole_tail_count(narrow, wide[2]), 2)
  expect_equal(whole_tail_count(wide, narrow[2]), 2)
  expect_equal(whole_tail_count(narrow, RIQITE::as_whole(high)), 0)
  expect_equal(whole_tail_count(sorted, narrow[2]), 6)
  # The last value has a low digit of zero. Only its high digit puts
  # it above 5. The two other values are smaller than 5.
  partial <- RIQITE::as_whole(c(1, 4, 2^32))
  expect_equal(whole_tail_count(partial, narrow[2]), 1)
  # Unsigned digits above 2^31 must sort after smaller digits.
  digits <- RIQITE::as_whole(c(0, 2^31 - 1, 2^31, 2^32 - 1, 2^32))
  expect_equal(whole_tail_count(digits, digits[3]), 3)
})

test_that("the R adapter uses the count returned by the native search", {
  scores <- RIQITE::as_whole(1:4)
  null <- CMRSS:::whole_null(scores[c(3, 1, 4, 2)], scores)
  observed <- scores[2]
  # The real tail is 3/4. Returning a deliberately different count
  # detects an adapter that calls C++ but discards its result.
  adapter <- cpp_share
  scope <- new.env(parent = environment(adapter))
  environment(adapter) <- scope
  scope$whole_tail_count <- function(sorted, observed) {
    expect_identical(sorted, null$sorted)
    expect_identical(observed, scores[2])
    1L
  }
  expect_identical(adapter(null, observed), 1 / 4)
  expect_identical(cpp_share(null, observed), 3 / 4)
  # One observed sum is required for each search.
  expect_error(whole_tail_count(null$sorted, scores[1:2]))
  expect_error(whole_tail_count(null$sorted, scores[integer()]))
})

test_that("two Stephenson examples reproduce the exact assignment tails", {
  # From CMRSS tests/testthat/test-whole-number-cre.R. A tolerance
  # merged distinct sums in the first case. Converting the sums to
  # doubles merges distinct sums even without a tolerance in the second.
  check <- function(n, s, first, expected) {
    pairs <- combn(n, 2)
    B <- ncol(pairs)
    # Independent reference using arbitrary precision for every pair.
    score <- gmp::chooseZ(0:(n - 1), s - 1)
    totals <- score[pairs[1, ]] + score[pairs[2, ]]
    cutoff <- score[first] + score[n]
    expect_equal(sum(totals >= cutoff), expected)
    # CMRSS sorts the sums. The observed value may have fewer columns.
    values <- RIQITE::as_whole(totals)
    null <- CMRSS:::whole_null(values, RIQITE::as_whole(score))
    observed <- RIQITE::as_whole(cutoff)
    expect_equal(whole_tail_count(null$sorted, observed), expected)
    expect_identical(cpp_share(null, observed), expected / B)
    expect_identical(cpp_share(null, observed),
                     CMRSS:::whole_share_at_least(null, observed))
  }
  check(60, 10, 11, 65)
  check(100, 30, 31, 71)
})

test_that("the full analysis uses the new search for every score in both arms", {
  # Hold assignment generation, endpoint reuse and rank sharing fixed.
  y <- 1:64
  data <- data.frame(y, z = as.numeric(y %in% c(seq(2, 59, 3), 61:64)))
  analyze <- function(minimum, share) {
    set.seed(902)
    public_analysis(data, 1001L, "direct", quantile = 1, limits = endpoint_limits,
                    min_p = minimum, share = share)
  }
  ref <- analyze(shared_min_p, NULL)
  state <- .Random.seed
  expect_gt(ref$fit$test$p.value, 0)
  expect_lt(ref$fit$test$p.value, 1)

  # Check each share before CMRSS takes the minimum. A wrong p-value
  # for one score can otherwise be hidden by a smaller one.
  calls <- searches <- 0L
  adapter <- cpp_share
  scope <- new.env(parent = environment(adapter))
  environment(adapter) <- scope
  # Preserve the counter function's access to its native symbol.
  count <- whole_tail_count
  native <- new.env(parent = environment(count))
  environment(count) <- native
  scope$whole_tail_count <- count
  native$.Call <- function(symbol, ...) {
    stopifnot(inherits(symbol, "NativeSymbolInfo"))
    searches <<- searches + 1L
    base::.Call(symbol, ...)
  }
  checked_share <- function(stat.null, stat.min) {
    calls <<- calls + 1L
    got <- adapter(stat.null, stat.min)
    stopifnot(searches == calls)
    stopifnot(identical(got, CMRSS:::whole_share_at_least(stat.null, stat.min)))
    got
  }
  arms <- indices <- numeric()
  begin <- function(z, k) {
    calls <<- 0L
    searches <<- 0L
    arms <<- c(arms, sum(z))
    indices <<- c(indices, k)
  }
  finish <- function() {
    stopifnot(calls == 4L)
  }
  # Observe private calls without touching the installed packages.
  watched <- shared_min_p
  body(watched) <- substitute({
    start_call(Z, k)
    on.exit(end_call())
    original
  }, list(start_call = begin, end_call = finish, original = body(watched)))
  got <- analyze(watched, checked_share)
  expect_equal(head(arms, 2), c(24, 40))
  expect_equal(head(indices, 2), c(64, 64))
  expect_equal(unique(arms[indices < 64]), c(24, 40))
  expect_identical(got$counts, ref$counts)
  expect_identical(got$side_p, ref$side_p)
  expect_identical(got$fit$test, ref$fit$test)
  expect_identical(got$fit$bounds, ref$fit$bounds)
  expect_identical(.Random.seed, state)
})
