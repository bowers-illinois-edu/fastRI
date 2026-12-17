# Tests for an isolated CMRSS comparison. Both versions use the same
# C++ tail search. Only the calculation of the observed sums changes.
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/endpoints.R")
source("dev/cmrss-benchmark/shared-ranks.R")
source("dev/cmrss-benchmark/whole-tail.R")
source("dev/cmrss-benchmark/joint-observed.R")

methods_for <- function(parameters) {
  lapply(parameters, function(s) {
    list(name = "Stephenson", s = s, scale = FALSE)
  })
}

test_that("carries stay within each score even when the sum needs another digit", {
  # The first sum carries through three base-2^32 digits. The next
  # score must still sum to zero. The last two sums differ by one.
  high <- gmp::as.bigz(2)^96
  first <- c(high - 1, high - 3, gmp::as.bigz(1))
  scores <- lapply(list(first, c(0, 9, 0), high + gmp::as.bigz(c(0, -1, 0)),
                        high + gmp::as.bigz(c(0, -1, 1))), RIQITE::as_whole)
  want <- list(high, 0, high * 2, high * 2 + 1)
  got <- joint_observed(c(3L, 1L), scores)
  expect_length(got, 4L)
  for (j in seq_along(want)) {
    expect_equal(RIQITE::whole_compare(got[[j]], RIQITE::as_whole(want[[j]])), 0)
  }
  # A repeated rank would count one treated unit twice. Check indices
  # before using them to read any score matrix in C++.
  for (bad in list(c(1, 1), 0, -1, 4, NA_integer_, 1.5)) {
    expect_error(joint_observed(bad, scores))
  }
  scores[[4]] <- scores[[4]][1:2]
  expect_error(joint_observed(c(3L, 1L), scores))
})

test_that("the four exact assignment tails agree even for large, nearly tied sums", {
  # Use the 100-unit example from CMRSS. Reorder the scores to detect
  # code that assumes the widest score is last or sorts by parameter.
  parameters <- c(30, 2, 10, 6)
  scores <- lapply(methods_for(parameters), function(method) {
    CMRSS:::whole_rank_score(100, method)
  })
  got <- joint_observed(c(31, 100), scores)
  pairs <- combn(100, 2)
  for (j in seq_along(parameters)) {
    # Compute every possible treated sum independently of RIQITE.
    points <- gmp::chooseZ(0:99, parameters[j] - 1)
    totals <- points[pairs[1, ]] + points[pairs[2, ]]
    cutoff <- points[31] + points[100]
    expected <- sum(totals >= cutoff) / ncol(pairs)
    if (parameters[j] == 30) {
      expect_identical(expected, 71 / 4950)
    }
    expect_equal(RIQITE::whole_compare(got[[j]], RIQITE::as_whole(cutoff)), 0)
    null <- CMRSS:::whole_null(RIQITE::as_whole(totals), scores[[j]])
    expect_identical(cpp_share(null, got[[j]]), expected)
  }
})

test_that("the minimum uses the returned sums and respects the order of ties", {
  # With c = 1 two treated outcomes tie controls. Reversing row order
  # changes their ranks because CMRSS breaks ties by row position.
  draws <- combn(8, 3, FUN = function(i) { as.numeric(1:8 %in% i) })
  methods <- methods_for(2:5)
  null <- CMRSS:::null_stats_cre(8, 3, methods, 56, Z.perm = draws)
  scope <- new.env(parent = asNamespace("CMRSS"))
  candidate <- joint_min_p
  environment(candidate) <- scope
  scope$whole_share_at_least <- cpp_share
  run <- function(y) {
    z <- as.numeric(y %in% c(4, 7, 8))
    candidate(z, y, 8, 1, methods, nperm = 56, stat.null.mult = null)
  }
  seen <- list()
  scope$joint_observed <- function(ranks, scores) {
    seen <<- c(seen, list(ranks))
    joint_observed(ranks, scores)
  }
  # Enumerate the 56 triples independently. For s = 2, 3, 4, 5 the
  # upper tails have 4, 3, 3, 6 triples forward and 11, 9, 11, 11
  # in reverse. The minimum changes from 3/56 to 9/56.
  points <- vapply(2:5, function(s) { choose(0:7, s - 1) }, numeric(8))
  reference <- function(ranks) {
    observed <- colSums(points[ranks, , drop = FALSE])
    totals <- crossprod(draws, points)
    min(colSums(sweep(totals, 2, observed, ">="))) / ncol(draws)
  }
  expect_identical(reference(c(4, 7, 8)), 3 / 56)
  expect_identical(reference(c(8, 6, 3)), 9 / 56)
  expect_identical(run(1:8), 3 / 56)
  expect_identical(run(8:1), 9 / 56)
  expect_equal(seen, list(c(4, 7, 8), c(8, 6, 3)))
  # Force every observed sum to zero. Every null sum is nonnegative,
  # so recomputing the old sums instead would fail this check.
  stub <- joint_observed
  native <- new.env(parent = environment(stub))
  environment(stub) <- native
  native$.Call <- function(symbol, ...) {
    stopifnot(inherits(symbol, "NativeSymbolInfo"), symbol$name == "joint_observed")
    rep(list(RIQITE::as_whole(0)), 4)
  }
  scope$joint_observed <- stub
  expect_identical(run(1:8), 1)
})

test_that("only multiple whole-number scores use the joint calculation", {
  draws <- combn(8, 3, FUN = function(i) { as.numeric(1:8 %in% i) })
  z <- as.numeric(1:8 %in% c(4, 7, 8))
  scope <- new.env(parent = asNamespace("CMRSS"))
  candidate <- joint_min_p
  environment(candidate) <- scope
  scope$whole_share_at_least <- cpp_share
  scope$joint_observed <- function(...) {
    stop("Unexpected joint sum")
  }
  compare <- function(methods, null = NULL) {
    run <- function(fun) {
      fun(z, 1:8, 7, 0, methods, Z.perm = draws, nperm = 56, stat.null.mult = null)
    }
    expect_identical(run(candidate), run(CMRSS:::min_p_multiple_rank_sum))
  }
  # Retain the existing single-score and mixed polynomial calculations.
  compare(methods_for(2))
  mixed <- c(methods_for(2), list(list(name = "Polynomial", r = 3, scale = FALSE)))
  compare(mixed)
  compare(rev(mixed))
  # Ordinary numeric nulls keep CMRSS's tolerance for near ties.
  methods <- methods_for(2:3)
  numeric_null <- do.call(rbind, lapply(methods, function(method) {
    value <- sum(CMRSS::rank_score(8, method)[c(5, 8, 1)])
    c(value, value - 1e-10, rep(value - 1, 54))
  }))
  compare(methods, numeric_null)

  calls <- 0L
  scope$joint_observed <- function(ranks, scores) {
    calls <<- calls + 1L
    stopifnot(length(scores) == 2L)
    joint_observed(ranks, scores)
  }
  compare(methods)
  expect_identical(calls, 1L)
})

test_that("one native call supplies four sums per hypothesis in both arms", {
  y <- 1:64
  data <- data.frame(y, z = as.numeric(y %in% c(seq(2, 59, 3), 61:64)))
  analyze <- function(minimum, observed = NULL, share = cpp_share) {
    set.seed(902)
    public_analysis(data, 1001L, "direct", quantile = 1, limits = endpoint_limits,
                    min_p = minimum, share = share, observed = observed)
  }
  ref <- analyze(shared_min_p)
  state <- .Random.seed
  expect_gt(ref$fit$test$p.value, 0)
  expect_lt(ref$fit$test$p.value, 1)

  # Compare each observed sum before CMRSS takes the minimum. The
  # minimum alone can conceal a mistake in any of the other scores.
  arms <- indices <- numeric()
  calls <- tails <- 0L
  check_sums <- joint_observed
  scope <- new.env(parent = environment(check_sums))
  environment(check_sums) <- scope
  scope$.Call <- function(symbol, ...) {
    stopifnot(inherits(symbol, "NativeSymbolInfo"), symbol$name == "joint_observed")
    calls <<- calls + 1L
    base::.Call(symbol, ...)
  }
  begin <- function(z, y, k, effect, nulls) {
    if (length(arms)) {
      finish()
    }
    arms <<- c(arms, sum(z))
    indices <<- c(indices, k)
    calls <<- tails <<- 0L
    expected <<- lapply(nulls, function(null) {
      CMRSS:::whole_min_stat(z, y, k, effect, null$scores)
    })
  }
  expected <- NULL
  checked_share <- function(stat.null, stat.min) {
    tails <<- tails + 1L
    stopifnot(calls == 1L, RIQITE::whole_compare(stat.min, expected[[tails]]) == 0)
    cpp_share(stat.null, stat.min)
  }
  finish <- function() {
    stopifnot(calls == 1L, tails == 4L)
  }
  watched <- joint_min_p
  body(watched) <- substitute({
    start_call(Z, Y, k, c, stat.null.mult)
    original
  }, list(start_call = begin, original = body(watched)))
  got <- analyze(watched, check_sums, checked_share)
  finish()
  expect_equal(head(arms, 2), c(24, 40))
  expect_equal(head(indices, 2), c(64, 64))
  expect_equal(unique(arms[indices < 64]), c(24, 40))
  expect_identical(got$counts, ref$counts)
  expect_identical(got$side_p, ref$side_p)
  expect_identical(got$fit$test, ref$fit$test)
  expect_identical(got$fit$bounds, ref$fit$bounds)
  expect_identical(.Random.seed, state)
})
