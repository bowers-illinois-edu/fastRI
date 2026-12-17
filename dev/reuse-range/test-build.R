# We compile a separate probe with a print at the restoration call.
# Equal sums alone would pass even if neither build ever restored a list.
library(testthat)
library(fastRI)
source("designs.R")
source("worker.R")
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("two", "four"))
dll <- normalizePath(getLoadedDLLs()[["fastRI"]][["path"]])
stopifnot(startsWith(dll, paste0(normalizePath(file.path("..", build)), "/fastRI/")))
dyn.load(paste0("probe", .Platform$dynlib.ext))
trace_reuse <- function(n, m, scores = TRUE, method = "cpp_smaller") {
  capture.output(invisible(.Call("trace_draws", as.integer(n), as.integer(m), scores, method)))
}

test_that("the treatment count changes the method only where intended", {
  d <- designs()
  for (i in seq_len(nrow(d))) {
    n <- d$n[i]
    m <- d$m[i]
    expected <- if (m <= n * (if (build == "two") { 0.02 } else { 0.04 })) {
      rep(paste(n, m), 2)
    } else {
      character()
    }
    expect_identical(trace_reuse(n, m), expected)
  }
  expect_length(trace_reuse(2047, 40), 0)
  expect_length(trace_reuse(2500, 75, FALSE), 0)
  for (method in c("cpp", "cpp_pairs", "cpp_auto", "cpp_rule")) {
    expect_length(trace_reuse(2500, 75, TRUE, method), 0)
  }
})

test_that("tied ranks reproduce each R draw and its inclusive upper tail", {
  # Build the outcomes independently using eleven possible values.
  set.seed(63)
  ranks <- 2 * rank(sample.int(11, 4096, replace = TRUE))
  a <- make_study(list(widths = 4096L, counts = 123L))
  expect_identical(a$score, ranks)
  expect_identical(a$z, as.integer(1:4096 <= 123))
  set.seed(960)
  ref <- replicate(251, { sum(ranks[sample.int(4096, 123)]) })
  after <- .GlobalEnv$.Random.seed
  obs <- sum(ranks[1:123])
  set.seed(960)
  actual <- measure(a, 251)
  expect_identical(actual$sums, ref)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(actual$hits, sum(ref >= obs))
  expect_identical(actual$ties, sum(ref == obs))
  expect_identical(actual$p, (1 + sum(ref >= obs)) / 252)

  # Force ties as well as strict exceedances in a separate study.
  a$score <- as.numeric(seq_len(4096) %% 2 == 0)
  set.seed(960)
  tied <- replicate(251, { sum(sample.int(4096, 123) %% 2 == 0) })
  expect_true(any(tied == 61) && any(tied > 61) && any(tied < 61))
  set.seed(960)
  actual <- measure(a, 251)
  expect_identical(actual$ties, sum(tied == 61))
  expect_identical(actual$p, (1 + sum(tied >= 61)) / 252)
})

test_that("the newly eligible count preserves each treated set in order", {
  # Each column represents a group of 32 units. Distinct treated
  # subsets give different sums of powers of two, even with tied ranks.
  unit <- 0:4095
  scores <- matrix(0, nrow = 4096, ncol = 128)
  scores[cbind(unit + 1L, unit %/% 32L + 1L)] <- 2^(unit %% 32L)
  set.seed(959)
  expected <- t(replicate(31, {
    colSums(scores[sample.int(4096, 123), , drop = FALSE])
  }))
  after <- .GlobalEnv$.Random.seed
  set.seed(959)
  actual <- sample_rank_sums(scores, unit < 123, 31, sampler = "cpp_smaller")
  expect_identical(actual, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
})
