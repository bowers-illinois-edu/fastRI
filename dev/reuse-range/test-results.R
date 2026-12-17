# Run before interpreting the timings. Each row represents a seed,
# even when we repeated short calls to stabilize the clock.
library(testthat)
source("designs.R")
read_results <- function(file) {
  read.csv(file, colClasses = c(hexadecimal = "character"))
}

check_results <- function(x) {
  keys <- c("n", "m", "round", "B", "seed", "build")
  required <- c(keys, "changed", "binary", "elapsed", "verified", "reps",
                "sums", "rng", "reference_rng", "reference_sums", "ties", "hits",
                "reference_ties", "reference_hits", "hexadecimal", "position")
  stopifnot(all(required %in% names(x)))
  runs <- data.frame(round = rep(1:3, each = 4), seed = 961:972,
                     B = rep(c(1000, 10000, 10000), each = 4))
  need <- merge(merge(designs(), runs, by = NULL),
                data.frame(build = c("two", "four")), by = NULL)
  expect_equal(nrow(x), 1056)
  expect_false(anyDuplicated(x[keys]) > 0)
  expect_equal(nrow(merge(x, need, by = c(keys, "changed"))), 1056)
  expect_equal(nrow(unique(x[c("binary", "build")])), 2)
  expect_length(unique(x$binary), 2)
  expect_true(all(is.finite(x$elapsed) & x$elapsed > 0))
  expect_true(all(x$verified == x$B & x$reps >= 1))
  for (field in c("binary", "sums", "rng", "reference_rng", "reference_sums")) {
    expect_true(all(!is.na(x[[field]]) & nzchar(x[[field]])))
  }
  # R samples without replacement anew for each draw, outside the timer.
  expect_identical(x$sums, x$reference_sums)
  expect_identical(x$rng, x$reference_rng)
  expect_identical(x$hits, x$reference_hits)
  expect_identical(x$ties, x$reference_ties)
  expect_true(all(x$ties >= 0 & x$hits >= x$ties & x$hits <= x$B))
  expect_identical(x$hexadecimal, sprintf("%a", (1 + x$hits) / (1 + x$B)))
  pair <- c("n", "m", "round", "seed")
  expect_equal(nrow(unique(x[c(pair, "sums", "rng", "hits", "ties", "reps")])), 528)
  expect_true(all(x$position %in% 1:2))
  expect_false(anyDuplicated(x[c(pair, "position")]) > 0)
  # The second long run must draw new assignments. Changing the
  # seed column alone would leave the same sums and random state.
  long <- subset(x, B == 10000 & build == "two")
  for (g in split(long, interaction(long$n, long$m, drop = TRUE))) {
    expect_length(unique(g$rng), 8)
    expect_length(unique(g$sums), 8)
  }
  groups <- split(x, interaction(x$n, x$m, x$round, drop = TRUE))
  for (g in groups) {
    expect_true(all(table(g$build, g$position) == 2))
    expect_length(unique(g$sums), 4)
  }
}

# Run once per host and again on the combined results before reporting.
if (file.exists("laptop.csv") && file.exists("koelsch.csv")) {
  test_that("both computers give identical ordered sums and tail decisions", {
    ordered <- function(file) {
      x <- read_results(file)
      check_results(x)
      x[order(x$n, x$m, x$round, x$seed, x$build), ]
    }
    a <- ordered("laptop.csv")
    b <- ordered("koelsch.csv")
    for (field in c("n", "m", "B", "round", "seed", "build", "position",
                    "reps", "sums", "rng", "hits", "ties", "hexadecimal")) {
      expect_identical(a[[field]], b[[field]])
    }
  })
} else {
  test_that("every planned seed and upper tail has a verified timing pair", {
    check_results(read_results("results.csv"))
  })
}
