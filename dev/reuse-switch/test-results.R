# Check every paired timing on one computer before comparing machines.
library(testthat)
source("designs.R")
x <- read.csv("results.csv", stringsAsFactors = FALSE)
keys <- c("n", "m", "B", "seed", "task", "build")
required <- c(keys, "elapsed", "reps", "position", "binary", "rng",
              "replay_rng", "labels", "draws", "verified", "sums",
              "ties", "hits", "p")
stopifnot(all(required %in% names(x)))
for (field in c("binary", "rng", "replay_rng", "labels", "sums")) {
  stopifnot(!anyNA(x[[field]]), all(nzchar(trimws(x[[field]]))))
}

test_that("each build runs first twice for each task, design and draw count", {
  # Separate seeds for the short and long runs, so a timing choice
  # that worked at 1000 gets a fresh comparison at 10000.
  runs <- data.frame(B = rep(c(1000, 10000), each = 4), seed = 911:918)
  tasks <- expand.grid(task = c("labels", "test"), build = c("baseline", "reuse"))
  need <- merge(merge(designs()[c("n", "m")], runs, by = NULL), tasks, by = NULL)
  expect_equal(nrow(x), nrow(need))
  expect_false(anyDuplicated(x[keys]) > 0)
  expect_equal(nrow(merge(x, need, by = keys)), nrow(need))
  expect_equal(nrow(unique(x[c("build", "binary")])), 2L)
  expect_equal(length(unique(x$binary)), 2L)
  expect_true(all(is.finite(x$elapsed) & x$elapsed > 0))
  expect_true(all(is.finite(x$reps) & x$reps >= 1))
  for (g in split(x, x[c("n", "m", "B", "task")], drop = TRUE)) {
    expect_equal(sort(g$position), rep(1:2, each = 4))
    expect_true(all(table(g$build, g$position) == 2))
    first <- subset(g, position == 1)
    expect_true(all(diff(as.integer(first$build[order(first$seed)] == "reuse")) != 0))
    expect_length(unique(g$reps), 1)
    expect_equal(length(unique(g$labels)), 4)
  }
  per_seed <- c("n", "m", "B", "seed", "task", "position")
  expect_false(anyDuplicated(x[per_seed]) > 0)
})

test_that("every design and seed gives the same assignments and tail decisions", {
  expect_true(all(x$draws == x$B & x$verified == x$B))
  expect_identical(x$rng, x$replay_rng)
  ids <- c("n", "m", "B", "seed")
  expect_equal(nrow(unique(x[c(ids, "rng", "labels", "sums")])), nrow(x) / 4)
  expect_true(all(is.na(x$p[x$task == "labels"])))
  y <- subset(x, task == "test")
  expect_true(all(0 <= y$ties & y$ties <= y$hits & y$hits <= y$B))
  expect_equal(y$p, (1 + y$hits) / (1 + y$B), tolerance = 1e-14)
  expect_equal(nrow(unique(y[c(ids, "ties", "hits", "p")])), nrow(y) / 2)
  # Complementary designs start with the same smaller group.
  rest <- unique(x[c(ids, "rng")])
  rest$m <- rest$n - rest$m
  expect_equal(nrow(merge(rest, unique(x[c(ids, "rng")]))), nrow(rest))
})
