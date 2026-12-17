library(testthat)
source("designs.R")
x <- read.csv("results.csv", stringsAsFactors = FALSE)
keys <- c("id", "build", "seed", "B")
stopifnot(all(c(keys, "position", "binary", "elapsed", "reps", "verified",
                "sums", "labels", "rng", "replay_rng", "hits", "ties", "p") %in% names(x)))
for (field in c("binary", "sums", "labels", "rng", "replay_rng")) {
  stopifnot(!anyNA(x[[field]]), all(nzchar(trimws(x[[field]]))))
}

test_that("each pair of methods runs in both orders at each allocation", {
  builds <- c("baseline", "rule", "reuse")
  need <- merge(expand.grid(id = names(studies()), build = builds),
                data.frame(seed = 941:948, B = rep(c(1000, 10000), each = 4)), by = NULL)
  expect_equal(nrow(x), nrow(need))
  expect_equal(nrow(merge(x, need, by = keys)), nrow(need))
  expect_false(anyDuplicated(x[keys]) > 0)
  expect_equal(nrow(unique(x[c("build", "binary")])), 3L)
  expect_equal(length(unique(x$binary)), 3L)
  expect_true(all(is.finite(x$elapsed) & x$elapsed > 0 &
                    is.finite(x$reps) & x$reps >= 1))
  for (g in split(x, x[c("id", "B")], drop = TRUE)) {
    expect_length(unique(g$reps), 1)
    expect_equal(length(unique(g$labels)), 4)
    # Rows are seeds and columns are builds. One instance per position.
    pos <- xtabs(position ~ seed + build, g)
    expect_true(all(apply(pos, 1, function(p) { all(sort(p) == 1:3) })))
    expect_true(all(apply(pos, 2, function(p) { length(unique(p)) >= 2L })))
    for (pair in combn(builds, 2, simplify = FALSE)) {
      expect_equal(sum(pos[, pair[1]] < pos[, pair[2]]), 2L)
    }
  }
})

test_that("each seed has identical ordered sums, labels, RNG state and inclusive tail", {
  expect_true(all(x$verified == x$B))
  expect_identical(x$rng, x$replay_rng)
  fields <- c("id", "B", "seed", "labels", "sums", "rng", "ties", "hits", "p")
  expect_equal(nrow(unique(x[fields])), nrow(x) / 3)
  expect_true(all(0 <= x$ties & x$ties <= x$hits & x$hits <= x$B))
  expect_equal(x$p, (1 + x$hits) / (1 + x$B), tolerance = 1e-14)
})
