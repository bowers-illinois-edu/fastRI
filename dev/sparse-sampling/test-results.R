library(testthat)
# Run separately on each machine. Rotate the three builds across seeds
# so we do not time one method first for every repetition of a design.
x <- read.csv("results.csv", stringsAsFactors = FALSE)
keys <- c("design", "task", "B", "seed")
builds <- c("baseline", "numbered", "batched")

# A missing column would make all(NULL == ...) true for some checks.
required <- c(keys, "build", "session", "elapsed", "peak_mib", "reps",
              "draws", "verified", "rng", "replay_rng", "label_hash",
              "hits", "ties", "p")
stopifnot(all(required %in% names(x)))
for (field in c("rng", "replay_rng", "label_hash")) {
  stopifnot(!anyNA(x[[field]]), all(nzchar(trimws(x[[field]]))))
}

test_that("we measure both tasks in separate R processes for the same designs", {
  need <- expand.grid(design = c("57_2", "100_10", "100_90", "820_4",
                                 "10000_2", "10000_10", "mixed"),
                      task = c("labels", "test"), B = c(1000, 10000),
                      seed = 901:903, build = builds, stringsAsFactors = FALSE)
  expect_equal(nrow(x), nrow(need))
  expect_false(anyDuplicated(x[names(need)]) > 0)
  expect_equal(nrow(merge(x, need, by = names(need))), nrow(need))
  expect_false(anyNA(x$session))
  expect_equal(length(unique(x$session)), nrow(need))
  for (value in x[c("elapsed", "peak_mib", "reps")]) {
    expect_true(all(is.finite(value) & value > 0))
  }
  expect_true(all(x$draws == x$B))
  for (g in split(x, x[c("design", "task", "B")])) {
    run <- g[order(g$session), ]
    expect_equal(matrix(run$seed, 3), matrix(rep(901:903, each = 3), 3))
    positions <- table(run$build, rep(1:3, 3))
    expect_true(all(positions == 1))
    # Use the same repetition count for all three builds in a comparison.
    expect_length(unique(g$reps), 1)
  }
})

test_that("we replay each measured seed and compare every treated sum", {
  paired <- merge(subset(x, task == "labels"), subset(x, task == "test"),
                  by = c("design", "build", "B", "seed"))
  expect_equal(nrow(paired), nrow(x) / 2)
  expect_identical(paired$label_hash.x, paired$label_hash.y)
  expect_identical(paired$rng.x, paired$rng.y)
  expect_identical(x$rng, x$replay_rng)
  expect_true(all(x$verified == x$B))
  expect_true(all(is.na(paired$p.x)))
  expect_true(all(0 <= paired$ties.y & paired$ties.y <= paired$hits.y &
                  paired$hits.y <= paired$B))
  expect_equal(paired$p.y, (paired$hits.y + 1) / (paired$B + 1), tolerance = 1e-14)
  # Ten of 10000 cannot use subset numbers. Check that fallback
  # preserves the entire stream including the next call to R's RNG.
  fallback <- subset(x, design == "10000_10")
  a <- subset(fallback, build == "baseline")
  b <- subset(fallback, build == "numbered")
  d <- merge(a, b, by = keys)
  expect_identical(d$rng.x, d$rng.y)
  expect_identical(d$label_hash.x, d$label_hash.y)
  expect_identical(d$p.x, d$p.y)
  expect_identical(d$ties.x, d$ties.y)
})

test_that("we changed both the sampler and the seed in the first large stratum", {
  # All three methods apply here. Hash labels in draw order, ignoring
  # batch boundaries, so we detect reuse of a build or a seed.
  d <- subset(x, design == "57_2")
  for (field in c("seed", "build")) {
    groups <- split(d$label_hash, d[c("task", "B", field)])
    expect_true(all(vapply(groups, function(h) {
      length(unique(h)) == 3L
    }, logical(1))))
  }
})
