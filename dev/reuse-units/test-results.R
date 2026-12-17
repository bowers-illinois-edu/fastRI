library(testthat)
x <- read.csv("results.csv", stringsAsFactors = FALSE)
keys <- c("design", "task", "B", "seed", "build")
required <- c(keys, "session", "elapsed", "peak_mib", "reps", "draws",
              "verified", "rng", "replay_rng", "label_hash", "hits", "ties",
              "p", "library_hash")
stopifnot(all(required %in% names(x)))
for (field in c("rng", "replay_rng", "label_hash", "library_hash")) {
  stopifnot(!anyNA(x[[field]]), all(nzchar(trimws(x[[field]]))))
}

test_that("we time the same designs in both orders on this machine", {
  # Include the 40% and 60% designs where restoring many positions
  # could take longer than filling a consecutive list of numbers.
  need <- expand.grid(design = c("57_2", "100_10", "100_90", "820_4",
                                 "10000_2", "10000_10", "mixed",
                                 "2049_820", "2049_1229"),
                      task = c("labels", "test"), B = c(1000, 10000),
                      seed = 901:904, build = c("baseline", "reuse"),
                      stringsAsFactors = FALSE)
  expect_equal(nrow(x), nrow(need))
  expect_false(anyDuplicated(x[keys]) > 0)
  expect_equal(nrow(merge(x, need, by = keys)), nrow(need))
  expect_identical(sort(x$session), seq_len(nrow(need)))
  expect_equal(nrow(unique(x[c("build", "library_hash")])), 2L)
  expect_equal(length(unique(x$library_hash)), 2L)
  for (v in x[c("elapsed", "reps", "peak_mib")]) {
    expect_true(all(is.finite(v) & v > 0))
  }
  for (g in split(x, x[c("design", "task", "B")])) {
    run <- g[order(g$session), ]
    expect_equal(run$seed, rep(901:904, each = 2L))
    expect_true(all(table(run$build, rep(1:2, 4)) == 2L))
    expect_length(unique(g$reps), 1)
    expect_equal(length(unique(g$label_hash)), 4L)
  }
})

test_that("every paired seed yields the same ordered assignments and p-value", {
  expect_true(all(x$draws == x$B & x$verified == x$B))
  expect_identical(x$rng, x$replay_rng)
  # For each seed both tasks replay the same ordered label matrices.
  # All four records should agree even though the libraries differ.
  fields <- c("design", "B", "seed", "label_hash", "rng")
  expect_equal(nrow(unique(x[fields])), nrow(x) / 4)
  expect_true(all(is.na(x$p[x$task == "labels"])))
  y <- subset(x, task == "test")
  expect_true(all(y$ties >= 0 & y$ties <= y$hits & y$hits <= y$B))
  expect_equal(y$p, (y$hits + 1) / (y$B + 1), tolerance = 1e-14)
  expect_equal(nrow(unique(y[c(fields, "hits", "ties", "p")])), nrow(y) / 2)
})
