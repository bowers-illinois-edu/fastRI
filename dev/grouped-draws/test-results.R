# Supply both CSV files for the final comparison. Run with just one
# first so that we can catch errors on either machine as soon as it finishes.
library(testthat)
files <- commandArgs(TRUE)
stopifnot(length(files) %in% 1:2)
keys <- c("design", "task", "B", "seed", "build")
designs <- c("57_2", "100_10", "100_90", "820_4", "820_816", "4096_2",
             "4000_100", "4000_101", "10000_2", "10000_10", "mixed")
builds <- c("baseline", "greedy", "planned")
need <- expand.grid(design = designs, task = c("labels", "test"),
                    B = c(1000, 10000), seed = 901:903, build = builds,
                    stringsAsFactors = FALSE)

read_results <- function(path) {
  x <- read.csv(path, stringsAsFactors = FALSE)
  required <- c(keys, "session", "elapsed", "peak_mib", "reps", "draws",
                "verified", "rng", "replay_rng", "label_hash", "hits", "ties",
                "p", "host", "library_hash", "layout")
  stopifnot(all(required %in% names(x)), nrow(x) == nrow(need),
            !anyDuplicated(x[keys]), nrow(merge(x, need, by = keys)) == nrow(need),
            length(unique(x$host)) == 1, x$host %in% c("laptop", "koelsch"))
  x[do.call(order, x[keys]), ]
}

runs <- lapply(files, read_results)
for (x in runs) {
  test_that("we load different builds and mix strata on both sides of 2.5%", {
    # Each worker hashes its loaded fastRI shared library. Record the
    # treated and total counts computed from the actual treatment vector.
    expect_true(all(grepl("^[0-9a-f]{64}$", x$library_hash)))
    expect_length(unique(x$library_hash), 3)
    for (g in split(x, x$build)) {
      expect_length(unique(g$library_hash), 1)
    }
    mixed <- "1/2 100/4000 101/4000 2/10000 816/820 5/2048 29/58 11/56 3/3 0/4"
    expect_true(all(x$layout[x$design == "mixed"] == mixed))
    single <- subset(x, design != "mixed")
    expect_identical(single$layout, sub("^([0-9]+)_([0-9]+)$", "\\2/\\1", single$design))
  })

  test_that("each method runs first, second and last once per comparison", {
    expect_equal(sort(x$session), seq_len(nrow(x)))
    for (value in x[c("elapsed", "peak_mib", "reps")]) {
      expect_true(all(is.finite(value) & value > 0))
    }
    for (g in split(x, x[c("design", "task", "B")])) {
      run <- g[order(g$session), ]
      expect_equal(run$seed, rep(901:903, each = 3))
      expect_true(all(table(run$build, rep(1:3, 3)) == 1))
      expect_length(unique(g$reps), 1)
    }
  })

  test_that("each rank test agrees with a separate replay of its labels", {
    for (field in c("rng", "replay_rng", "label_hash")) {
      expect_true(all(grepl("^[0-9a-f]{64}$", x[[field]])))
    }
    expect_identical(x$rng, x$replay_rng)
    expect_true(all(x$draws == x$B & x$verified == x$B))
    labels <- subset(x, task == "labels")
    tests <- subset(x, task == "test")
    expect_identical(labels$label_hash, tests$label_hash)
    expect_identical(labels$rng, tests$rng)
    expect_true(all(is.na(labels$p)))
    expect_true(all(0 <= tests$ties & tests$ties <= tests$hits & tests$hits <= tests$B))
    expect_gt(sum(tests$ties), 0)
    expect_equal(tests$p, (tests$hits + 1) / (tests$B + 1), tolerance = 1e-14)
  })

  test_that("the methods use different groups only where intended", {
    # At 820 we expect three distinct streams. At 4096 the planned
    # sampler takes two single choices. At 10000 both take one pair.
    for (d in c("820_4", "4096_2", "10000_2")) {
      part <- subset(x, design == d & task == "labels")
      for (g in split(part, part[c("B", "build")])) {
        expect_length(unique(g$label_hash), 3)
      }
      for (g in split(part, part[c("B", "seed")])) {
        h <- setNames(g$label_hash, g$build)
        expect_false(h[["baseline"]] == h[["greedy"]])
        expect_equal(h[["baseline"]] == h[["planned"]], d == "4096_2")
        expect_equal(h[["greedy"]] == h[["planned"]], d == "10000_2")
      }
    }
  })
}

if (length(runs) == 2) {
  test_that("both computers reproduce every seeded result for each method", {
    a <- runs[[1]]
    b <- runs[[2]]
    expect_false(identical(a$host, b$host))
    for (field in c(keys, "label_hash", "rng", "ties", "hits", "p")) {
      expect_identical(a[[field]], b[[field]])
    }
  })
}
