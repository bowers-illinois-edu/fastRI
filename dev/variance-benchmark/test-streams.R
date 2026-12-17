library(testthat)
library(fastRI)
source("variance.R")
source("designs.R")
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("public", "private"))
lib <- if (build == "private") { "../switch" } else { "../baseline" }
stopifnot(normalizePath(find.package("fastRI")) == normalizePath(file.path(lib, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("we benchmark the intended four designs with the same fixed outcomes", {
  # The last two cases repeat the 500-unit layout in pair-benchmark.
  sizes <- c(3, 3, 56, 57, 58, 100, 100, 123)
  counts <- c(1, 2, 12, 19, 29, 10, 90, 87)
  check <- function(name, widths, treated) {
    a <- study(name)
    expect_equal(length(a$z), sum(widths))
    expect_true(all(a$z %in% 0:1))
    expect_equal(length(a$y), length(a$z))
    expect_true(all(a$y %in% -2:2))
    set.seed(63)
    expect_equal(a$y, 3 - sample.int(5, length(a$z), replace = TRUE))
    if (name == "complete") {
      expect_null(a$block)
      expect_equal(sum(a$z), treated)
    } else {
      expect_equal(as.integer(table(a$block)), widths)
      expect_equal(as.numeric(tapply(a$z, a$block, sum)), treated)
    }
  }
  check("complete", 2049, 820)
  check("pairs", rep(2, 1000), rep(1, 1000))
  check("mixed", c(rep(2, 250), sizes), c(rep(1, 250), counts))
  check("other", rep(sizes, 20), rep(counts, 20))
})

test_that("each sampler replays its own labels, ties and inclusive upper tail", {
  methods <- if (commandArgs(TRUE)[1] == "private") {
    "cpp_rule"
  } else {
    c("R", "cpp", "cpp_smaller", "cpp_auto", "cpp_rule", "cpp_pairs")
  }
  for (name in c("complete", "pairs", "mixed", "other")) {
    a <- study(name)
    for (method in methods) {
      if (name == "complete" && method == "cpp_pairs") {
        next
      }
      # Reconstruct the stream through the package independently of the
      # benchmark's generator. Neither task may change the batch sequence.
      set.seed(902)
      draw <- if (is.null(a$block)) {
        complete_randomization_batches(2049, 820, 17, 17, "integer", method)
      } else {
        blocked_randomization_batches(a$z, a$block, 17, 17, "integer", method)
      }
      labels <- draw()
      after <- .Random.seed
      expect_true(is.integer(labels) && all(labels %in% 0:1))
      if (is.null(a$block)) {
        expect_true(all(colSums(labels) == 820))
      } else {
        expect_true(all(rowsum(labels, a$block) == as.numeric(tapply(a$z, a$block, sum))))
      }
      set.seed(902)
      only <- run_task(a, method, 17, 8, "labels")
      expect_identical(.Random.seed, after)
      expect_equal(only$draws, 17)
      expect_null(only$values)
      set.seed(902)
      result <- run_task(a, method, 17, 8, "test")
      expect_identical(.Random.seed, after)
      replay <- consume(assignment_batches(labels, 4), a$y, a$z, 17, difference)
      expect_identical(replay$values, result$values)
      signs <- exact_signs(a$y, a$z, labels)
      expect_equal(classify(result$values, result$observed), signs)
      expect_equal(verify_replay(assignment_batches(labels, 3), a$y, a$z, result), 17)
      expect_equal(result$hits, sum(signs >= 0))
      expect_equal(result$ties, sum(signs == 0))
      expect_equal(result$p, (1 + sum(signs >= 0)) / 18)
    }
  }
})
