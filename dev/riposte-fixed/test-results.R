# Verify the paired measurements. Each worker must use a fresh R process.
library(testthat)
paths <- commandArgs(TRUE)
stopifnot(length(paths) %in% 1:2)
keys <- c("design", "seed", "B", "method")
need <- expand.grid(design = c("complete", "mixed", "blocks"), seed = 901:904,
                    B = c(1000L, 10000L), method = c("labels", "sums"),
                    stringsAsFactors = FALSE)
# Check counts computed from the actual observed assignment and strata.
layouts <- c(complete = "175/500",
             mixed = "1/2 2/5 4/7 30/60 63/70 5/356",
             blocks = paste(rep("25/50", 100), collapse = " "))
check <- function(file) {
  x <- read.csv(file)
  stages <- c("score", "covariance", "sum_time", "quadratic", "combine")
  stopifnot(all(c(keys, "host", "session", "peak_mib", "elapsed", stages, "hash",
                  "rng", "input", "layout", "max_batch", "rows", "p", "representations", "outer_hits") %in% names(x)))
  expect_equal(nrow(x), nrow(need))
  expect_false(anyDuplicated(x[keys]) > 0)
  expect_equal(nrow(merge(x, need, by = keys)), nrow(need))
  expect_identical(x$layout, unname(layouts[x$design]))
  n <- ifelse(x$design == "blocks", 5000, 500)
  # The fused method computes the observed sum separately.
  expected <- pmin(x$B + (x$method == "labels"), floor(1e7 / n))
  expect_equal(x$max_batch, expected)
  expect_equal(sort(x$session), seq_len(nrow(need)))
  expect_length(unique(x$host), 1)
  for (field in c("peak_mib", "elapsed", stages)) {
    expect_true(all(is.finite(x[[field]]) & x[[field]] > 0))
  }
  expect_equal(rowSums(x[stages]), x$elapsed, tolerance = 1e-6)
  expect_true(all(x$rows == x$B + 1 & x$representations == 6))
  expect_true(all(x$outer_hits >= 1 & x$outer_hits <= x$rows))
  expect_equal(x$p, x$outer_hits / x$rows, tolerance = 1e-14)
  for (field in c("rng", "input", "hash")) {
    expect_true(all(grepl("^[0-9a-f]{64}$", x[[field]])))
  }
  for (g in split(x, x[c("design", "B")])) {
    ordered <- g[order(g$session), ]
    expect_equal(ordered$seed, rep(901:904, each = 2))
    expect_equal(sum(ordered$method[seq(1, 8, 2)] == "sums"), 2)
    expect_length(unique(ordered$hash), 4)
    expect_length(unique(ordered$input), 1)
    for (pair in split(g, g$seed)) {
      # Hash includes every signed numerator, denominator, quadratic
      # and component p-value in order. Compare the RNG state separately.
      for (field in c("hash", "rng", "input", "outer_hits")) {
        expect_length(unique(pair[[field]]), 1)
      }
    }
  }
  x[do.call(order, unname(as.list(x[keys]))), ]
}
test_that("the two ways to compute the sums preserve every result", {
  data <- lapply(paths, check)
  if (length(data) == 2L) {
    expect_setequal(unique(c(data[[1]]$host, data[[2]]$host)), c("laptop", "koelsch"))
    for (field in c(keys, "hash", "rng", "input", "outer_hits")) {
      expect_identical(data[[1]][[field]], data[[2]][[field]])
    }
  }
})
