# Two CSV decimals differed at the last printed place. Require every
# probability, including those two, to survive a round trip bit for bit.
library(testthat)
paths <- commandArgs(TRUE)
stopifnot(length(paths) %in% 1:2)
read_probabilities <- function(path) {
  d <- read.csv(path, colClasses = c(p_hex = "character"))
  stopifnot(all(c("session", "task", "hits", "B", "p_hex", "p") %in% names(d)),
            nrow(d) == 396, !anyDuplicated(d$session), sum(d$task == "test") == 198)
  expect_true(all(is.na(d$p_hex[d$task == "labels"])))
  if (length(paths) == 1L) {
    # On each machine verify the archive against the native results,
    # independently of the counts and the rounded CSV.
    old <- read.csv("results.csv", colClasses = "character", na.strings = NULL)
    new <- read.csv(path, colClasses = "character", na.strings = NULL)
    expect_identical(new$session, old$session)
    expect_identical(new$p_printed, old$p)
    for (field in setdiff(names(old), "p")) {
      expect_identical(new[[field]], old[[field]])
    }
    saved <- vapply(d$session, function(i) {
      readRDS(sprintf("measured/%d.rds", i))$result$p
    }, numeric(1))
    expect_identical(d$p, saved)
    expect_identical(as.numeric(d$p_hex), saved)
  }
  tests <- subset(d, task == "test")
  tests <- tests[order(tests$session), ]
  # Verify both the machine-readable text and the human-readable column.
  expected <- (tests$hits + 1) / (tests$B + 1)
  expect_identical(tests$p_hex, sprintf("%a", expected))
  expect_identical(as.numeric(tests$p_hex), expected)
  expect_identical(tests$p, expected)
  tests$p_hex
}
test_that("both hosts reproduce the stored p-values, including the last bit", {
  a <- read_probabilities(paths[1])
  if (length(paths) == 2L) { expect_identical(a, read_probabilities(paths[2])) }
})
