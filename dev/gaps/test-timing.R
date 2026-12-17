# Recompute every validation decision from the settings fixed after training.
library(testthat)
source("cases.R")
ds <- cases()
valid <- names(ds)[vapply(ds, function(d) { d$phase == "validation" }, logical(1))]
host <- commandArgs(TRUE)[1]
suffix <- ""
if ("stress" %in% commandArgs(TRUE)) {
  source("stress.R")
  valid <- names(c(stress_cases(), equal_bytes()))
  suffix <- "-stress"
}
x <- read.csv(paste0(host, suffix, ".csv"))
choices <- read.csv(paste0(host, "-rules.csv"))
test_that("the six methods ran in each position for each case and budget", {
  expect_equal(nrow(x), length(valid) * 2 * 6 * 6)
  expect_setequal(x$case, valid)
  expect_setequal(x$rule, c("map", "small", "full", "size", "gap", "both"))
  expect_setequal(x$trial, 1:6)
  expect_setequal(x$position, 1:6)
  expect_true(all(x$method[x$rule == "map"] == "map"))
  for (method in c("full", "small")) {
    rows <- x[x$rule == method, ]
    expect_identical(rows$method, ifelse(rows[[method]] <= rows$budget, method, "map"))
  }
  expect_equal(x$bytes, ifelse(x$method == "map", 0,
                               ifelse(x$method == "full", x$full, x$small)))
  expect_setequal(x$budget, c(2^21, 2^24))
  expect_true(all(with(x, table(case, budget, trial, rule)) == 1))
  expect_true(all(with(x, table(case, budget, position, rule)) == 1))
  expect_true(all(with(x, table(case, budget, trial, position)) == 1))
  expect_true(all(x$error < 1e-9 & x$seconds > 0 & x$bytes <= x$budget))
  expect_setequal(choices$rule, c("size", "gap", "both"))
  expect_equal(nrow(choices), 3)
  for (i in seq_len(nrow(choices))) {
    a <- choices[i, ]
    rows <- x[x$rule == a$rule, ]
    expect_equal(nrow(rows), length(valid) * 2 * 6)
    use_map <- rows$gap >= a$gap & rows$small >= a$bytes
    want <- ifelse(use_map | rows$small > rows$budget, "map",
                   ifelse(rows$full <= rows$budget & rows$full <= a$ratio * rows$small,
                          "full", "small"))
    expect_identical(want, rows$method)
  }
})
