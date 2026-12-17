library(testthat)
source("choose.R")
source("results.R")
test_that("training ties survive without using validation to pick the winner", {
  # Only one predictor vector in training. The first and second
  # grid entries disagree about the validation case but tie in training.
  x <- data.frame(case = c("t", "v"), phase = c("training", "validation"),
                  gap = c(1, 64), full = 4000, small = 1000,
                  t_map = c(9, 99), t_full = c(3, 1), t_small = c(1, 2))
  grid <- rbind(c(4, 0, 0), c(128, 0, 0), c(0, 0, 0))
  expect_equal(winning_rows(x, grid), c(1L, 2L))
  expect_equal(unname(select_rule(x, grid)), grid[1, ])
})

test_that("compare elapsed time by case including the prediction itself", {
  x <- expand.grid(case = c("a", "b"), rule = c("size", "small", "both"),
                   trial = 1:3, stringsAsFactors = FALSE)
  x$seconds <- rep(c(1, 100, 2, 200, 2, 50), 3)
  x$seconds[1] <- 1e4
  m <- case_times(x)
  expect_equal(relative(m$both, m$size), 1)
  expect_equal(relative(m$both, m$small), .5)
})
