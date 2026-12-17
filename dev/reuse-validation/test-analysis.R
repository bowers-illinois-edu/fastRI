library(testthat)
source("decision.R")
source("compare.R")

test_that("we pair by seed and compare the rule separately to each alternative", {
  x <- data.frame(id = "edge", B = 1000, seed = rep(941:944, 3),
                  build = rep(c("baseline", "rule", "reuse"), each = 4),
                  elapsed = c(100, 110, 120, 130, 105, 115, 90, 95, rep(120, 4)))
  d <- x[c(12, 7, 4, 5, 10, 2, 9, 11, 3, 6, 8, 1), ]
  ans <- compare_three(d)
  expect_equal(ans$baseline, 115)
  expect_equal(ans$rule, 100)
  expect_equal(ans$reuse, 120)
  expect_equal(ans$wins_baseline, 2)
  expect_equal(ans$wins_reuse, 4)
  expect_false(ans$beats_baseline)
  expect_true(ans$beats_reuse)
  expect_error(compare_three(d[-1, ]))
  expect_error(compare_three(rbind(d, d[1, ])))
  x$elapsed <- rep(c(100, 95, 99), each = 4)
  expect_true(compare_three(x)$beats_baseline)
  expect_false(compare_three(x)$beats_reuse)
  y <- x
  y$elapsed[y$build == "rule"] <- 96
  expect_false(compare_both(x, y)$both)
  expect_false(compare_both(y, x)$both)
  expect_true(compare_both(x, x)$both)
})
