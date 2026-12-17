library(testthat)
source("designs.R")
source("decision.R")

test_that("each width includes both small and large treatment groups", {
  # The last unequal split still uses the partial shuffle. At equal
  # arms cpp_smaller uses a different method, so exclude those designs.
  expected <- list(
    "57" = c(1, 2, 4, 6, 9, 12, 16, 19, 23, 28),
    "100" = c(1, 2, 5, 10, 15, 20, 25, 33, 40, 49),
    "820" = c(1, 4, 8, 16, 41, 82, 123, 164, 205, 273, 328, 409),
    "2049" = c(1, 2, 10, 20, 41, 102, 205, 307, 410, 512, 683, 820, 1024),
    "10000" = c(1, 2, 10, 50, 100, 200, 500, 1000, 1500, 2000, 2500, 3333, 4000, 4999)
  )
  grid <- designs()
  expect_equal(sort(unique(grid$n)), as.numeric(names(expected)))
  for (id in names(expected)) {
    n <- as.integer(id)
    k <- expected[[id]]
    expect_equal(sort(grid$m[grid$n == n]), sort(c(k, n - k)))
  }
  expect_true(all(2 * grid$m != grid$n))
  expect_false(anyDuplicated(grid[c("n", "m")]) > 0)
})

test_that("a small timing advantage or a single fast seed cannot justify a switch", {
  # Compare four elapsed times using the same seeds in both methods.
  # Require a 5% reduction in median time and wins on at least three seeds.
  a <- rep(100, 4)
  expect_true(benefit(a, c(91, 95, 95, 102)))
  expect_false(benefit(a, rep(96, 4)))
  expect_false(benefit(a, c(50, 51, 103, 104)))
  # Median times and the median of paired ratios can disagree.
  expect_false(benefit(c(1, 10, 10, 100), c(0.1, 9, 11, 20)))
  expect_error(benefit(a, c(90, 90, NA, 90)))
  expect_error(benefit(a, c(90, 90, 0, 90)))
  expect_error(benefit(a, c(90, 90, 90)))
})

test_that("we stop at the first unsupported count on either computer", {
  # Count 8 is faster again. Reporting 8 as a threshold would
  # recommend reuse at 4 even though it failed on Koelsch.
  x <- data.frame(k = c(8, 1, 4, 2), laptop = TRUE,
                  koelsch = c(TRUE, TRUE, FALSE, TRUE))
  expect_equal(prefix(x), 2)
  x$laptop[x$k == 1] <- FALSE
  expect_equal(prefix(x), 0)
  x$laptop <- x$koelsch <- TRUE
  expect_equal(prefix(x), 8)
  expect_error(prefix(rbind(x, x[1, ])))
  x$laptop[1] <- NA
  expect_error(prefix(x))
})

test_that("we choose from 1000 draws before evaluating at 10000", {
  # Keep returning labels separate from computing a p-value.
  # Selecting controls also requires visiting the surviving treated units.
  x <- expand.grid(n = 100, k = c(1, 2, 5), task = c("labels", "test"),
                   arm = c("treated", "control"), B = c(1000, 10000),
                   stringsAsFactors = FALSE)
  x$laptop <- x$koelsch <- TRUE
  x$koelsch[x$B == 1000 & x$task == "labels"] <- FALSE
  x$laptop[x$B == 1000 & x$arm == "control" & x$k == 5] <- FALSE
  x$laptop[x$B == 10000 & x$k == 2] <- FALSE
  ans <- thresholds(x)
  expect_equal(nrow(ans), 4L)
  expect_equal(sort(ans$chosen[ans$task == "labels"]), c(0, 0))
  expect_equal(subset(ans, task == "test" & arm == "control")$chosen, 2)
  expect_equal(subset(ans, task == "test" & arm == "treated")$chosen, 5)
  expect_equal(subset(ans, task == "test")$confirmed, c(1, 1))
  # Even a perfect second run cannot expand the first recommendation.
  expect_equal(subset(ans, task == "test" & arm == "treated")$later, "5")
  x$laptop[x$B == 10000] <- TRUE
  perfect <- thresholds(x)
  expect_equal(subset(perfect, task == "labels")$confirmed, c(0, 0))
  expect_equal(subset(perfect, task == "test" & arm == "control")$confirmed, 2)
  expect_equal(subset(perfect, task == "test" & arm == "treated")$confirmed, 5)
  # No confirmation may be claimed for an untested combination.
  expect_error(thresholds(x[-1, ]))
})

test_that("pairing follows the seed when worker order changes", {
  x <- data.frame(n = 100, m = 2, task = "test", B = 1000,
                  seed = rep(911:914, 2), build = rep(c("baseline", "reuse"), each = 4),
                  elapsed = c(100, 110, 120, 130, 105, 115, 90, 95))
  # Sorting each method by elapsed time would give four wins.
  ans <- compare_times(x[c(8, 2, 7, 3, 1, 5, 4, 6), ])
  expect_equal(ans$wins, 2L)
  expect_false(ans$better)
  expect_equal(ans$baseline, 115)
  expect_equal(ans$reuse, 100)
  expect_error(compare_times(x[-1, ]))
  expect_error(compare_times(rbind(x, x[1, ])))
})
