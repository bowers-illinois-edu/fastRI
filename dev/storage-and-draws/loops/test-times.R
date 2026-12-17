# Use the original switch from the previous experiment as a reference.
# Match by design and seed, since each build runs in its own process.
library(testthat)
x <- read.csv("times.csv")
old <- read.csv("../times.csv")
test_that("we repeated all 22 whole tests for three builds and three seeds", {
  expect_setequal(x$build, c("baseline", "switch", "loops"))
  expect_setequal(x$seed, 901:903)
  expect_equal(length(unique(x$id)), 22L)
  expect_true(all(table(x$id, x$seed, x$build) == 1))
  expect_true(all(x$B == 10000 & x$elapsed > 0 & x$cpu > 0))
  expect_equal(x$p, (x$hits + 1) / (x$B + 1), tolerance = 1e-14)
  # Positions in the raw file distinguish the order of processes.
  expect_identical(x$seed, rep(901:903, each = 66))
  expect_identical(x$position, rep(1:22, 9))
  groups <- rle(as.character(x$build))
  expect_equal(groups$lengths, rep(22L, 9))
  for (build in unique(x$build)) {
    expect_equal(sort((which(groups$values == build) - 1L) %% 3L), 0:2)
  }
})

test_that("moving the choice preserves all ordered sums, ties and final RNG states", {
  results <- function(d, name) {
    fields <- c("id", "seed", "position", "units", "treated", "strata", "method",
                "observed", "ties", "hits", "hash", "rng")
    z <- d[d$build == name, fields]
    z <- z[order(z$id, z$seed), ]
    rownames(z) <- NULL
    z
  }
  expect_identical(results(x, "baseline"), results(old, "baseline"))
  expect_identical(results(x, "switch"), results(old, "switch"))
  expect_identical(results(x, "loops"), results(x, "switch"))
})
