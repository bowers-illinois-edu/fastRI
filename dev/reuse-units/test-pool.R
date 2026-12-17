# The probe calls the same C++ removal and restoration functions as
# the private build. Force all possible positions, including choosing
# the final available slot and choosing the same position repeatedly.
library(testthat)
dyn.load(paste0("probe", .Platform$dynlib.ext))

test_that("every ordered triple leaves the original list for the next draw", {
  paths <- as.matrix(expand.grid(1:6, 1:5, 1:4))
  # Use the first six slots of a wider list. Return one row per path
  # with three selections, three survivors and the entire restored list.
  # Initialize once, before the first path, in the C++ probe.
  out <- .Call("exercise_pool", unname(paths), 6L, 9L)
  expect_identical(dim(out), c(120L, 15L))
  restored <- matrix(rep(1:9, each = 120L), nrow = 120L)
  expect_identical(out[, 7:15], restored)
  # Starting with a new list each time gives a reference independent
  # of how the private implementation stores and restores positions.
  expected <- t(apply(paths, 1, function(pos) {
    rows <- 1:6
    selected <- integer(3)
    for (i in 1:3) {
      selected[i] <- rows[pos[i]]
      rows[pos[i]] <- rows[length(rows)]
      rows <- rows[-length(rows)]
    }
    c(selected, rows)
  }))
  expect_identical(out[, 1:6], unname(expected))
  expect_equal(nrow(unique(out[, 1:3])), 120)
  # Each of the 20 possible treated groups can occur in 3! orders.
  groups <- apply(out[, 1:3], 1, function(ids) { paste(sort(ids), collapse = ",") })
  expect_equal(as.integer(table(groups)), rep(6L, 20))
})
