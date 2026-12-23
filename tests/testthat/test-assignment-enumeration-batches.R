test_that("requests can cross block boundaries without losing a column", {
  set.seed(818)
  before <- .GlobalEnv$.Random.seed
  # Three independent pairs. The second call must continue partway
  # through the eight assignments, even after a rejected request.
  z <- rep(1:0, 3)
  b <- rep(1:3, each = 2)
  reference <- enum_reference(z, list(1:2, 3:4, 5:6))
  full <- enum_check(z, reference, c(8, 3), strata = b)
  for (storage in c("double", "integer")) {
    expected <- full
    storage.mode(expected) <- storage
    draw <- enum_batches(z, 5, strata = b, storage = storage)
    other <- enum_batches(z, 5, strata = b, storage = storage)
    empty <- expected[, FALSE, drop = FALSE]
    expect_identical(draw(0), empty)
    expect_identical(draw(2), expected[, 1:2])
    expect_identical(draw(0), empty)
    for (k in list(-1, 0.5, NA_real_, Inf, 6, c(1, 2))) {
      expect_error(draw(k), "request|batch_size")
    }
    expect_identical(other(), expected[, 1:5])
    expect_identical(draw(), expected[, 3:7])
    expect_identical(draw(3), expected[, 8, drop = FALSE])
    expect_null(draw())
    expect_identical(draw(0), empty)
    expect_null(draw(2))
    expect_identical(other(), expected[, 6:8])
    expect_null(other())
  }
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("invalid designs fail before the caller can request any assignments", {
  z <- c(1, 0, 1, 0)
  # Check the valid case first so a missing constructor cannot pass
  # as an informative error about the design.
  expect_true(is.function(enum_batches(z, 1)))
  expect_error(enum_batches(numeric(), 1), "treatment")
  expect_error(enum_batches(c(1, 2), 1), "treatment")
  expect_error(enum_batches(c(1, NA), 1), "treatment")
  expect_error(enum_batches(z, 1, strata = c(1, 2, 1, NA)), "strata|block")
  expect_error(enum_batches(z, 1, strata = 1:3), "strata|block")
  expect_error(enum_batches(z, 1, clusters = c(1, 2, NA, 2)), "cluster")
  expect_error(enum_batches(z, 1, clusters = c(1, 1, 2, 2)), "treatment")
  expect_error(enum_batches(z, 1, strata = 1:4, clusters = c(1, 2, 1, 2)),
               "block|strata")
  expect_error(enum_batches(z, 0), "batch_size")
  expect_error(enum_batches(z, 1.5), "batch_size")
  expect_error(enum_batches(z, 2, storage = "raw"), "storage")
})

test_that("the assignment, total work and batch limits apply separately", {
  # Two pairs of schools, seven pupils. Four assignments require 28
  # pupil labels in total. Two columns at a time require 14 entries.
  id <- c(1, 2, 1, 3, 4, 3, 3)
  z <- c(1, 0, 0, 1)
  b <- c(1, 1, 2, 2)
  reference <- enum_reference(z, list(1:2, 3:4))[id, ]
  for (storage in c("integer", "double")) {
    bytes <- if (storage == "integer") { 14 * 4 } else { 14 * 8 }
    make <- function(count = 4, work = 28, space = bytes) {
      enum_batches(z[id], 2, strata = b[id], clusters = id, storage = storage,
                   max_assignments = count, max_labels = work,
                   max_batch_bytes = space)
    }
    expected <- reference
    storage.mode(expected) <- storage
    actual <- enum_collect(make(), 4, 2, 7)
    expect_identical(enum_sorted(actual), enum_sorted(expected))
    expect_error(make(count = 3), "exceed.*max_assignments|max_assignments.*exceed")
    expect_error(make(work = 27), "exceed.*max_labels|max_labels.*exceed")
    expect_error(make(space = bytes - 1), "exceed.*max_batch_bytes|max_batch_bytes.*exceed")
  }
})

test_that("the limit applies to the number of distinct treated pairs", {
  # There are 4 * 3 ordered choices but only 4 * 3 / 2 assignments.
  # We count each pair once, regardless of which unit we choose first.
  z <- c(1, 0, 1, 0)
  draw <- enum_batches(z, 2, max_assignments = 6)
  actual <- enum_collect(draw, 6, 2, 4)
  expect_identical(enum_sorted(actual), enum_sorted(enum_reference(z)))
  expect_error(enum_batches(z, 2, max_assignments = 5),
               "exceed.*max_assignments|max_assignments.*exceed")
})

test_that("one enormous block or a product of small counts cannot wrap to zero", {
  # Both designs exceed the assignment budget. Never request even a
  # first column. A 64-bit product would overflow at 64 pairs.
  set.seed(819)
  before <- .GlobalEnv$.Random.seed
  z <- rep(1:0, 64)
  for (b in list(NULL, rep(1:64, each = 2))) {
    expect_error(enum_batches(z, 1, strata = b, max_assignments = 1000),
                 "exceed.*max_assignments|max_assignments.*exceed")
  }
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("empty input fails on treatment even with the default batch size", {
  expect_error(.exact_assignment_batches(numeric()), "treatment")
})
