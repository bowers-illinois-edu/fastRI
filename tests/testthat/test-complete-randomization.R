# With two of four units treated, there are six possible assignments.
# Seven draws must include a repeat. They should reproduce the uniform
# subsets from sample.int() in order, including any repeated columns.
test_that("batch size leaves the random assignments and their order unchanged", {
  set.seed(42)
  reference <- replicate(7, {
    treated <- sample.int(4, 2, replace = FALSE)
    as.numeric(1:4 %in% treated)
  })
  for (size in c(1L, 2L, 3L, 7L, 10L)) {
    set.seed(42)
    next_batch <- complete_randomization_batches(
      n = 4, m = 2, nperm = 7, batch_size = size
    )
    for (first in seq.int(1L, 7L, by = size)) {
      last <- min(first + size - 1L, 7L)
      batch <- next_batch()
      expect_equal(batch, reference[, first:last, drop = FALSE])
    }
    expect_null(next_batch())
    expect_null(next_batch())
  }
})

test_that("only requested assignments consume random numbers", {
  # A caller may stop after one batch. Drawing everything at construction
  # or drawing a full batch for the last column changes later random draws.
  set.seed(25)
  start <- .GlobalEnv$.Random.seed
  invisible(sample.int(9, 4))
  invisible(sample.int(9, 4))
  after_two <- .GlobalEnv$.Random.seed
  invisible(sample.int(9, 4))
  after_three <- .GlobalEnv$.Random.seed

  set.seed(25)
  next_batch <- complete_randomization_batches(9, 4, nperm = 3, batch_size = 2)
  expect_identical(.GlobalEnv$.Random.seed, start)
  expect_equal(dim(next_batch()), c(9, 2))
  expect_identical(.GlobalEnv$.Random.seed, after_two)
  expect_equal(dim(next_batch()), c(9, 1))
  expect_identical(.GlobalEnv$.Random.seed, after_three)
  expect_null(next_batch())
  expect_identical(.GlobalEnv$.Random.seed, after_three)
})

test_that("every draw respects the treated count, even with one possible assignment", {
  # One treated or one control also tests whether a single index gets
  # mistaken for the number of units from which to sample.
  set.seed(12)
  for (m in c(0L, 1L, 4L, 5L)) {
    next_batch <- complete_randomization_batches(5, m, nperm = 3, batch_size = 2)
    first <- next_batch()
    last <- next_batch()
    expect_equal(dim(first), c(5, 2))
    expect_equal(dim(last), c(5, 1))
    draws <- cbind(first, last)
    expect_true(all(draws %in% c(0, 1)))
    expect_equal(colSums(draws), rep(m, 3))
    expect_null(next_batch())
  }
})

test_that("impossible treatment counts and invalid batch sizes fail before a draw", {
  # R can silently truncate fractional sample sizes. That would change
  # the design specified by the caller.
  for (m in c(-1, 1.5, 5, NA_real_)) {
    expect_error(complete_randomization_batches(4, m, 7, 2), "treated|`m`")
  }
  for (size in c(0, -1, 1.5, Inf, NA_real_)) {
    expect_error(complete_randomization_batches(4, 2, 7, size), "batch_size")
  }
})
