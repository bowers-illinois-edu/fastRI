# The budget counts entries in a double matrix. These tests use the
# number of columns actually returned so they also check the generator.
test_that("the default takes as many complete columns as fit in a million entries", {
  set.seed(308)
  # Three columns at 300,001 units need 900,003 entries. Four need
  # 1,200,004. Requesting four draws leaves one for the final batch.
  next_batch <- complete_randomization_batches(300001L, 2L, nperm = 4L)
  first <- next_batch()
  last <- next_batch()
  expect_equal(dim(first), c(300001, 3))
  expect_equal(dim(last), c(300001, 1))
  expect_equal(colSums(first), rep(2, 3))
  expect_equal(sum(last), 2)
  expect_null(next_batch())
})

test_that("one draw is possible even when a column exceeds the budget", {
  set.seed(309)
  for (n in c(1000000L, 1000001L)) {
    next_batch <- complete_randomization_batches(n, 1L, nperm = 2L)
    expect_equal(dim(next_batch()), c(n, 1))
    expect_equal(dim(next_batch()), c(n, 1))
    expect_null(next_batch())
  }
})

test_that("the default and an override use the same draws in the same order", {
  # Exactly 1,000 columns fit at n = 1,000. The override deliberately
  # exceeds the default. A different split must not change the experiment.
  set.seed(310)
  next_batch <- complete_randomization_batches(1000L, 500L, nperm = 1001L)
  first <- next_batch()
  last <- next_batch()
  expect_equal(dim(first), c(1000, 1000))
  expect_equal(dim(last), c(1000, 1))
  expect_null(next_batch())

  set.seed(310)
  custom <- complete_randomization_batches(1000L, 500L, 1001L, batch_size = 1001L)
  expect_identical(custom(), cbind(first, last))
  expect_null(custom())
})

test_that("the default stops at the requested number of draws", {
  set.seed(311)
  next_batch <- complete_randomization_batches(4L, 2L, nperm = 7L)
  expect_equal(dim(next_batch()), c(4, 7))
  expect_null(next_batch())
  empty <- complete_randomization_batches(4L, 2L, nperm = 0L)
  expect_null(empty())
})
