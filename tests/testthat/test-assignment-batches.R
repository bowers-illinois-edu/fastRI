# These columns give the six equally likely ways to treat two of four units.
# The third and fourth columns tie on the rank sum but differ on a second
# score. Removing a duplicate sum or reordering just one score changes the test.
test_that("replaying assignments keeps ties and the pairing of scores", {
  assignments <- utils::combn(4, 2, function(pair) {
    as.numeric(1:4 %in% pair)
  })
  next_batch <- assignment_batches(assignments, batch_size = 3L)
  first <- next_batch()
  second <- next_batch()
  expect_identical(first, assignments[, 1:3])
  expect_identical(second, assignments[, 4:6])
  expect_null(next_batch())

  scores <- cbind(1:4, c(0, 0, 1, 3))
  sums <- rbind(crossprod(first, scores), crossprod(second, scores))
  expect_equal(sums[, 1], c(3, 4, 5, 5, 6, 7))
  expect_equal(sums[, 2], c(0, 1, 3, 1, 3, 4))
  expect_equal(sum(sums[, 1] == 5), 2)
  expect_equal(mean(sums[, 1] >= 5), 4 / 6)
  expect_equal(mean(sums[, 1] >= 7), 1 / 6)
})

test_that("repeated draws count again and a last single column stays a matrix", {
  # In a random sample, the same assignment can occur more than once.
  # Replacing it with another draw would change the comparison with 7.
  high <- c(0, 0, 1, 1)
  low <- 1 - high
  draws <- cbind(high, low, high, deparse.level = 0)
  next_batch <- assignment_batches(draws, batch_size = 2L)
  first <- next_batch()
  last <- next_batch()
  expect_identical(first, draws[, 1:2])
  expect_identical(last, draws[, 3, drop = FALSE])
  expect_equal(mean(crossprod(1:4, cbind(first, last)) >= 7), 2 / 3)
  expect_null(next_batch())
})
