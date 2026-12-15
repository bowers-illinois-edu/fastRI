# Other packages must be able to call all three without using :::.
test_that("the three batch constructors are public", {
  constructors <- c("complete_randomization_batches",
                    "blocked_randomization_batches", "assignment_batches")
  expect_setequal(intersect(getNamespaceExports("fastRI"), constructors), constructors)
})

# Generate seven draws in one call, then ask for 2, 4 and 1. Changing
# storage or call boundaries must preserve the assignment for every
# statistic on every draw, not just the number treated.
check_requests <- function(make_draw) {
  set.seed(701)
  reference <- make_draw(7L)()
  expect_type(reference, "double")
  final <- .GlobalEnv$.Random.seed
  set.seed(701)
  invisible(make_draw(2L, nperm = 2L)())
  after_two <- .GlobalEnv$.Random.seed
  for (storage in c("double", "integer")) {
    expected <- reference
    storage.mode(expected) <- storage
    set.seed(701)
    draw <- make_draw(4L, storage = storage)
    expect_identical(draw(2L), expected[, 1:2, drop = FALSE])
    # A caller who stops here must not pay for two unused random draws.
    expect_identical(.GlobalEnv$.Random.seed, after_two)
    before <- .GlobalEnv$.Random.seed
    expect_identical(draw(0L), expected[, FALSE, drop = FALSE])
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_identical(draw(), expected[, 3:6, drop = FALSE])
    expect_identical(draw(3L), expected[, 7, drop = FALSE])
    expect_null(draw())
    expect_null(draw(1L))
    expect_identical(draw(0), expected[, FALSE, drop = FALSE])
    expect_identical(.GlobalEnv$.Random.seed, final)
  }
}

test_that("complete randomization preserves assignments across requests and storage", {
  check_requests(function(size, nperm = 7L, ...) {
    complete_randomization_batches(10, 3, nperm, size, ...)
  })
})

test_that("a long study of pairs can stop after a single assignment", {
  # 25,000 pairs times 100,000 draws exceeds the largest R integer,
  # although the caller needs space for just 50,000 indicators.
  pairs <- 25000L
  set.seed(707)
  first <- as.integer(sample.int(2, pairs, replace = TRUE) == 1)
  expected <- matrix(c(first, 1L - first), ncol = 1L)
  state <- .GlobalEnv$.Random.seed
  set.seed(707)
  draw <- blocked_randomization_batches(rep(1:0, each = pairs),
                                        rep(seq_len(pairs), 2), 100000L,
                                        batch_size = 1L, storage = "integer")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, state)
})

test_that("a single fixed block preserves the next experiment's random draws", {
  # Every unit keeps its treatment. No random choice is needed.
  for (value in 0:1) {
    z <- rep(value, 4)
    set.seed(708)
    state <- .GlobalEnv$.Random.seed
    complete <- complete_randomization_batches(4, sum(z), 2, storage = "integer")
    blocked <- blocked_randomization_batches(z, rep(1, 4), 2, storage = "integer")
    expect_identical(complete(), matrix(z, 4, 2))
    expect_identical(blocked(), matrix(z, 4, 2))
    expect_identical(.GlobalEnv$.Random.seed, state)
  }
})

test_that("storage and requests preserve both paired and unequal block draws", {
  # The pairs use the table of subsets. The unequal blocks require
  # separate sampling and include fixed treated and control units.
  check_requests(function(size, nperm = 7L, ...) {
    blocked_randomization_batches(c(1, 0, 0, 1), c(1, 2, 1, 2), nperm, size, ...)
  })
  check_requests(function(size, nperm = 7L, ...) {
    z <- c(1, 0, 0, 1, 1, 0, 1)
    block <- c(1, 2, 1, 2, 3, 4, 2)
    blocked_randomization_batches(z, block, nperm, size, ...)
  })
})

test_that("two interleaved blocks each get a uniform choice of two of four", {
  # List the six possible treated pairs independently of block_patterns().
  pairs <- list(c(1, 2), c(1, 3), c(1, 4), c(2, 3), c(2, 4), c(3, 4))
  set.seed(705)
  ids <- matrix(sample.int(6, 40, replace = TRUE), nrow = 2)
  expected <- matrix(0L, 8, 20)
  for (j in 1:20) {
    expected[2 * pairs[[ids[1, j]]] - 1, j] <- 1L
    expected[2 * pairs[[ids[2, j]]], j] <- 1L
  }
  set.seed(705)
  draw <- blocked_randomization_batches(rep(1:0, each = 4), rep(1:2, 4),
                                        20, 10, storage = "integer")
  expect_identical(cbind(draw(3), draw(), draw()), expected)
})

test_that("riposte can reserve its entire first batch for the observation", {
  z <- c(1L, 0L, 0L, 1L)
  set.seed(702)
  # Randomly drawing the observation again contributes a second tie.
  reference <- replicate(2, {
    positions <- sample.int(2, 2, replace = TRUE)
    as.integer(1:4 %in% (positions + c(0, 2)))
  })
  set.seed(702)
  before <- .GlobalEnv$.Random.seed
  draw <- blocked_randomization_batches(z, c(1, 1, 2, 2), 2, 1, storage = "integer")
  first <- cbind(z, draw(0), deparse.level = 0)
  expect_identical(first, matrix(z, ncol = 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
  all_draws <- cbind(first, draw(), draw())
  expect_identical(all_draws[, 2:3], reference)
  scores <- drop(crossprod(c(2, 0, 0, 1), all_draws))
  expect_equal(mean(scores >= scores[1]), 2/3)
  expect_null(draw())
})

test_that("replay preserves ties, repeated columns, labels and position", {
  # Two copies of the large sum give an upper tail of 2/3. Treating
  # the repeated draw as redundant would give 1/2 instead.
  Z <- cbind(high = c(0L, 0L, 1L, 1L), low = c(1L, 1L, 0L, 0L))
  Z <- Z[, c(1, 2, 1)]
  rownames(Z) <- letters[1:4]
  set.seed(703)
  before <- .GlobalEnv$.Random.seed
  draw <- assignment_batches(Z, batch_size = 2)
  first <- draw(1)
  expect_identical(draw(0), Z[, FALSE, drop = FALSE])
  actual <- cbind(first, draw())
  expect_identical(actual, Z)
  expect_equal(mean(crossprod(1:4, actual) >= 7), 2/3)
  expect_null(draw(2))
  expect_identical(draw(0), Z[, FALSE, drop = FALSE])
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("invalid requests consume no assignments or random numbers", {
  Z <- diag(3)
  for (make_draw in list(
    function() { complete_randomization_batches(3, 1, 3, 2) },
    function() { blocked_randomization_batches(c(1, 0, 1), c(1, 1, 2), 3, 2) },
    function() { assignment_batches(Z, 2) }
  )) {
    set.seed(704)
    expected <- make_draw()()
    set.seed(704)
    draw <- make_draw()
    before <- .GlobalEnv$.Random.seed
    # A generator that rejects any argument at all should fail this test.
    expect_equal(ncol(draw(0)), 0L)
    for (bad in list(-1, 0.5, NA_real_, Inf, c(1, 2), 3)) {
      expect_error(draw(bad))
    }
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_identical(draw(), expected)
  }
  expect_error(complete_randomization_batches(4, 2, 7, storage = "raw"), "storage")
  expect_error(blocked_randomization_batches(c(1, 0), 1:2, 7, storage = "raw"), "storage")
})

test_that("saved C++ generators resume with the same draws and RNG state", {
  # Saving a generator should preserve its position, even though R
  # cannot save the address of a compiled function for a later session.
  z <- c(1, 0, 1, 0, 0, 1, 1)
  block <- c(1, 2, 2, 1, 3, 3, 2)
  for (method in c("cpp", "cpp_pairs")) {
    set.seed(708)
    draw <- blocked_randomization_batches(z, block, 7, 5, sampler = method)
    expect_identical(ncol(draw(3)), 3L)
    resumed <- unserialize(serialize(draw, NULL))

    # The random state belongs to the R session. Restore it separately.
    set.seed(709)
    expected <- draw()
    state <- .GlobalEnv$.Random.seed
    set.seed(709)
    actual <- resumed()
    expect_identical(ncol(actual), 4L)
    expect_identical(actual, expected)
    expect_identical(.GlobalEnv$.Random.seed, state)
    expect_null(resumed())
  }
})
