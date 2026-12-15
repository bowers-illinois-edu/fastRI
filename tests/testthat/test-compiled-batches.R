# For the C++ sampler, check which assignments we get from known uniform
# choices. A frequency test alone could miss correlated blocks or draws.
test_that("each uniform choice selects a different pair and retains repeats", {
  # In order of increasing binary codes 3, 5, 6, 9, 10, 12.
  pairs <- cbind(c(1, 1, 0, 0), c(1, 0, 1, 0), c(0, 1, 1, 0),
                 c(1, 0, 0, 1), c(0, 1, 0, 1), c(0, 0, 1, 1))
  set.seed(711)
  choices <- sample.int(6, 1000, replace = TRUE)
  after <- .GlobalEnv$.Random.seed
  expect_setequal(choices, 1:6)
  set.seed(711)
  draw <- complete_randomization_batches(4, 2, 1000, sampler = "cpp")
  z <- draw()
  expect_identical(z, pairs[, choices])
  expect_identical(.GlobalEnv$.Random.seed, after)

  # Treating 1 and 4 ties treating 2 and 3 on the sum but gives a
  # larger range. A researcher can compute either test on the same draws.
  sums <- drop(crossprod(1:4, z))
  ranges <- apply(z, 2, function(x) { diff(range(which(x == 1))) })
  expect_equal((1 + sum(sums >= 5)) / 1001, (1 + sum(choices >= 3)) / 1001)
  expect_equal((1 + sum(ranges >= 3)) / 1001, (1 + sum(choices == 4)) / 1001)
})

test_that("two pairs get independent choices including the observed assignment", {
  # Rows 1 and 3 are a pair. The first factor level occurs in row 2.
  # Reusing a single choice would make only two assignments possible.
  blocks <- factor(c("b", "a", "b", "a", "fixed"), levels = c("a", "b", "fixed"))
  observed <- c(1, 0, 0, 1, 1)
  set.seed(45)
  first <- matrix(sample.int(2, 20000, replace = TRUE) == 1, 2)
  expected <- rbind(first[2, ], first[1, ], !first[2, ], !first[1, ], 1L)
  after <- .GlobalEnv$.Random.seed
  set.seed(45)
  draw <- blocked_randomization_batches(observed, blocks, 10000, 4000,
                                        storage = "integer", sampler = "cpp")
  z <- cbind(draw(2000), draw(), draw())
  expect_identical(z, expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_null(draw())
  expect_equal(ncol(unique(z, MARGIN = 2)), 4)
  expect_true(any(colSums(z != observed) == 0))
})

# Recover the zero-based subset number from the output. The C++ prototype
# does the opposite. Within each group of ten, count all earlier groups
# of choices with fewer treated units, then all earlier binary patterns
# with the same treated count. Every pattern has the same number of
# possible completions in the remaining rows.
subset_number <- function(z) {
  number <- 0
  while (length(z) > 0L) {
    width <- min(10L, length(z))
    rest <- length(z) - width
    k <- sum(z)
    group <- z[seq_len(width)]
    j <- sum(group)
    earlier <- seq_len(j) - 1
    number <- number + sum(choose(width, earlier) * choose(rest, k - earlier))
    # Count smaller masks directly. At most 1024 candidates per group.
    mask <- sum(group * 2^(seq_len(width) - 1))
    previous <- seq_len(mask) - 1L
    if (length(previous)) {
      bits <- matrix(as.integer(intToBits(previous)), nrow = 32L)
      number <- number + sum(colSums(bits) == j) * choose(rest, k - j)
    }
    z <- z[-seq_len(width)]
  }
  number
}

test_that("interleaved blocks of 56 and 57 retain independent unequal allocations", {
  # R's sample.int() rejects populations as large as choose(56, 28).
  # With 12 treated we still have more than 2^32 possible assignments
  # and can compare every subset number with an independent draw.
  count <- choose(56, 12)
  set.seed(901)
  expected <- replicate(25, {
    id <- sample.int(count, 1, replace = TRUE) - 1
    c(id, as.numeric(1:57 %in% sample.int(57, 19)))
  })
  after <- .GlobalEnv$.Random.seed
  expect_true(any(expected[1, ] > 2^32))
  block <- c(rep(1:2, 56), 2, 3, 4)
  z <- as.numeric(c(rep(1:56 <= 12, each = 2), FALSE, TRUE, FALSE))
  z[block == 2] <- as.numeric(1:57 <= 19)
  set.seed(901)
  draw <- blocked_randomization_batches(z, block, 25, 12, sampler = "cpp")
  actual <- cbind(draw(), draw(), draw())
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_true(all(actual %in% 0:1))
  expect_equal(unname(rowsum(actual, block)), matrix(c(12, 19, 1, 0), 4, 25))
  ids <- apply(actual[block == 1, ], 2, subset_number)
  expect_equal(ids, expected[1, ], tolerance = 0)
  expect_identical(actual[block == 2, ], expected[-1, ])
})

test_that("a balanced block of 56 preserves odd and even IDs above 2^52", {
  # R can represent each ID even though sample.int() rejects this
  # population size. Count subsets by the number treated in each half.
  count <- sum(choose(28, 0:28)^2)
  expect_equal(count, 7648690600760440, tolerance = 0)
  set.seed(209)
  draw <- complete_randomization_batches(56, 28, 32, sampler = "cpp")
  z <- draw()
  expect_true(all(z %in% 0:1))
  expect_true(all(colSums(z) == 28))
  ids <- apply(z, 2, subset_number)
  expect_true(all(ids >= 0 & ids < count))
  expect_setequal(ids[ids > 2^52] %% 2, 0:1)
  expect_true(any(ids < count / 2))
})

# Above 56 units with half treated, start with fair labels and correct
# the count by sampling rows uniformly until enough eligible rows switch.
# Decode the random integers with base R independently of the C++ masks.
balanced_reference <- function(n) {
  words <- sample.int(2^30, ceiling(n / 30), replace = TRUE) - 1L
  digits <- matrix(as.integer(intToBits(words)), 32L)
  z <- digits[1:30, , drop = FALSE][seq_len(n)]
  excess <- sum(z) - n / 2
  while (excess != 0) {
    row <- sample.int(n, 1L, replace = TRUE)
    if (z[row] == as.integer(excess > 0)) {
      z[row] <- 1L - z[row]
      excess <- excess - sign(excess)
    }
  }
  z
}

test_that("balanced blocks use separate fair labels and discard unused bits", {
  # The two varying blocks end on different sides of 60. Neither should
  # inherit spare labels or a correction from a neighboring block.
  block <- c(rep(1:2, 58), rep(2, 4))
  z <- c(rep(c(1, 1, 0, 0), 29), 1, 1, 0, 0)
  set.seed(712)
  expected <- replicate(31, {
    x <- integer(length(z))
    x[block == 1] <- balanced_reference(58)
    x[block == 2] <- balanced_reference(62)
    x
  })
  after <- .GlobalEnv$.Random.seed
  set.seed(712)
  draw <- blocked_randomization_batches(z, block, 31, 15, "integer", sampler = "cpp")
  expect_identical(cbind(draw(), draw(), draw()), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("large designs draw only the requested columns with either storage type", {
  # Retaining every assignment of a 100,000 by 10,000 study would take
  # 8 GB in doubles. Here the caller stops after three assignments.
  for (storage in c("integer", "double")) {
    set.seed(35)
    before <- .GlobalEnv$.Random.seed
    draw <- complete_randomization_batches(100000, 50000, 10000,
                                            storage = storage, sampler = "cpp")
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_error(draw(11), "batch_size")
    expect_equal(dim(draw(0)), c(100000, 0))
    expect_identical(.GlobalEnv$.Random.seed, before)
    actual <- cbind(draw(1), draw(2))
    after <- .GlobalEnv$.Random.seed
    expect_type(actual, storage)
    expect_equal(colSums(actual), rep(50000, 3))
    set.seed(35)
    expected <- replicate(3, balanced_reference(100000))
    storage.mode(expected) <- storage
    expect_identical(actual, expected)
    expect_identical(after, .GlobalEnv$.Random.seed)
  }
})

test_that("fixed blocks and empty requests leave the next random draw unchanged", {
  set.seed(702)
  before <- .GlobalEnv$.Random.seed
  draw <- blocked_randomization_batches(c(1, 0, 1, 0), rep(1:2, 2), 3, 2,
                                        sampler = "cpp")
  expect_identical(draw(), matrix(c(1, 0, 1, 0), 4, 2))
  expect_identical(draw(), matrix(c(1, 0, 1, 0), 4, 1))
  expect_null(draw())
  expect_equal(dim(draw(0)), c(4, 0))
  expect_null(complete_randomization_batches(8, 4, 0, sampler = "cpp")())
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_error(complete_randomization_batches(8, 4, 1, sampler = "unknown"), "sampler")
})

test_that("unequal allocations span the first ten units and the last unit", {
  # Number all 55 subsets explicitly. Among the first ten rows, fewer
  # treated come first. Break ties by the binary code of those ten rows.
  for (m in c(2, 9)) {
    choices <- combn(11, m, function(x) { as.numeric(1:11 %in% x) })
    first <- choices[1:10, ]
    index <- order(colSums(first), drop(crossprod(2^(0:9), first)))
    set.seed(130)
    ids <- sample.int(55, 1000, replace = TRUE)
    expect_setequal(ids, 1:55)
    set.seed(130)
    draw <- complete_randomization_batches(11, m, 1000, sampler = "cpp")
    expect_identical(draw(), choices[, index[ids]])
  }
})

test_that("requests preserve the same mixed design and random state at each stop", {
  # A short unequal block, a large balanced block and a large unequal
  # block use three different methods in each assignment. Compare with
  # the result of stopping after exactly that many complete assignments.
  block <- rep(1:3, c(11, 62, 57))
  z <- c(rep(1:0, c(2, 9)), rep(1:0, 31), rep(1:0, c(55, 2)))
  for (storage in c("integer", "double")) {
    for (stop_at in c(2, 6, 7)) {
      set.seed(644)
      whole <- blocked_randomization_batches(z, block, stop_at, sampler = "cpp")
      expected <- whole()
      storage.mode(expected) <- storage
      state <- .GlobalEnv$.Random.seed
      set.seed(644)
      draw <- blocked_randomization_batches(z, block, 7, 4, storage, sampler = "cpp")
      actual <- draw(2)
      if (stop_at >= 6) {
        actual <- cbind(actual, draw(0), draw())
      }
      if (stop_at == 7) {
        last <- draw()
        expect_identical(dim(last), c(length(z), 1L))
        actual <- cbind(actual, last)
        expect_null(draw())
      }
      expect_identical(actual, expected)
      expect_identical(.GlobalEnv$.Random.seed, state)
    }
  }
})

test_that("existing calls keep the R sampler and its seeded results", {
  for (make in list(
    function(...) { complete_randomization_batches(62, 31, 7, ...) },
    function(...) { blocked_randomization_batches(rep(1:0, 5), rep(1:2, each = 5), 7, ...) }
  )) {
    set.seed(401)
    expected <- make()()
    state <- .GlobalEnv$.Random.seed
    set.seed(401)
    expect_identical(make(sampler = "R")(), expected)
    expect_identical(.GlobalEnv$.Random.seed, state)
  }
})

test_that("changing to the old nonuniform rounding method cannot bias C++ draws", {
  # Check at draw time since callers can change the sampling method
  # after creating the generator. Restore R's settings even on failure.
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()[3]
  on.exit({
    suppressWarnings(RNGkind(sample.kind = kind))
    if (is.null(old)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(604)
  draw <- complete_randomization_batches(56, 28, 1, sampler = "cpp")
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  before <- .GlobalEnv$.Random.seed
  expect_error(draw(), "Rejection")
  expect_identical(.GlobalEnv$.Random.seed, before)
  RNGkind(sample.kind = "Rejection")
  expect_equal(dim(draw()), c(56, 1))
  expect_null(draw())
})
