# The observed assignment gives the treated count in each stratum.
# Each returned column is a fresh draw. The caller decides whether to
# include the observed assignment in a test.
#
# Units 1 and 3 form a pair. Units 2, 4 and 5 form a triple. A uniform
# choice from each, independently, gives these six equiprobable columns.
pair_and_triple <- cbind(
  c(1, 1, 0, 0, 0), c(1, 0, 0, 1, 0), c(1, 0, 0, 0, 1),
  c(0, 1, 1, 0, 0), c(0, 0, 1, 1, 0), c(0, 0, 1, 0, 1)
)

test_that("the pair and triple give two ties and an upper tail of five sixths", {
  # Check the reference independently. For example, treating 1 and 3
  # gives the right total but violates both blocks' treated counts.
  expect_equal(ncol(unique(pair_and_triple, MARGIN = 2)), 2 * 3)
  expect_true(all(colSums(pair_and_triple[c(1, 3), ]) == 1))
  expect_true(all(colSums(pair_and_triple[c(2, 4, 5), ]) == 1))
  sums <- as.vector(crossprod(1:5, pair_and_triple))
  expect_equal(sums, c(3, 5, 6, 5, 7, 8))
  expect_equal(sum(sums == 5), 2)
  expect_equal(mean(sums >= 5), 5 / 6)
})

test_that("interleaved blocks reproduce independent uniform choices in row order", {
  # The first three columns have unit 1 treated, the last three unit 3.
  # Within each group, column positions correspond to units 2, 4 and 5.
  # Each column has probability (1/2) * (1/3). Compare draws directly,
  # so no test depends on frequencies being close to 1/6 in a small sample.
  set.seed(123)
  columns <- replicate(20, {
    pair <- sample.int(2, 1)
    triple <- sample.int(3, 1)
    (pair - 1) * 3 + triple
  })
  expected <- pair_and_triple[, columns]
  set.seed(123)
  next_batch <- blocked_randomization_batches(
    treatment = pair_and_triple[, 2], strata = c(1, 2, 1, 2, 2),
    nperm = 20, batch_size = 10
  )
  expect_equal(next_batch(), expected[, 1:10])
  expect_equal(next_batch(), expected[, 11:20])
  expect_null(next_batch())
})

test_that("each matched pair gets its own choice on every draw", {
  # Choosing the same position for all three pairs would preserve every
  # treated count but permit only two of the eight possible assignments.
  strata <- rep(1:3, 2)
  treatment <- c(1, 0, 1, 0, 1, 0)
  set.seed(425)
  reference <- replicate(17, {
    first <- as.numeric(sample.int(2, 3, replace = TRUE) == 1)
    c(first, 1 - first)
  })
  for (size in c(1L, 4L, 17L)) {
    set.seed(425)
    next_batch <- blocked_randomization_batches(treatment, strata, 17, size)
    for (start in seq.int(1, 17, by = size)) {
      end <- min(start + size - 1, 17)
      expect_equal(next_batch(), reference[, start:end, drop = FALSE])
    }
    expect_null(next_batch())
  }
})

test_that("unequal blocks keep their own treatment fractions and fixed units", {
  # Labels are interleaved and one factor level has no units. Half of A,
  # two thirds of B and two fifths of C receive treatment. All of D and
  # none of E receive it. F is a singleton.
  strata <- factor(c("A", "C", "B", "C", "D", "A", "E", "C",
                     "B", "F", "C", "D", "E", "B", "C"), levels = LETTERS[1:7])
  treatment <- c(1, 0, 1, 1, 1, 0, 0, 0, 1, 1, 1, 1, 0, 0, 0)
  set.seed(832)
  next_batch <- blocked_randomization_batches(treatment, strata, nperm = 31)
  draws <- next_batch()
  expect_equal(dim(draws), c(15, 31))
  expect_true(all(draws %in% 0:1))
  counts <- c(A = 1, B = 2, C = 2, D = 2, E = 0, F = 1)
  for (label in names(counts)) {
    totals <- colSums(draws[strata == label, , drop = FALSE])
    expect_true(all(totals == counts[[label]]), info = label)
  }
  expect_null(next_batch())
})

test_that("changing batch size preserves mixed-block draws and the next random number", {
  # Include a block where listing all choose(50, 25) subsets is infeasible.
  # The final batch of size one must still have one column.
  strata <- rep(1:4, c(2, 3, 10, 50))
  treatment <- c(1, 0, 0, 1, 1, rep(0:1, 5), rep(1:0, 25))
  set.seed(912)
  whole <- blocked_randomization_batches(treatment, strata, 13, 13)
  expected <- whole()
  after <- .GlobalEnv$.Random.seed
  expect_equal(unname(rowsum(expected, strata)), matrix(c(1, 2, 5, 25), 4, 13))

  set.seed(912)
  before <- .GlobalEnv$.Random.seed
  split_draws <- blocked_randomization_batches(treatment, strata, 13, 6)
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_identical(split_draws(), expected[, 1:6])
  expect_identical(split_draws(), expected[, 7:12])
  expect_identical(split_draws(), expected[, 13, drop = FALSE])
  expect_null(split_draws())
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("one stratum reproduces complete randomization, including partial batches", {
  set.seed(55)
  complete <- complete_randomization_batches(9, 4, 7, 3)
  expected <- list(complete(), complete(), complete())
  set.seed(55)
  blocked <- blocked_randomization_batches(c(rep(1, 4), rep(0, 5)), rep("a", 9), 7, 3)
  for (batch in expected) {
    expect_identical(blocked(), batch)
  }
  expect_null(blocked())
})

test_that("a fixed assignment repeats only as often as requested", {
  z <- c(0, 1, 1)
  strata <- c(1, 2, 2)
  draw <- blocked_randomization_batches(z, strata, 3, 2)
  expect_equal(draw(), matrix(z, 3, 2))
  expect_equal(draw(), matrix(z, 3, 1))
  expect_null(draw())
  empty <- blocked_randomization_batches(z, strata, nperm = 0)
  expect_null(empty())
})

test_that("incomplete block labels and nonbinary treatment cannot change the design", {
  # A missing label could silently remove a unit when splitting the rows.
  expect_error(blocked_randomization_batches(c(0, 1), 1, 2), "strata|length")
  expect_error(blocked_randomization_batches(c(0, 1), c(1, NA), 2), "strata")
  for (value in c(NA, 0.5, 2)) {
    expect_error(blocked_randomization_batches(c(0, value), c(1, 1), 2), "treatment")
  }
})

test_that("each block keeps its size and treated count after fixed blocks drop out", {
  # The factor order differs from both row order and alphabetical order.
  # Removing the fixed blocks must leave the draw for the five-unit block
  # first, even though the first row belongs to the three-unit block.
  strata <- factor(c("A", "B", "C", "A", "D", "C", "C", "A", "C", "C"),
                   levels = c("B", "C", "unused", "D", "A"))
  treatment <- c(1, 1, 0, 0, 0, 1, 0, 0, 1, 0)
  names(treatment) <- paste0("unit", seq_along(treatment))

  # Specify the eligible rows independently of the generator. B is always
  # treated and D is never treated. Neither should consume random numbers.
  set.seed(901)
  expected <- replicate(11, {
    from_C <- c(3, 6, 7, 9, 10)[sample.int(5, 2)]
    from_A <- c(1, 4, 8)[sample.int(3, 1)]
    as.numeric(1:10 %in% c(2, from_C, from_A))
  })
  after <- .GlobalEnv$.Random.seed

  set.seed(901)
  draw <- blocked_randomization_batches(treatment, strata, nperm = 11, batch_size = 5)
  expect_identical(cbind(draw(), draw(), draw()), expected)
  expect_null(draw())
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("the 25-of-50 design preserves the assignment sequence and subsequent draws", {
  # Reproduce the direct subset draws used in the timing comparison.
  # Interleave the rows so a swap of equal-sized blocks changes which
  # units get treatment even though each block still has 25 treated.
  strata <- factor(rep(c("east", "west"), 50), levels = c("west", "east"))
  treatment <- rep(c(1, 1, 0, 0), 25)
  set.seed(902)
  expected <- replicate(13, {
    west <- 2 * sample.int(50, 25)
    east <- 2 * sample.int(50, 25) - 1
    as.numeric(1:100 %in% c(west, east))
  })
  after <- .GlobalEnv$.Random.seed

  for (size in c(1L, 6L, 13L)) {
    set.seed(902)
    draw <- blocked_randomization_batches(treatment, strata, 13, size)
    for (first in seq.int(1, 13, by = size)) {
      last <- min(first + size - 1, 13)
      expect_identical(draw(), expected[, first:last, drop = FALSE])
    }
    expect_null(draw())
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("renaming blocks without changing their order preserves table-based draws", {
  # Both blocks treat two of four units. The six possible pairs are
  # listed once. Renaming a block must not change which pair it receives.
  strata <- factor(rep(c("north", "south"), 4), levels = c("south", "north"))
  renamed <- strata
  levels(renamed) <- c("zone 10", "zone 2")
  treatment <- c(1, 0, 0, 1, 0, 1, 1, 0)
  set.seed(903)
  original <- blocked_randomization_batches(treatment, strata, 17, 17)
  expected <- original()
  after <- .GlobalEnv$.Random.seed

  set.seed(903)
  draw <- blocked_randomization_batches(treatment, renamed, 17, 9)
  expect_identical(cbind(draw(), draw()), expected)
  expect_null(draw())
  expect_identical(.GlobalEnv$.Random.seed, after)
})
