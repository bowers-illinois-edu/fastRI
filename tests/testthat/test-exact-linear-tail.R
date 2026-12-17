# Compare the private calculation with inclusive tails from all assignments.
# Use only small enumerations. Each column is one assignment of unit labels.
# We never collapse repeated sums or add a Monte Carlo correction.
expect_enumerated_tails <- function(y, assignments, strata = NULL) {
  sums <- drop(crossprod(assignments, y))
  for (j in seq_len(ncol(assignments))) {
    z <- assignments[, j]
    upper <- .exact_linear_tail(y, z, strata)
    lower <- .exact_linear_tail(y, z, strata, lower.tail = TRUE)
    where <- paste("assignment", j, "with sum", sums[j])
    expect_equal(upper, mean(sums >= sums[j]), tolerance = 1e-12, info = where)
    expect_equal(lower, mean(sums <= sums[j]), tolerance = 1e-12, info = where)
  }
}

test_that("two different treated pairs can give the same interior sum", {
  z <- combn(4, 2, function(i) { as.integer(1:4 %in% i) })
  sums <- drop(crossprod(z, 1:4))
  expect_equal(sort(sums), c(3, 4, 5, 5, 6, 7))
  # At 5, both 1 + 4 and 2 + 3 belong in each tail.
  expect_equal(mean(sums >= 5), 4/6)
  expect_equal(mean(sums <= 5), 4/6)
  expect_enumerated_tails(1:4, z)
})

test_that("complete randomization counts tied units and uneven score gaps", {
  # The two units scoring 1 are distinct choices. The six ways to treat
  # one of each score give upper and lower probabilities 7/10 and 9/10.
  z <- combn(5, 2, function(i) { as.integer(1:5 %in% i) })
  binary <- c(0, 0, 0, 1, 1)
  expect_equal(sort(drop(crossprod(z, binary))), rep(0:2, c(3, 6, 1)))
  expect_enumerated_tails(binary, z)

  # An interior sum of zero is possible. Replacing scores by ranks
  # would change the order of some sums. Also treat a majority of units.
  y <- c(-7, -2, 0, 2, 2)
  expect_enumerated_tails(y, z)
  expect_enumerated_tails(y, 1 - z, rep(1, 5))
})

test_that("discarding impossible completions preserves the original denominator", {
  # This is the pair and larger stratum in docs/assignment-lattice.md.
  # At 5 we cannot reach the upper tail from either way of making 3.
  # Both of those choices still contribute to the denominator.
  y <- c(1, 2, 2, 3, 0, 1)
  block <- c(1, 1, 1, 1, 2, 2)
  first <- combn(4, 2, function(i) { as.integer(1:4 %in% i) })
  z <- rbind(first[, rep(1:6, each = 2)], rep(0:1, 6), rep(1:0, 6))
  sums <- drop(crossprod(z, y))
  expect_equal(sort(sums), rep(3:6, c(2, 4, 4, 2)))
  expect_equal(mean(sums >= 5), 6/12)
  expect_equal(mean(sums <= 5), 10/12)
  expect_enumerated_tails(y, z, block)
})

test_that("each stratum keeps its treated count under every labeling", {
  # Independently choose one of a pair, one of four, and two of three.
  # We always treat unit 10 and never treat unit 11. List the choices
  # by position so the reference never groups the supplied labels.
  choices <- expand.grid(pair = c(1, 4), single = c(2, 5, 7, 9),
                         omitted = c(3, 6, 8))
  z <- vapply(seq_len(nrow(choices)), function(i) {
    treated <- c(choices$pair[i], choices$single[i],
                 setdiff(c(3, 6, 8), choices$omitted[i]), 10)
    as.integer(1:11 %in% treated)
  }, integer(11))
  expect_equal(ncol(z), 2 * 4 * 3)
  expect_equal(ncol(unique(z, MARGIN = 2)), 24)
  y <- c(-2, 0, -3, 4, 1, 2, 1, 8, 5, 2^40, -100)
  group <- c(1, 2, 3, 1, 2, 3, 2, 3, 2, 4, 5)
  # Adjacent numeric labels can print alike. The unused factor level
  # and reversed level order must also leave both probabilities alone.
  for (ids in list(1e15 + group, factor(group, levels = 6:1))) {
    expect_enumerated_tails(y, z, ids)
  }
})

test_that("every assignment belongs to both tails of a constant sum", {
  for (z in list(rep(0, 4), rep(1, 4), c(0, 1, 1, 0))) {
    for (lower in c(TRUE, FALSE)) {
      expect_equal(.exact_linear_tail(c(-3, -3, 4, 4), z, c(1, 1, 2, 2),
                                      lower.tail = lower), 1)
    }
  }
})

test_that("ties in ten pairs can change a decision at 0.05", {
  # Independently treat one unit in each pair scored 1 and 0.
  # Eight ones give 45 ties. Nine or ten give 10 + 1 more assignments.
  y <- rep(c(1, 0), 10)
  block <- rep(1:10, each = 2)
  z <- c(rep(c(1, 0), 8), rep(c(0, 1), 2))
  sums <- rowSums(expand.grid(rep(list(0:1), 10)))
  expect_equal(sum(sums == 8), 45)
  expect_equal(sum(sums > 8), 11)
  expect_equal(mean(sums >= 8), 56/1024)
  expect_equal(.exact_linear_tail(y, z, block), 56/1024, tolerance = 1e-12)
  expect_equal(.exact_linear_tail(y, 1 - z, block, lower.tail = TRUE),
               56/1024, tolerance = 1e-12)
})

test_that("a small tail can fit even when the full distribution cannot", {
  # Each of 16 pairs adds either zero or a different power of two.
  # All 65,536 sums differ. To reach the maximum minus two we can
  # omit nothing, just 1, or just 2. Only three losses need storage.
  y <- as.vector(rbind(2^(0:15), 0))
  block <- rep(1:16, each = 2)
  z <- rep(c(1, 0), 16)
  z[3:4] <- c(0, 1)
  expect_equal(sum(z * y), 2^16 - 3)
  expect_equal(.exact_linear_tail(y, z, block, max_states = 8) * 2^16,
               3, tolerance = 1e-12)
  expect_equal(.exact_linear_tail(y, 1 - z, block, lower.tail = TRUE,
                                 max_states = 8) * 2^16, 3, tolerance = 1e-12)
})

test_that("partial counts cannot be reported as an exact probability", {
  # After the first pair, both sums 0 and 1 still need more choices
  # to determine whether we will reach four. One entry cannot hold both.
  y <- rep(c(1, 0), 8)
  z <- c(rep(c(1, 0), 4), rep(c(0, 1), 4))
  block <- rep(1:8, each = 2)
  expect_error(.exact_linear_tail(y, z, block, max_states = 1),
               "exceed.*max_states|max_states.*exceed")
  expect_equal(.exact_linear_tail(y, z, block, max_states = 32),
               sum(choose(8, 4:8)) / 2^8, tolerance = 1e-12)
})

test_that("two partial sums of three can require different numbers of units", {
  # Treat three of six. At the observed sum 3 + 0 - 2 = 1, process
  # scores from highest to lowest. Count all certain completions now
  # and discard all impossible ones before retaining any partial sum.
  # After 3, 2, 1 the only undecided choices are {3}, {2, 1}, {3, 1}.
  # The first needs two more units. Only {0, -2} works. The second
  # needs one more unit. Either 0 or -2 works. Merging by sum alone
  # loses this distinction. No other step needs more than three entries.
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  sums <- combn(y, 3, sum)
  expect_equal(sum(y * z), 1)
  expect_equal(.exact_linear_tail(y, z, max_states = 3),
               mean(sums >= 1), tolerance = 1e-12)
  expect_error(.exact_linear_tail(y, z, max_states = 2),
               "exceed.*max_states|max_states.*exceed")
})

test_that("distinct sums remain distinct even if their differences would round", {
  # Each score is safe as a treated sum. But the two middle scores
  # differ from the maximum by 2^53 + 1 and 2^53, which R stores alike.
  # Grouping the middle scores as a tie would give 3/4 instead of 2/4.
  y <- c(-2^52 - 2, -2^52 - 1, -2^52, 2^52)
  z <- c(0, 0, 1, 0)
  expect_equal(sum(y >= y[3]), 2)
  expect_equal(.exact_linear_tail(y, z), 2/4, tolerance = 1e-12)
  expect_equal(.exact_linear_tail(-y, z, lower.tail = TRUE), 2/4, tolerance = 1e-12)
})

test_that("large assignment counts give finite interior probabilities", {
  # Treat half of 1,100 units, two of whom have score 1. The chance
  # both ones are in control is (550/1100) * (549/1099). By symmetry,
  # this is also the chance both are treated. We observed just one.
  # The denominator choose(1100, 550) is too large for an R double.
  y <- c(1, 1, rep(0, 1098))
  z <- c(1, 0, rep(1:0, 549))
  p <- 1 - (550/1100) * (549/1099)
  expect_equal(.exact_linear_tail(y, z), p, tolerance = 1e-11)
  expect_equal(.exact_linear_tail(y, z, lower.tail = TRUE), p, tolerance = 1e-11)

  # Across 1,100 independent pairs there are 2^1100 assignments.
  # At 550 ones each inclusive tail contains half the probability
  # outside the ties and all the probability of the ties.
  y <- rep(1:0, 1100)
  z <- c(rep(1:0, 550), rep(0:1, 550))
  block <- rep(seq_len(1100), each = 2)
  p <- (1 + dbinom(550, 1100, 1/2)) / 2
  expect_equal(.exact_linear_tail(y, z, block), p, tolerance = 1e-11)
  expect_equal(.exact_linear_tail(y, z, block, lower.tail = TRUE), p, tolerance = 1e-11)
})

test_that("the whole number method refuses to round away a difference", {
  z <- c(1, 0, 0, 1)
  expect_error(.exact_linear_tail(c(1, 2, 2.5, 3), z), "whole")
  # Follow the exact_rank_sums() rule for total absolute scores.
  expect_error(.exact_linear_tail(c(2^52, 2^52, 1, 2), z), "2\\^53")
})
