# Under complete or blocked randomization, count assignments, including
# every way to obtain the same sum. A Monte Carlo correction would change
# these probabilities. There are no simulated draws here.
test_that("either tied treatment choice at an extreme contributes to the p-value", {
  y <- c(1, 2, 2, 3)
  block <- rep(1, 4)
  assignments <- combn(4, 2, function(i) { as.integer(1:4 %in% i) })
  sums <- drop(crossprod(assignments, y))
  expect_equal(sort(sums), c(3, 3, 4, 4, 5, 5))

  # Exercise both ways of choosing a 2. At either endpoint the
  # opposite inclusive tail contains every possible assignment.
  for (i in which(sums %in% c(3, 5))) {
    z <- assignments[, i]
    upper <- fastperm_spa_linear(y, z, block, "greater")
    lower <- fastperm_spa_linear(y, z, block, "less")
    expect_equal(upper$p.value, mean(sums >= sums[i]), tolerance = 1e-12)
    expect_equal(lower$p.value, mean(sums <= sums[i]), tolerance = 1e-12)
  }
})

test_that("even the closest thresholds outside the attainable sums are impossible", {
  cg <- fastperm_linear_cgf(c(1, 2, 2, 3), c(0, 1, 0, 1), rep(1, 4))
  # R stores adjacent numbers twice as far apart above 4 as below 4.
  # A tolerance for matching a threshold to an endpoint could turn
  # a zero probability into 1/3 here.
  above <- 5 + 2^-50
  below <- 3 - 2^-51
  expect_identical(saddlepoint_tail(cg, above), 0)
  expect_identical(saddlepoint_tail(cg, below, lower.tail = TRUE), 0)
  expect_identical(saddlepoint_tail(cg, above, lower.tail = TRUE), 1)
  expect_identical(saddlepoint_tail(cg, below), 1)
  expect_identical(saddlepoint_tail(cg, above, log.p = TRUE), -Inf)
  expect_identical(saddlepoint_tail(cg, below, lower.tail = TRUE, log.p = TRUE), -Inf)
  expect_identical(saddlepoint_tail(cg, above, lower.tail = TRUE, log.p = TRUE), 0)
  expect_identical(saddlepoint_tail(cg, below, log.p = TRUE), 0)
})

test_that("a large fixed contribution cannot turn an interior sum into an extreme", {
  # The three possible sums differ by one even after adding 2^40.
  # At the middle sum the current approximation gives 1/2 per tail.
  # This checks continuity with the existing interior calculation.
  # The exact inclusive probability there is 2/3, a separate goal.
  z <- c(0, 1, 0, 1)
  block <- c(1, 1, 1, 2)
  for (offset in c(0, 2^40)) {
    y <- c(-1, 0, 1, offset)
    upper <- fastperm_spa_linear(y, z, block, "greater")
    lower <- fastperm_spa_linear(y, z, block, "less")
    expect_equal(upper$p.value, 1/2)
    expect_equal(lower$p.value, 1/2)
    expect_equal(saddlepoint_tail(upper$cgf, offset), 1/2)
    expect_equal(saddlepoint_tail(lower$cgf, offset, lower.tail = TRUE), 1/2)
  }
})

test_that("each extreme uses its own multiplicity in each stratum", {
  # Treat three of seven, two of three and one of two. At the maximum
  # in the first stratum we must treat the 4 and two of the four 1s.
  # At its minimum we must treat -3, -2 and just one of the four 1s.
  # The tied pair contributes -2 either way. We also always treat
  # the units with scores 10 and -7 and never treat the 50.
  a <- c(-3, -2, 1, 1, 1, 1, 4)
  b <- c(-1, -1, 3)
  pair <- c(-2, -2)
  y <- c(a, b, pair, 10, -7, 50)
  group <- rep(1:5, c(7, 3, 2, 2, 1))
  low <- as.integer(seq_along(y) %in% c(1, 2, 3, 8, 9, 11, 13, 14))
  high <- as.integer(seq_along(y) %in% c(5, 6, 7, 9, 10, 12, 13, 14))

  # Enumerate independently of fastRI's grouping and endpoint code.
  choices <- expand.grid(a = combn(a, 3, sum), b = combn(b, 2, sum),
                         pair = pair)
  sums <- with(choices, a + b + pair + 10 - 7)
  expect_equal(length(sums), 35 * 3 * 2)
  expect_equal(range(sums), c(-5, 9))
  expect_equal(sum(sums == -5), 4 * 1 * 2)
  expect_equal(sum(sums == 9), 6 * 2 * 2)
  p_min <- mean(sums == -5)
  p_max <- mean(sums == 9)

  # Interleave the strata. R can print adjacent large numeric IDs
  # identically. Treating them as one stratum would change both tails.
  rows <- order(sequence(c(7, 3, 2, 2, 1)))
  block <- 1e15 + group[rows]
  lower <- fastperm_spa_linear(y[rows], low[rows], block, "less")
  upper <- fastperm_spa_linear(y[rows], high[rows], block, "greater")
  expect_equal(lower$statistic, -5)
  expect_equal(upper$statistic, 9)
  expect_equal(lower$p.value, p_min, tolerance = 1e-12)
  expect_equal(upper$p.value, p_max, tolerance = 1e-12)

  # Both observed assignments describe the same randomization design.
  # Ask about both endpoints using just one of them.
  cg <- lower$cgf
  expect_equal(saddlepoint_tail(cg, -5, lower.tail = TRUE), p_min, tolerance = 1e-12)
  expect_equal(saddlepoint_tail(cg, 9), p_max, tolerance = 1e-12)
  expect_equal(saddlepoint_tail(cg, -5, lower.tail = TRUE, log.p = TRUE),
               log(p_min), tolerance = 1e-12)
  expect_equal(saddlepoint_tail(cg, 9, log.p = TRUE), log(p_max), tolerance = 1e-12)
  expect_equal(saddlepoint_tail(cg, -5), 1)
  expect_equal(saddlepoint_tail(cg, 9, lower.tail = TRUE), 1)
  expect_equal(saddlepoint_tail(cg, -6, lower.tail = TRUE, log.p = TRUE), -Inf)
  expect_equal(saddlepoint_tail(cg, 10, log.p = TRUE), -Inf)
})

test_that("distinct scores remain distinct even when close together", {
  # Treating the top three ranks gives the unique maximum among
  # choose(6, 3) = 20 assignments. Mistaking the two ranks adjacent
  # to the cutoff for a tie would double the p-value at 0.05.
  y <- c(-2, -1, 1, 1 + 2^-40, 2, 3)
  z <- c(0, 0, 0, 1, 1, 1)
  sums <- combn(y, 3, sum)
  expect_equal(sum(sums == max(sums)), 1)
  upper <- fastperm_spa_linear(y, z, rep(1, 6), "greater")
  lower <- fastperm_spa_linear(-y, z, rep(1, 6), "less")
  expect_equal(upper$p.value, 1/20, tolerance = 1e-12)
  expect_equal(lower$p.value, 1/20, tolerance = 1e-12)
})

test_that("decimal scores give the same extreme event in either stratum order", {
  # Treating the larger score in each pair attains the maximum in
  # just one of eight assignments. R can round the sum of all treated
  # scores differently from the sum of the three stratum contributions.
  y <- c(0.1, 0.2, 0.3, 0, 0, 0)
  z <- rep(1:0, each = 3)
  for (block in list(rep(1:3, 2), rep(3:1, 2))) {
    upper <- fastperm_spa_linear(y, z, block, "greater")
    lower <- fastperm_spa_linear(-y, z, block, "less")
    expect_equal(upper$p.value, 1/8, tolerance = 1e-12)
    expect_equal(lower$p.value, 1/8, tolerance = 1e-12)
    for (t in c(upper$statistic, upper$cgf$supmax)) {
      expect_equal(saddlepoint_tail(upper$cgf, t), 1/8, tolerance = 1e-12)
    }
    for (t in c(lower$statistic, lower$cgf$supmin)) {
      expect_equal(saddlepoint_tail(lower$cgf, t, lower.tail = TRUE),
                   1/8, tolerance = 1e-12)
    }
  }
})

test_that("a constant treated sum belongs to both inclusive tails", {
  # In the first stratum all three choices give 2. The remaining
  # strata have fixed assignments, so the total is always 2 + 5.
  cg <- fastperm_linear_cgf(c(2, 2, 2, 5, -1), c(1, 0, 0, 1, 0),
                            c(1, 1, 1, 2, 3))
  for (lower in c(FALSE, TRUE)) {
    expect_equal(saddlepoint_tail(cg, 7, lower.tail = lower), 1)
    expect_equal(saddlepoint_tail(cg, 7, lower.tail = lower, log.p = TRUE), 0)
  }
})

test_that("large counts can yield ordinary probabilities or very small log probabilities", {
  # Among 1,100 units with just one score of 1, treating half the
  # units includes that score with probability 1/2. Both the number
  # of assignments and the number attaining the maximum exceed the
  # largest finite double. Their ratio is still well defined.
  n <- 1100L
  z <- as.integer(seq_len(n) <= n/2)
  cg <- fastperm_linear_cgf(as.numeric(seq_len(n) == 1), z, rep(1, n))
  expect_equal(saddlepoint_tail(cg, 1), 1/2, tolerance = 1e-11)
  expect_equal(saddlepoint_tail(cg, 0, lower.tail = TRUE), 1/2, tolerance = 1e-11)

  # Now the top half is unique. Taking the log after computing its
  # probability in ordinary arithmetic would give -Inf.
  cg <- fastperm_linear_cgf(z, z, rep(1, n))
  expect_equal(saddlepoint_tail(cg, n/2, log.p = TRUE),
               -lchoose(n, n/2), tolerance = 1e-11)

  # With 1,100 independent pairs, only one assignment attains each
  # extreme. The probability 2^-1100 rounds to zero in R, but we can
  # still recover its logarithm by adding the log probabilities.
  cg <- fastperm_linear_cgf(rep(0:1, n), rep(1:0, n), rep(seq_len(n), each = 2))
  expect_equal(saddlepoint_tail(cg, n, log.p = TRUE), -n * log(2), tolerance = 1e-11)
  expect_equal(saddlepoint_tail(cg, 0, lower.tail = TRUE, log.p = TRUE),
               -n * log(2), tolerance = 1e-11)
})
