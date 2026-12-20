# Each column is a legal assignment. Count columns, including all ties.
# These small integer sums let us compare distances from the exact mean
# by multiplying through by the number of assignments.
check_choice_p_values <- function(score, Z, strata) {
  totals <- drop(crossprod(Z, score))
  distances <- abs(length(totals) * totals - sum(totals))
  for (side in c("greater", "less", "two.sided")) {
    expected <- vapply(seq_along(totals), function(i) {
      switch(side,
             greater = mean(totals >= totals[i]),
             less = mean(totals <= totals[i]),
             two.sided = mean(distances >= distances[i]))
    }, numeric(1))
    observed <- vapply(seq_len(ncol(Z)), function(i) {
      fastperm_spa_linear(score, Z[, i], strata, side)$p.value
    }, numeric(1))
    expect_equal(observed, expected, tolerance = 1e-12, info = side)
  }
}

test_that("the exact test rejects for just two of the 53 possible assignments", {
  # The 49 people with score -1 have the same chance of treatment as
  # each of the other four. For the person scoring -1e-6 the saddlepoint
  # gives 0.03059, but four scores reach the observed value.
  s <- c(rep(-1, 49), 49, -1e-6, 0, 1e-6)
  b <- rep(1, 53)
  set.seed(729)
  before <- .Random.seed
  p <- vapply(seq_along(s), function(i) {
    fastperm_spa_linear(s, seq_along(s) == i, b, "greater")$p.value
  }, numeric(1))
  expect_identical(.Random.seed, before)
  expect_equal(p, c(rep(53, 49), 1, 4, 3, 2) / 53, tolerance = 1e-12)
  expect_identical(which(p <= 0.05), c(50L, 53L))

  # Reversing treatment reverses the direction of the test. Only
  # the person scoring zero is closer to the mean than the observation.
  z <- s == -1e-6
  expect_equal(fastperm_spa_linear(s, !z, b, "less")$p.value, 4/53)
  for (labels in list(z, !z)) {
    expect_equal(fastperm_spa_linear(s, labels, b)$p.value, 52/53)
  }
})

test_that("one treated person or one control gives exact tails for every observation", {
  for (s in list(c(-4, -1, -1, 2, 7), c(-3, 0, 1, 2), rep(7, 3), 1:2)) {
    # We sum the treated rows directly even when there is one control.
    Z <- diag(length(s))
    b <- rep(1, length(s))
    check_choice_p_values(s, Z, b)
    check_choice_p_values(s, 1 - Z, b)
  }
})

test_that("only people in the randomized stratum are eligible", {
  # Interleave the four eligible people with two always treated and
  # two never treated. Keep distinct block IDs even if R prints them alike.
  score <- c(30, -5, 12, -2, 11, -2, 9, 8)
  id <- c(1, 2, 3, 2, 1, 2, 3, 2)
  for (choices in list(diag(4), 1 - diag(4))) {
    Z <- matrix(0, nrow = 8, ncol = 4)
    Z[id == 1, ] <- 1
    Z[id == 2, ] <- choices
    check_choice_p_values(score, Z, 1e15 + id)
    rows <- 8:1
    check_choice_p_values(score[rows], Z[rows, ], factor(id[rows], levels = 1:4))

    # The fixed scores belong in the statistic and its moments.
    totals <- drop(crossprod(Z, score))
    fit <- fastperm_spa_linear(score, Z[, 2], id, "less")
    expect_equal(fit$statistic, totals[2])
    expect_equal(fit$mean, mean(totals))
    expect_equal(fit$sd, sqrt(mean((totals - mean(totals))^2)))
    expect_identical(fit$alternative, "less")
    expect_s3_class(fit$cgf, "fastperm_cgf")
    expect_equal(fit$cgf$cgf(0.1), log(mean(exp(0.1 * totals))))
  }
})

test_that("the two-sided test separates ties from scores just inside the tail", {
  # Observing -1 puts both people scoring 1 on the opposite boundary.
  # Moving zero just above zero raises the exact mean. Both 1s
  # are closer to it, but R rounds the opposite boundary back to 1.
  s <- c(1, -3, -1, 0, 3, -1, 1)
  b <- rep(1, 7)
  z <- seq_along(s) == 3
  gaps <- 2^-60
  if (2^-1074 > 0) { gaps <- c(gaps, 2^-1074) }
  for (labels in list(z, !z)) {
    expect_equal(fastperm_spa_linear(s, labels, b)$p.value, 6/7)
    for (gap in gaps) {
      shifted <- s
      shifted[4] <- gap
      expect_equal(fastperm_spa_linear(shifted, labels, b)$p.value, 4/7)
    }
  }
})

test_that("one control can distinguish assignments with identical rounded sums", {
  # With scores 0:3, omitting 1 gives the second highest treated sum.
  # Adding the same constant to every score changes no ordering or
  # distance. The two middle choices tie in distance from the mean.
  s <- 2^52 + 0:3
  z <- (0:3 != 1)
  b <- rep(1, 4)
  expect_equal(fastperm_spa_linear(s, z, b, "greater")$p.value, 2/4)
  expect_equal(fastperm_spa_linear(s, z, b, "less")$p.value, 3/4)
  expect_equal(fastperm_spa_linear(s, z, b)$p.value, 1)

  # Both endpoints are 1.5 from the score mean. Rounding the
  # mean to 2^52 + 2 would exclude the opposite endpoint.
  expect_equal(fastperm_spa_linear(s, 0:3 != 0, b)$p.value, 2/4)
})

test_that("one choice in each of two strata still needs the distribution of the sum", {
  # One treated person in each triple. We observe the joint mean.
  # The one-sided approximation gives 1/2. Counting ties in only
  # one triple would give 2/3. We keep the existing approximation.
  s <- c(-1, 0, 1, -2, 0, 2)
  z <- s == 0
  b <- rep(1:2, each = 3)
  for (labels in list(z, !z)) {
    for (side in c("greater", "less")) {
      expect_equal(fastperm_spa_linear(s, labels, b, side)$p.value, 1/2)
    }
  }
})

test_that("a second randomized stratum can contribute zero variance", {
  # Either person in the pair can receive treatment. Although
  # their scores coincide, the design has two randomized strata.
  # The exact upper tail at zero is 4/6. The existing approximation
  # for this design is 1/2 in each direction.
  s <- c(-1, 0, 1, 0, 0)
  b <- c(1, 1, 1, 2, 2)
  z <- c(0, 1, 0, 1, 0)
  for (side in c("greater", "less")) {
    expect_equal(fastperm_spa_linear(s, z, b, side)$p.value, 1/2)
  }
})
