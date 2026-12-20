# We computed these reference values at 75 decimal digits of precision
# from the finite distributions in dev/central-tail/reference.py.
# We check agreement with the approximation. The exact permutation
# p-value can differ even when we evaluate the formula accurately.
test_that("both central tails agree with the high precision approximation", {
  pair <- fastperm_linear_cgf(c(-1, 1), 0:1, c(1, 1))
  skew <- fastperm_linear_cgf(c(-1, -1, -1, 3), c(1, 0, 0, 0), rep(1, 4))
  mixed <- fastperm_linear_cgf(c(-1, 1, -1, -1, -1, 3),
                               c(1, 0, 1, 0, 0, 0), c(1, 1, rep(2, 4)))
  references <- list(pair = pair, skew = skew, mixed = mixed)
  exact_lr <- list(pair = c(0.5000005984134206, 0.4999994015865794),
                   skew = c(0.4232238166494992, 0.42322322802983714),
                   mixed = c(0.4501325422072086, 0.4501318876925298))
  for (label in names(references)) {
    for (i in 1:2) {
      t <- c(-2e-6, 2e-6)[i]
      p <- exact_lr[[label]][i]
      cg <- references[[label]]
      expect_lt(abs(saddlepoint_tail(cg, t) - p), 1e-8)
      expect_lt(abs(saddlepoint_tail(cg, t, TRUE) - (1 - p)), 1e-8)
      expect_lt(abs(saddlepoint_tail(cg, t, log.p = TRUE) - log(p)), 3e-8)
      expect_lt(abs(saddlepoint_tail(cg, t, TRUE, TRUE) - log1p(-p)), 3e-8)
    }
  }
})

test_that("a non-extreme observed sum has a finite p-value near the mean", {
  # One treated person among three. The exact discrete probability
  # is 2/3. The approximation is close to one half here.
  s <- c(-1, 2e-6, 1 - 2e-6)
  r <- fastperm_spa_linear(s, c(0, 1, 0), rep(1, 3), "greater")
  expect_equal(r$statistic, s[2])
  expect_equal(r$p.value, 2/3)
  approx <- saddlepoint_tail(r$cgf, s[2])
  expect_lt(abs(approx - 0.49999945032162446), 1e-8)
})

test_that("a two-sided observation near the mean uses both central tails", {
  # Treat two of four to exercise the approximation. The six
  # treated sums form three opposite pairs, including two zeros.
  # The two-sided approximation near zero must be twice the
  # upper tail at the small positive sum, despite rounding.
  d <- 2e-6
  s <- c(-1, -1 + d, 1 - d, 1)
  b <- rep(1, 4)
  z <- c(0, 1, 0, 1)
  upper <- fastperm_spa_linear(s, z, b, "greater")$p.value
  # The exact tails 2/6 and 4/6 also differ by a factor of two.
  # We evaluated the approximation for all six sums at 75 digits
  # with reference() in dev/central-tail/reference.py.
  expect_lt(abs(upper - 0.4999993090110101), 1e-8)
  for (labels in list(z, 1 - z)) {
    fit <- fastperm_spa_linear(s, labels, b, "two.sided")
    expect_lt(abs(fit$p.value - 2 * upper), 1e-8)
  }
})

test_that("invalid approximations stop before a log, complement or two-sided sum", {
  # For one treated person among 100, a single score of 1 gives a
  # Bernoulli law with p=0.01. At these two thresholds the upper LR
  # approximation is negative. The second is outside the central interval.
  s <- c(rep(0, 99), 1)
  cg <- fastperm_linear_cgf(s, c(1, rep(0, 99)), rep(1, 100))
  for (t in c(0.0099999, 0.009)) {
    for (lower in c(TRUE, FALSE)) {
      expect_error(saddlepoint_tail(cg, t, lower), "Saddlepoint approximation")
    }
  }
  # Objects saved without scaled coordinates retain their old formula,
  # but an invalid probability must also fail on this path.
  cg$scaled <- NULL
  expect_error(saddlepoint_tail(cg, 0.009, TRUE), "Saddlepoint approximation")
  expect_equal(saddlepoint_tail(cg, 1), 0.01)
  expect_true(is.finite(saddlepoint_tail(cg, 0.2, log.p = TRUE)))

  # All 200 assignments are at least as far from the mean as
  # the observed zero. The exact test can bypass the invalid
  # approximation at the reflected threshold.
  z <- c(1, rep(0, 199))
  s <- c(rep(0, 199), 1)
  expect_equal(fastperm_spa_linear(s, z, rep(1, 200), "less")$p.value, 199/200)
  expect_equal(fastperm_spa_linear(s, z, rep(1, 200))$p.value, 1)

  # The same Bernoulli law arises with two of 400 treated. Only
  # the reflected threshold requires an approximation here.
  s <- c(rep(0, 399), 1)
  z <- c(1, 1, rep(0, 398))
  expect_error(fastperm_spa_linear(s, z, rep(1, 400)), "Saddlepoint approximation")
})
