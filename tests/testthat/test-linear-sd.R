# The null distribution weights each feasible assignment equally. We use
# small unshifted scores to enumerate the sums. This avoids repeating
# the rounding error in the quantity we want to check.
test_that("changing the origin preserves the spread for one treated unit or one control", {
  x <- 0:3
  b <- rep(1, 4)
  for (z in list(1:4 == 1, 1:4 != 1)) {
    totals <- if (sum(z) == 1) { x } else { sum(x) - x }
    variance <- mean((totals - mean(totals))^2)
    for (offset in c(0, 2^52)) {
      # All four scores still differ by one. R can no longer store
      # their mean exactly after the shift. Both endpoints still tie.
      s <- x + offset
      fit <- fastperm_spa_linear(s, z, b)
      cg <- fastperm_linear_cgf(s, z, b)
      expect_equal(fit$p.value, 2/4)
      expect_equal(fit$sd, sqrt(variance), tolerance = 1e-13)
      expect_equal(cg$variance, variance, tolerance = 1e-13)
      expect_equal(cg$d2(0), variance, tolerance = 1e-13)
    }
  }
})

test_that("the treated sum has the enumerated spread across unequal strata", {
  # Treat two of four, one of three, both people in the last pair
  # and nobody in the singleton. The fixed contributions cannot
  # affect the variance, even when much larger than any random sum.
  x <- c(0:3, 0, 1, 4, 6, 7, 9)
  b <- rep(1:4, c(4, 3, 2, 1))
  z <- c(0, 0, 1, 1, 0, 0, 1, 1, 1, 0)
  sums <- as.vector(outer(utils::combn(0:3, 2, sum), c(0, 1, 4), "+")) + 13
  variance <- mean((sums - mean(sums))^2)
  shifted <- x + c(2^52, -2^52, 1e180, -1e180)[b]
  for (s in list(x, shifted)) {
    fit <- fastperm_spa_linear(s, z, b, "greater")
    expect_equal(fit$p.value, mean(sums >= max(sums)), tolerance = 1e-13)
    expect_equal(fit$sd, sqrt(variance), tolerance = 1e-13)
    expect_equal(fit$cgf$variance, variance, tolerance = 1e-13)
  }
})

test_that("the variance stays finite when only the intermediate sum of squares overflows", {
  # The possible sums are -a, 0 and a for either treatment count.
  # For 1e154 the sum of squares overflows. For 1.5e154 even
  # a single square overflows. In both cases 2/3 * a^2 fits.
  for (a in c(1e154, 1.5e154)) {
    for (z in list(c(0, 0, 1), c(1, 1, 0))) {
      fit <- fastperm_spa_linear(c(-a, 0, a), z, rep(1, 3))
      expect_equal(fit$p.value, 2/3)
      expect_equal(fit$sd / a, sqrt(2/3), tolerance = 1e-13)
      expect_equal(fit$cgf$variance / a / a, 2/3, tolerance = 1e-13)
      expect_equal(fit$cgf$d2(0) / a / a, 2/3, tolerance = 1e-13)
    }
  }
})

test_that("a representable standard deviation survives a change of score units", {
  # Here the variance itself is too small or too large for R. Check
  # the SD in the original units and the normal tail used in the vignette.
  for (a in c(1e-200, 1e200)) {
    fit <- fastperm_spa_linear(c(-a, 0, a), c(0, 0, 1), rep(1, 3), "greater")
    expect_equal(fit$p.value, 1/3)
    expect_equal(fit$sd / a, sqrt(2/3), tolerance = 1e-13)
    normal <- stats::pnorm(fit$statistic, fit$mean, fit$sd, lower.tail = FALSE)
    expect_equal(normal, stats::pnorm(sqrt(3/2), lower.tail = FALSE))
  }
})

test_that("pair-specific offsets preserve the null mean, SD and interior tails", {
  # We treat the higher score in three pairs and the lower in one.
  # The four offsets sum to zero. Every assignment includes each
  # offset once, so all 16 sums stay the same. In the second example
  # rounding the individual pair means first changes their total.
  z <- c(rep(0:1, 3), 1, 0)
  b <- rep(1:4, each = 2)
  offsets <- rep(c(2^52, -2^52), each = 2, times = 2)
  for (x in list(c(0, 1, -1, 0, 0, 1, -1, 0), rep(0:1, 4))) {
    sums <- rowSums(expand.grid(split(x, b)))
    observed <- sum(x[z == 1])
    # test-pvalue-units.R checks the unshifted approximation against
    # the analytic saddlepoint. Here we require the same approximation.
    reference <- fastperm_spa_linear(x, z, b, "greater")
    fit <- fastperm_spa_linear(x + offsets, z, b, "greater")
    expect_equal(fit$statistic, observed)
    expect_equal(fit$mean, mean(sums))
    expect_equal(fit$cgf$d1(0), mean(sums))
    expect_equal(fit$sd, sqrt(mean((sums - mean(sums))^2)), tolerance = 1e-13)
    expect_equal(fit$p.value, reference$p.value, tolerance = 1e-7)
    expect_equal(saddlepoint_tail(fit$cgf, observed), reference$p.value,
                 tolerance = 1e-7)
    two <- fastperm_spa_linear(x + offsets, z, b, "two.sided")
    expect_equal(two$p.value, 2 * reference$p.value, tolerance = 1e-7)
  }
})

test_that("three treated per block do not round the offset before cancellation", {
  # The two blocks have the same mean score of 2. Their combined mean
  # is 12. R rounds 3 * (a + 1) to 3 * a + 4 before subtracting 3 * a.
  a <- 3 * 2^50
  b <- rep(1:2, 4)
  x <- c(1, 0, 2, 1, 2, 3, 3, 4)
  z <- c(1, 1, 0, 0, 1, 1, 1, 1)
  for (side in c("greater", "less", "two.sided")) {
    ref <- fastperm_spa_linear(x, z, b, side)
    fit <- fastperm_spa_linear(x + c(a, -a)[b], z, b, side)
    expect_equal(fit$mean, 12)
    expect_equal(fit$sd, sqrt(3))
    expect_equal(fit$p.value, ref$p.value, tolerance = 1e-7)
  }

  # A single fixed unit can also cancel the offset in a random block.
  b <- c(rep(1, 6), 2)
  x <- c(1, 1, 2, 4, 8, 8, 0)
  z <- c(0, 0, 1, 1, 1, 0, 1)
  ref <- fastperm_spa_linear(x, z, b, "greater")
  fit <- fastperm_spa_linear(x + c(2^52, -3 * 2^52)[b], z, b, "greater")
  expect_equal(fit$statistic, 14)
  expect_equal(fit$mean, 12)
  expect_equal(fit$p.value, ref$p.value, tolerance = 1e-7)
})

test_that("centering preserves finite moments at the limits of R's range", {
  # The negative score lies 4a/3 below the mean. This difference
  # overflows even though the mean and SD both fit.
  a <- 1.5e308
  fit <- fastperm_spa_linear(c(-a, a, a), c(1, 0, 0), rep(1, 3))
  expect_equal(fit$mean / a, 1/3, tolerance = 1e-13)
  expect_equal(fit$sd / a, sqrt(8/9), tolerance = 1e-13)
  expect_equal(fit$p.value, 1/3)

  # Half a unit rounds to zero. The number of high scores among
  # 16 independently treated pairs still has mean 8 and SD 2.
  u <- 2^-1074
  if (u > 0) {
    z <- rep(0:1, 16)
    fit <- fastperm_spa_linear(u * z, z, rep(1:16, each = 2), "greater")
    expect_equal(fit$mean / u, 8)
    expect_equal(fit$sd / u, 2)
    expect_equal(fit$p.value, 1/2^16, tolerance = 1e-12)
  }
})

test_that("the low part of a common offset belongs in the mean", {
  # We treat three of six. The mean is three times the score mean.
  # R can store both 3*a + 18 and the observation 3*a + 22.
  x <- c(1, 1, 2, 4, 8, 20)
  z <- c(1, 1, 0, 0, 0, 1)
  a <- 2^52
  ref <- fastperm_spa_linear(x, z, rep(1, 6), "greater")
  fit <- fastperm_spa_linear(x + a, z, rep(1, 6), "greater")
  expect_equal(fit$mean - 3 * a, 18)
  expect_equal(fit$p.value, ref$p.value, tolerance = 1e-7)
})

test_that("fixed strata cannot move the null distribution when their sum is zero", {
  x <- rep(c(-1, 0), 4)
  z <- c(rep(0:1, 3), 1, 0)
  b <- rep(1:4, each = 2)
  for (side in c("greater", "less", "two.sided")) {
    ref <- fastperm_spa_linear(x, z, b, side)
    # The fixed singleton and fixed pair cancel each other.
    fit <- fastperm_spa_linear(c(2^55, -2^55, 0, x), c(1, 1, 1, z),
                              c(1, 2, 2, b + 2), side)
    expect_equal(fit$mean, -2)
    expect_equal(fit$p.value, ref$p.value, tolerance = 1e-7)
    # The final unit can never receive treatment. Its score cannot
    # set the scale of the random differences within the four pairs.
    u <- 2^-1050
    if (u > 0) {
      small <- fastperm_spa_linear(c(x * u, 2^1000), c(z, 0), c(b, 5), side)
      expect_equal(small$mean / u, -2)
      expect_equal(small$sd / u, 1)
      expect_equal(small$p.value, ref$p.value, tolerance = 1e-7)
    }
  }
})
