# At the extremes we can check the inclusive p-value by enumeration.
# For interior thresholds we check the approximation against itself
# in different units, not against a discrete exact tail.

test_that("two-sided tests retain the observed extreme in either direction", {
  # The mean is 10. Only the first of three possible sums is at
  # least 9 away. Sign reversal exchanges the upper and lower tails.
  s <- c(1, 14, 15)
  z <- c(1, 0, 0)
  for (unit in c(1, -1, 0.1, -0.1)) {
    fit <- fastperm_spa_linear(unit * s, z, rep(1, 3))
    expect_equal(fit$p.value, 1 / 3, tolerance = 1e-12)
  }
})

test_that("two-sided tests include the equally distant opposite extreme", {
  # One treated person per pair. The all-low and all-high choices
  # are equally far from the mean, even with decimal scores.
  sums <- rowSums(expand.grid(rep(list(1:2), 5)))
  distance <- abs(sums - mean(sums))
  exact <- mean(distance >= max(distance))
  expect_equal(exact, 2 / 32)
  for (z in list(rep(1:0, 5), rep(0:1, 5))) {
    fit <- fastperm_spa_linear(rep(1:2, 5) / 10, z, rep(1:5, each = 2))
    expect_equal(fit$p.value, exact, tolerance = 1e-12)
  }

  # The two extremes need not have equal mass. With mean 2,
  # two people score 0 and one scores 4. Doubling either mass fails.
  s <- c(0, 0, 3, 3, 4)
  for (i in c(1, 5)) {
    fit <- fastperm_spa_linear(s, as.integer(seq_along(s) == i), rep(1, 5))
    expect_equal(fit$p.value, 3 / 5, tolerance = 1e-12)
  }
})

test_that("close but distinct distances do not create an extra tie", {
  # The middle score is just above 1 so the mean exceeds 1.
  # Only 0 is at least as far from the mean as 0.
  for (gap in c(2^-32, 2^-50)) {
    for (unit in c(1, 1e-4)) {
      s <- c(0, 1 + gap, 2) * unit
      expect_gt(s[2], s[3] / 2)
      fit <- fastperm_spa_linear(s, c(1, 0, 0), rep(1, 3))
      expect_equal(fit$p.value, 1 / 3, tolerance = 1e-12)

      # The second randomization gives the same sums twice. We
      # still need the comparison at the opposite extreme when
      # more than one stratum has a random assignment.
      paired <- fastperm_spa_linear(c(s, 0, 0), c(1, 0, 0, 1, 0),
                                     c(1, 1, 1, 2, 2))
      expect_equal(paired$p.value, 2/6, tolerance = 1e-12)
    }
  }
})

test_that("changing score units preserves interior saddlepoint tails", {
  # Three high scores and one low score give a treated sum of 2.
  # At this sum the saddlepoint solves tanh(theta) = 1/2.
  # Use the known root to check the Lugannani-Rice approximation
  # independently of the package's numerical search.
  theta <- atanh(1 / 2)
  w <- sqrt(2 * (2 * theta - 4 * log(cosh(theta))))
  u <- theta * sqrt(4 * (1 - tanh(theta)^2))
  expected <- stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1 / u - 1 / w)
  z <- c(rep(0:1, 3), 1, 0)
  b <- rep(1:4, each = 2)
  reference <- fastperm_spa_linear(rep(c(-1, 1), 4), z, b, "greater")$p.value
  # Allow for numerical derivatives but still distinguish the
  # saddlepoint approximation from the corresponding normal tail.
  expect_equal(reference, expected, tolerance = 1e-5)
  for (unit in c(1, 10000, 1e-10)) {
    s <- rep(c(-1, 1), 4) * unit
    for (alt in c("greater", "less")) {
      score <- if (alt == "greater") { s } else { -s }
      fit <- fastperm_spa_linear(score, z, b, alt)
      target <- if (alt == "greater") { 2 } else { -2 }
      expect_equal(fit$statistic / unit, target)
      expect_equal(fit$p.value, reference, tolerance = 1e-7)
      log_p <- saddlepoint_tail(fit$cgf, fit$statistic, lower.tail = alt == "less",
                                log.p = TRUE)
      expect_equal(log_p, log(reference), tolerance = 1e-7)
    }
  }
})

test_that("rescaling an independent score preserves the covariance quadratic", {
  # Six treated among twelve. We use a fixed score that happens to
  # separate the groups in this assignment. The alternating score has
  # zero imbalance and zero covariance with it. The second treated sum
  # has mean 3 and variance 6 * (1/2) * (1/2) * 6/11 = 9/11.
  # Thus Q = (6 - 3)^2 / (9/11) = 11 in either set of units.
  z <- rep(0:1, each = 6)
  b <- rep(1, 12)
  X <- cbind(rep(0:1, 6), z)
  ref <- fastperm_spa_quadratic(X, z, b)
  expect_true(is.finite(ref$p.value) && ref$p.value > 0 && ref$p.value < 1)
  for (unit in c(1, 1e-4, 1e-10)) {
    fit <- fastperm_spa_quadratic(cbind(X[, 1], unit * X[, 2]), z, b)
    expect_equal(fit$rank, 2)
    expect_equal(fit$statistic, 11, tolerance = 1e-10)
    expect_equal(fit$p.value, ref$p.value, tolerance = 1e-8)
    # Repeating the same score in different units adds no information.
    duplicate <- fastperm_spa_quadratic(cbind(z, z * unit), z, b)
    expect_equal(duplicate$rank, 1)
    expect_equal(duplicate$statistic, 11, tolerance = 1e-10)
  }
})

test_that("the quadratic saddlepoint uses both scores after rescaling", {
  # Swap two people with the same alternating score. Now the second
  # treated sum is 5. Q = (5 - 3)^2 / (9/11) lies above the mean 2
  # and below the attainable value 11. Check for Gaussian fallback.
  s <- rep(0:1, each = 6)
  z <- s
  z[c(1, 7)] <- 1:0
  b <- rep(1, 12)
  X <- cbind(rep(0:1, 6), s)
  gaussian <- fastperm_spa_quadratic(X, z, b)
  ref <- fastperm_spa_quadratic(X, z, b, method = "saddlepoint")
  expect_true(length(ref$p.value.rstar) == 1L && is.finite(ref$p.value.rstar))
  expect_gt(abs(ref$p.value - gaussian$p.value), 1e-6)
  X[, 2] <- s / 10000
  fit <- fastperm_spa_quadratic(X, z, b, method = "saddlepoint")
  expect_equal(fit$rank, 2)
  expect_equal(fit$statistic, 44 / 9, tolerance = 1e-10)
  expect_equal(fit$p.value, ref$p.value, tolerance = 1e-6)
  expect_equal(fit$p.value.rstar, ref$p.value.rstar, tolerance = 1e-6)
})

# In three triples, rounding the three contributions to a reflected
# threshold separately can move the two-sided p-value across 0.05.
test_that("opposite extremes remain tied across strata", {
  cases <- list(
    list(c(0, 1, 3), c(0, 1, 6), c(0, 7, 9)),
    list(c(0, 0, 1), c(0, 3, 3), c(0, 0, 2)),
    # Distances cancel across different denominators too. Each
    # block has mean 1/3 or 2/3. Together the extremes are 0 and 2.
    list(c(0, 0, 1), c(0, 0, 1, 1, 1, 1)),
    # The next three terms are 1/3, -1 and 2/3. R can lose
    # the tie if we round each term separately before adding.
    list(c(0, 0, 1), c(0, 2, 2, 2), c(0, 0, 0, 0, 2, 2))
  )
  for (blocks in cases) {
    sums <- rowSums(expand.grid(blocks))
    expected <- mean(sums == min(sums) | sums == max(sums))
    expect_equal(2 * mean(sums), min(sums) + max(sums))
    b <- rep(seq_along(blocks), lengths(blocks))
    for (unit in c(1, -1, 3, 2^-500, 2^500)) {
      fit <- fastperm_spa_linear(unlist(blocks) * unit, !duplicated(b), b)
      expect_equal(fit$p.value, expected, tolerance = 1e-12)
    }
  }
})

test_that("the original CGF retains small log probabilities at large scales", {
  # With one treated person E[exp(-T)] rounds to 1/2.
  cg <- fastperm_linear_cgf(c(0, 2^55), 0:1, c(1, 1))
  expect_equal(cg$cgf(-1), -log(2))
})

test_that("passing the covariance back as a metric preserves the quadratic", {
  z <- rep(0:1, each = 6)
  b <- rep(1, 12)
  X <- cbind(rep(0:1, 6), z / 10000)
  reference <- fastperm_spa_quadratic(X, z, b)
  explicit <- fastperm_spa_quadratic(X, z, b, metric = reference$metric)
  expect_equal(explicit$rank, 2)
  expect_equal(explicit$statistic, 11, tolerance = 1e-10)
  expect_equal(explicit$p.value, reference$p.value, tolerance = 1e-8)
})

test_that("a fixed block does not move the reflected threshold", {
  # Only the first three triples vary. Their observed sum is 0.
  # The opposite threshold 52/3 lies strictly below 18.
  x <- c(0, 1, 3, 0, 1, 6, 0, 6, 9)
  z <- rep(c(1, 0, 0), 3)
  b <- rep(1:3, each = 3)
  cg <- fastperm_linear_cgf(x, z, b)
  expected <- 1/27 + saddlepoint_tail(cg, 52/3)
  expect_gt(expected, 1/27)
  for (unit in c(1, -1, 3)) {
    fit <- fastperm_spa_linear(unit * c(x, 2^56), c(z, 1), c(b, 4))
    expect_equal(fit$p.value, expected, tolerance = 1e-7)
  }
})

test_that("the derivatives preserve the units of the scores away from zero", {
  # Given a tilt of -1, the chance of treating the higher score
  # rounds to zero. Both the tilted mean and variance then vanish.
  cg <- fastperm_linear_cgf(c(0, 2^55), 0:1, c(1, 1))
  expect_equal(cg$d1(-1), 0)
  expect_equal(cg$d2(-1), 0)

  # Directly weight each of the six subsets by exp(theta * sum).
  x <- c(-4, 0, 2, 5)
  sums <- combn(x, 2, sum)
  for (unit in c(1, 1e4, 1e-10)) {
    cg <- fastperm_linear_cgf(x * unit, c(0, 0, 1, 1), rep(1, 4))
    for (theta in c(-0.4, 0.3)) {
      w <- exp(theta * sums)
      mu <- stats::weighted.mean(sums, w)
      v <- stats::weighted.mean((sums - mu)^2, w)
      expect_equal(cg$d1(theta / unit) / unit, mu, tolerance = 1e-8)
      expect_equal(cg$d2(theta / unit) / unit^2, v, tolerance = 1e-8)
    }
  }
})

test_that("multiplying the entire metric changes Q but preserves its tail", {
  z <- rep(0:1, each = 6)
  z[c(1, 7)] <- 1:0
  b <- rep(1, 12)
  X <- cbind(rep(0:1, 6), rep(0:1, each = 6))
  for (method in c("gaussian", "saddlepoint")) {
    ref <- fastperm_spa_quadratic(X, z, b, method = method)
    for (unit in c(1e10, 1e-10)) {
      fit <- fastperm_spa_quadratic(X, z, b, metric = ref$metric * unit,
                                    method = method)
      expect_equal(fit$rank, 2)
      expect_equal(fit$statistic * unit, 44 / 9, tolerance = 1e-10)
      expect_equal(fit$eigenvalues * unit, ref$eigenvalues, tolerance = 1e-10)
      expect_equal(fit$mean * unit, ref$mean, tolerance = 1e-10)
      expect_equal(fit$p.value, ref$p.value, tolerance = 1e-6)
    }
  }
})

test_that("an interior reflection that rounds to the extreme signals lost precision", {
  # In each pair the opposite choice is equally distant. The final
  # triple puts the reflected threshold only 2^-55 / 3 inside the
  # support. Even after centering we cannot resolve this distance.
  b <- c(rep(1:5, each = 2), 6, 6, 6)
  x <- c(rep(c(0.1, 0.2), 5), 0, 0, 2^-55)
  for (unit in c(-1, 1)) {
    expect_error(fastperm_spa_linear(unit * x, !duplicated(b), b), "precision")
  }
})
