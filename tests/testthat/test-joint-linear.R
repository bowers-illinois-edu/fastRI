# Calculate the approximation directly from the probability of each sum.
# This avoids fastRI's recursion over units. We use interior thresholds
# away from the mean so that subtracting the reciprocals is safe.
reference_linear_lr <- function(sums, log_prob, observed) {
  tilted <- function(h) {
    log_weights <- log_prob + h * sums
    offset <- max(log_weights)
    weights <- exp(log_weights - offset)
    total <- sum(weights)
    mu <- sum(weights * sums) / total
    list(k = offset + log(total), mu = mu,
         variance = sum(weights * (sums - mu)^2) / total)
  }
  h <- stats::uniroot(function(h) { tilted(h)$mu - observed },
                      c(-2, 2), tol = 1e-13)$root
  at_root <- tilted(h)
  w <- sqrt(2 * (h * observed - at_root$k))
  u <- abs(h) * sqrt(at_root$variance)
  # For a negative h we need the lower tail. Reflect both signs.
  stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1/u - 1/w)
}

test_that("unequal treatment fractions give the right observed and reflected tails", {
  # Treat 2 of 5, 3 of 4, 1 of 3 and 1 of 2. The last two blocks
  # are fixed. All 240 assignments have the same probability.
  x <- c(0, 3, 4, 5, 8, 3, 3, 6, 8, 1, 1, 4, 0, 2, 17, -9)
  b <- rep(1:6, c(5, 4, 3, 2, 1, 1))
  z <- seq_along(x) %in% c(2, 4, 6, 8, 9, 12, 14, 15)
  sums <- 17 + rowSums(expand.grid(
    a = utils::combn(c(0, 3, 4, 5, 8), 2, sum),
    b = utils::combn(c(3, 3, 6, 8), 3, sum),
    c = c(1, 1, 4), d = c(0, 2)
  ))
  expect_length(sums, 240)
  expect_equal(mean(sums), 43)
  expect_equal(sum(x[z]), 48)
  prob <- rep(-log(length(sums)), length(sums))
  upper <- reference_linear_lr(sums, prob, 48)
  lower <- reference_linear_lr(sums, prob, 38)
  expect_gt(abs(upper - lower), 1e-4)

  # Interleave strata with numeric names that print alike.
  for (i in list(seq_along(x), order(stats::ave(seq_along(x), b, FUN = seq_along)))) {
    fit <- fastperm_spa_linear(x[i], z[i], 1e15 + b[i], "two.sided")
    expect_equal(fit$mean, mean(sums))
    expect_equal(fit$sd, sqrt(mean((sums - 43)^2)), tolerance = 1e-12)
    expect_equal(fit$p.value, upper + lower, tolerance = 1e-9)
    expect_equal(saddlepoint_tail(fit$cgf, 48), upper, tolerance = 1e-9)
    expect_equal(saddlepoint_tail(fit$cgf, 38, TRUE), lower, tolerance = 1e-9)
  }
})

test_that("the log tail remains accurate with more assignments than R can count", {
  # Choose 520 of 1040 people. If h treated people score +1,
  # the sum is 2*h - 520. Its probability is hypergeometric.
  x <- rep(c(-1, 1), each = 520)
  b <- rep(1, 1040)
  h <- 0:520
  log_prob <- stats::dhyper(h, 520, 520, 520, log = TRUE)
  z <- c(seq_len(520) <= 180, seq_len(520) <= 340)
  target <- reference_linear_lr(2 * h - 520, log_prob, 160)
  expect_gt(target, 0)
  expect_lt(target, 1e-20)
  for (sign in c(1, -1)) {
    side <- if (sign > 0) { "greater" } else { "less" }
    fit <- fastperm_spa_linear(sign * x, z, b, side)
    expect_equal(fit$statistic, sign * 160)
    expect_lt(abs(fit$p.value / target - 1), 1e-8)
    lp <- saddlepoint_tail(fit$cgf, sign * 160, sign < 0, log.p = TRUE)
    expect_lt(abs(lp - log(target)), 1e-8)
  }
})

test_that("the signed rank approximation preserves decisions close to 0.05", {
  # Treat one person per pair. The higher scores are ranks 1 to 120.
  # Compare three adjacent attainable sums near the exact 5% cutoff.
  ranks <- 1:120
  sums <- 0:sum(ranks)
  log_prob <- stats::dsignrank(sums, 120, log = TRUE)
  # Ranks 78 through 120 sum to 4257. Treat the higher score
  # in one extra pair of rank 1 or 2 for the next two sums.
  thresholds <- sum(78:120) + 0:2
  exact <- stats::psignrank(thresholds - 1, 120, lower.tail = FALSE)
  expect_identical(exact <= 0.05, c(FALSE, FALSE, TRUE))
  expected <- vapply(thresholds, function(t) {
    reference_linear_lr(sums, log_prob, t)
  }, numeric(1))
  expect_true(min(expected) < 0.05 && max(expected) > 0.05)
  expect_lt(max(abs(expected - 0.05)), 0.001)

  set.seed(391)
  before <- .Random.seed
  for (i in seq_along(thresholds)) {
    z <- ranks >= 78 | ranks == i - 1L
    fit <- fastperm_spa_linear(c(0 * ranks, ranks), c(!z, z),
                              rep(ranks, 2), "greater")
    expect_equal(fit$statistic, thresholds[i])
    expect_lt(abs(fit$p.value - expected[i]), 1e-9)
    expect_identical(fit$p.value <= 0.05, expected[i] <= 0.05)
    expect_identical(fit$p.value <= 0.05, exact[i] <= 0.05)
  }
  expect_identical(.Random.seed, before)
})
