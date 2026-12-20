test_that("both tails reach the saddlepoint when pair differences vary widely", {
  # One person per pair. We observe all eight large positive scores
  # and three of the four small positive scores. The exact upper
  # p-value is (4 + 1) / 4096. The former search limit gives 0.073.
  eps <- 1e-8
  scores <- c(rep(c(-1, 1), 8), rep(c(-eps, eps), 4))
  z <- c(rep(0:1, 11), 1:0)
  blocks <- rep(1:12, each = 2)

  # Independently evaluate the saddlepoint approximation. At the
  # solution, the large pairs contribute 8 to machine precision.
  # Each small pair has tilted mean eps * tanh(theta * eps).
  # To sum to 2 * eps we need theta * eps = atanh(1/2).
  a <- atanh(1/2)
  w <- sqrt(2 * (8 * log(2) + 2 * a - 4 * log(cosh(a))))
  u <- a * sqrt(3)
  target <- stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1/u - 1/w)
  # R stores the total near 8 to about 16 digits. Multiplication
  # by a tilt near 55 million can amplify the last digit.
  for (sign in c(1, -1)) {
    side <- if (sign == 1) { "greater" } else { "less" }
    fit <- fastperm_spa_linear(sign * scores, z, blocks, side)
    expect_lt(abs(fit$p.value / target - 1), 1e-5)
    lp <- saddlepoint_tail(fit$cgf, fit$statistic, lower.tail = sign < 0,
                           log.p = TRUE)
    expect_lt(abs(lp - log(target)), 1e-5)
    both <- fastperm_spa_linear(sign * scores, z, blocks, "two.sided")
    expect_lt(abs(both$p.value / (2 * target) - 1), 1e-5)
  }
})

test_that("a search without a solution reports the failure", {
  # Simulate a derivative that has lost all variation to rounding.
  # Neither direction can reach the requested mean. No finite
  # search limit is a solution. The failure should be informative.
  cg <- list(mean = 0, d1 = function(theta) {
    if (!is.finite(theta)) { stop("Nonfinite search argument") }
    0
  })
  for (t in c(-1, 1)) {
    expect_error(.solve_saddle(cg, t), "saddlepoint")
  }
})

test_that("a rounded tilted mean cannot certify an unresolved saddlepoint", {
  # As before, the four small pairs need a tilted mean of eps/2
  # apiece. At theta = 0.5/eps this is still too low because
  # tanh(0.5) < 0.5. Adding the eight large scores can nevertheless
  # round the computed mean to the target. Using this apparent solution
  # can change the approximate p-value even though the exact tail
  # remains 5/4096.
  z <- c(rep(0:1, 3), 1:0, rep(0:1, 8))
  b <- rep(1:12, each = 2)
  # At eps = 1e-9 and 8e-10 the search first encloses the root
  # at 2^30. The estimated rounding in the log weight at the root
  # is 9.76e-7 and 1.22e-6 respectively. Only the first is within
  # the 1e-6 allowance. Checking the last doubling alone misses this.
  a <- atanh(1/2)
  w <- sqrt(2 * (8 * log(2) + 2 * a - 4 * log(cosh(a))))
  target <- stats::pnorm(w, lower.tail = FALSE) +
    stats::dnorm(w) * (1/(a * sqrt(3)) - 1/w)
  for (eps in c(1e-9, 8e-10, 2^-48, 2^-50)) {
    x <- c(rep(c(-eps, eps), 4), rep(c(-1, 1), 8))
    for (sign in c(1, -1)) {
      side <- if (sign == 1) { "greater" } else { "less" }
      if (eps == 1e-9) {
        fit <- fastperm_spa_linear(sign * x, z, b, side)
        expect_lt(abs(fit$p.value / target - 1), 1e-5)
      } else {
        expect_error(fastperm_spa_linear(sign * x, z, b, side), "precision")
      }
    }
  }
})
