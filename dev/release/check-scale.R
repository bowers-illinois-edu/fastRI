# Diagnostic examples for the 0.1.0 release decision. Run on fastRI
# 2e91875 in an isolated library. No sampling or seed is required.
library(fastRI)
print(packageVersion("fastRI"))
options(digits = 17)

# Use integer scores for enumeration. Multiplying every score by a
# positive constant preserves the two-sided ordering about the mean.
exact_two_sided <- function(sums) {
  # The first assignment in each enumeration is the observation.
  distance <- abs(sums - mean(sums))
  mean(distance >= distance[1])
}

# Draw one of three. The reflected upper threshold is outside the
# support. The observation itself has to be in the lower tail.
s <- c(1, 14, 15)
z <- c(1, 0, 0)
for (divisor in c(1, 10)) {
  a <- fastperm_spa_linear(s / divisor, z, rep(1, 3))
  print(c(divisor = divisor, exact = exact_two_sided(s), reported = a$p.value,
          observed = a$statistic, lower = a$mean - abs(a$statistic - a$mean)))
}

# Treat one in each of five pairs. Both assignments at the extremes
# have the same distance from the mean. Enumerate all 32 assignments.
sums <- rowSums(expand.grid(rep(list(1:2), 5)))
stopifnot(length(sums) == 32L, exact_two_sided(sums) == 2 / 32)
for (divisor in c(1, 10)) {
  a <- fastperm_spa_linear(rep(1:2, 5) / divisor, rep(1:0, 5), rep(1:5, each = 2))
  print(c(divisor = divisor, exact = exact_two_sided(sums), reported = a$p.value,
          maximum = a$cgf$supmax, upper = a$mean + abs(a$statistic - a$mean)))
}

# The approximation need not equal the exact probability at an
# interior sum. It should be finite and invariant to score units.
for (unit in c(1, 10000)) {
  a <- fastperm_spa_linear(rep(c(-1, 1), 4) * unit, c(rep(0:1, 3), 1, 0),
                            rep(1:4, each = 2), "greater")
  print(c(unit = unit, reported = a$p.value))
}

# Two orthogonal scores. Changing units in the second column should
# preserve the full rank quadratic with the default covariance metric.
z <- rep(0:1, each = 6)
for (divisor in c(1, 10000)) {
  X <- cbind(first = rep(0:1, 6), second = z / divisor)
  a <- fastperm_spa_quadratic(X, z, rep(1, 12))
  difference <- crossprod(X, z) - colSums(X) / 2
  Q <- sum(difference * solve(a$metric, difference))
  print(c(divisor = divisor, rank = a$rank, expected_Q = Q,
          reported_Q = a$statistic, p = a$p.value))
}
