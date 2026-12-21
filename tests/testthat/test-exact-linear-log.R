# Exercise both tables explicitly even on machines with 16-byte long doubles.
log_tail_budgets <- c(map = 0, array = 2^24)

test_that("rare interior tails and extremes retain their log probabilities", {
  for (n in c(1085, 1100)) {
    y <- rep(1:0, n)
    b <- rep(seq_len(n), each = 2)
    # One way to treat every high score and n ways to miss just one.
    z <- c(rep(1:0, n - 1), 0:1)
    target <- log(n + 1) - n * log(2)
    for (storage in names(log_tail_budgets)) {
      budget <- log_tail_budgets[[storage]]
      for (lower in c(FALSE, TRUE)) {
        observed <- if (lower) 1 - z else z
        fit <- .exact_linear_tail(y, observed, b, lower.tail = lower,
                                  max_array_bytes = budget, diagnostics = TRUE,
                                  log.p = TRUE)
        expect_identical(fit$storage, storage)
        expect_null(fit[["p.value"]])
        expect_lt(abs(fit$log.p.value - target), 1e-9)
        extreme <- if (lower) 1 - y else y
        lp <- .exact_linear_tail(y, extreme, b, lower.tail = lower,
                                 max_array_bytes = budget, log.p = TRUE)
        expect_lt(abs(lp + n * log(2)), 1e-9)
      }
    }
  }
})

test_that("an ordinary tail preserves a representable subnormal", {
  tiny <- .Machine$double.xmin * .Machine$double.eps
  skip_if(tiny == 0, "Requires gradual underflow")
  for (budget in log_tail_budgets) {
    # In units of the smallest subnormal, 1086/2048 is just over 1/2.
    expect_silent(p <- .exact_linear_tail(
      rep(1:0, 1085), c(rep(1:0, 1084), 0:1), rep(1:1085, each = 2),
      max_array_bytes = budget))
    expect_identical(p, tiny)
  }
})

test_that("ordinary tails warn when rounding to zero", {
  for (budget in log_tail_budgets) {
    # 1101/2^26 of the smallest subnormal rounds to zero.
    expect_warning(p <- .exact_linear_tail(
      rep(1:0, 1100), c(rep(1:0, 1099), 0:1), rep(1:1100, each = 2),
      max_array_bytes = budget), "log.p", fixed = TRUE)
    expect_identical(p, 0)
  }
})

test_that("a single tied-group transition can underflow before accumulation", {
  # Choose 600 of 1200. At 599 ones, the upper tail contains the
  # all-ones choice and 600 * 600 exchanges of a one for a zero.
  y <- rep(1:0, each = 600)
  z <- c(rep(1, 599), 0, 1, rep(0, 599))
  # Sum log ratios independently of the hypergeometric density.
  target <- log1p(600^2) - sum(log((601:1200) / (1:600)))
  for (storage in names(log_tail_budgets)) {
    fit <- .exact_linear_tail(y, z, log.p = TRUE, diagnostics = TRUE,
                              max_array_bytes = log_tail_budgets[[storage]])
    expect_identical(fit$storage, storage)
    expect_lt(abs(fit$log.p.value - target), 1e-9)
  }
})

test_that("logs near one retain the strict opposite tail", {
  # Only treating all low scores misses the upper threshold of one.
  y <- rep(1:0, 60)
  z <- c(1:0, rep(0:1, 59))
  b <- rep(1:60, each = 2)
  target <- log1p(-2^-60)
  for (budget in log_tail_budgets) {
    for (lower in c(FALSE, TRUE)) {
      observed <- if (lower) 1 - z else z
      lp <- .exact_linear_tail(y, observed, b, lower.tail = lower,
                               log.p = TRUE, max_array_bytes = budget)
      expect_lt(abs(lp / target - 1), 1e-10)
    }
  }
})

test_that("both inclusive log tails match enumeration with ties and fixed blocks", {
  # Interleave a one-of-three and a two-of-three block, then a fixed unit.
  y <- c(-2, 1, 1, 1, 1, 4, 9)
  b <- c(1, 2, 1, 2, 1, 2, 3)
  choices <- expand.grid(treated = c(1, 3, 5), control = c(2, 4, 6))
  assignments <- apply(choices, 1, function(row) {
    as.integer(seq_along(y) %in% c(row[1], setdiff(c(2, 4, 6), row[2]), 7))
  })
  sums <- drop(crossprod(y, assignments))
  for (budget in log_tail_budgets) {
    for (j in seq_along(sums)) {
      for (lower in c(FALSE, TRUE)) {
        include <- if (lower) sums <= sums[j] else sums >= sums[j]
        lp <- .exact_linear_tail(y, assignments[, j], b, lower.tail = lower,
                                 log.p = TRUE, max_array_bytes = budget)
        expect_lt(abs(lp - log(mean(include))), 1e-12)
        if (all(include)) expect_identical(lp, 0)
      }
    }
  }
})

test_that("log mode honors the state limit", {
  y <- rep(1:0, 8)
  z <- c(rep(1:0, 4), rep(0:1, 4))
  b <- rep(1:8, each = 2)
  for (budget in log_tail_budgets) {
    expect_error(.exact_linear_tail(y, z, b, log.p = TRUE, max_states = 1,
                                    max_array_bytes = budget), "exceed.*max_states")
  }
})

test_that("invalid private log flags require a logical value", {
  for (bad in list(NA, 1, "TRUE", logical(), c(TRUE, FALSE))) {
    expect_error(.exact_linear_tail(1:2, 1:0, log.p = bad),
                 "log[.]p.*(TRUE.*FALSE|logical)")
  }
})

test_that("a near-certain tail excludes only the strict opposite with unequal ties", {
  # Each block has three ways to score one and one way to score zero.
  # Only one of 4^31 assignments scores zero, and 31 * 3 score one.
  y <- rep(c(0, 1, 1, 1), 31)
  z <- c(0, 1, 0, 0, rep(c(1, 0, 0, 0), 30))
  b <- rep(1:31, each = 4)
  for (budget in log_tail_budgets) {
    upper <- .exact_linear_tail(y, z, b, log.p = TRUE, max_array_bytes = budget)
    lower <- .exact_linear_tail(y, z, b, lower.tail = TRUE, log.p = TRUE,
                                max_array_bytes = budget)
    expect_lt(abs(upper / log1p(-4^-31) - 1), 1e-10)
    expect_lt(abs(lower - (log(94) - 31 * log(4))), 1e-12)
  }
})
