# We want to change how fastRI stores partial sums without changing the
# randomization distribution. These checks also run on the original code.
test_that("the two slower rank tests and a very small tail agree with Wilcoxon", {
  # With 32 of 64 ranks treated, R's Wilcoxon statistic subtracts the
  # smallest possible sum. Add probability masses directly in both tails.
  u <- 0:1024
  mass <- stats::dwilcox(u, 32, 32)
  mass <- mass / sum(mass)
  treated <- list(center = 17:48, cutoff = 21:52, rare = c(32, 34:64))
  for (which_case in names(treated)) {
    ranks <- treated[[which_case]]
    z <- as.integer(1:64 %in% ranks)
    observed <- sum(ranks) - sum(1:32)
    upper <- .exact_linear_tail(1:64, z)
    lower <- .exact_linear_tail(1:64, z, lower.tail = TRUE)
    # Compare ratios. An absolute tolerance of 1e-12 would accept zero
    # in the rare case, where only two assignments qualify.
    expect_equal(upper / sum(mass[u >= observed]), 1, tolerance = 1e-12,
                 info = which_case)
    expect_equal(lower / sum(mass[u <= observed]), 1, tolerance = 1e-12,
                 info = which_case)
    if (which_case == "rare") {
      expect_equal(upper * choose(64, 32), 2, tolerance = 1e-12)
    }
  }
})

test_that("the same partial sum can arise at different treated counts", {
  # Treat four of eight. We can make 3 with {3}, {2, 1} or {2, 1, 0}.
  # The number of choices left differs. The two zeros are distinct units.
  # Check every possible observation against the 70 labeled assignments.
  y <- c(3, 2, 1, 0, 0, -1, -2, -4)
  labels <- combn(8, 4, function(i) { as.integer(1:8 %in% i) })
  totals <- drop(crossprod(labels, y))
  for (lower in c(FALSE, TRUE)) {
    expected <- vapply(totals, function(s) {
      if (lower) { mean(totals <= s) } else { mean(totals >= s) }
    }, numeric(1))
    actual <- apply(labels, 2, function(z) {
      .exact_linear_tail(y, z, lower.tail = lower)
    })
    expect_equal(actual, expected, tolerance = 1e-12)
  }
})

test_that("changing the distance between attainable sums preserves their order", {
  # Treat one of three, two of four and one of a pair. The last member
  # of the first stratum ties the second. Enumerate by position so that
  # no code for grouping or storing sums is shared with fastRI.
  y <- c(-2, 1, 1, -1, 0, 1, 3, -1, 2)
  block <- rep(1:3, c(3, 4, 2))
  choices <- expand.grid(a = 1:3, b = 1:6, c = 8:9)
  pairs <- combn(4:7, 2)
  z <- vapply(seq_len(nrow(choices)), function(i) {
    selected <- c(choices$a[i], pairs[, choices$b[i]], choices$c[i])
    as.integer(1:9 %in% selected)
  }, integer(9))
  sums <- drop(crossprod(z, y))
  expect_equal(length(sums), 3 * 6 * 2)
  # Each stratum contributes a fixed number of offsets. These shifts
  # and one common positive multiplier cannot change any tail or tie.
  offset <- c(2^40, -2^39, 7)[block]
  for (score in list(y, y + offset, y * (2^32 + 1) + offset)) {
    upper <- apply(z, 2, function(label) {
      .exact_linear_tail(score, label, block)
    })
    lower <- apply(z, 2, function(label) {
      .exact_linear_tail(score, label, block, lower.tail = TRUE)
    })
    expect_equal(upper, vapply(sums, function(s) { mean(sums >= s) }, numeric(1)),
                 tolerance = 1e-12)
    expect_equal(lower, vapply(sums, function(s) { mean(sums <= s) }, numeric(1)),
                 tolerance = 1e-12)
  }
})
