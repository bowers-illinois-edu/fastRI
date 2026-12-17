# A correct p-value alone cannot establish that we ever used the array.
#
# diagnostics = TRUE reports p.value, storage ("array" or "map") and
# array_bytes, the combined capacity in bytes of both probability arrays.
# The full span still determines eligibility. We report the bytes
# actually allocated for the requested tail.
# The default call must still return just the probability.

test_that("the array fits the two rank cases where coin was faster", {
  for (selected in list(17:48, 21:52)) {
    z <- as.integer(1:64 %in% selected)
    result <- .exact_linear_tail(1:64, z, diagnostics = TRUE)
    expect_identical(result$storage, "array")
    expect_equal(result$p.value, .exact_linear_tail(1:64, z), tolerance = 1e-12)
    expect_gt(result$array_bytes, 0)
    expect_lte(result$array_bytes, 2^21)
    # The original tables covered 0 through the largest sum. Keep
    # that boundary even though the two smaller tables use less.
    per_column <- 2 * 33 * .Machine$sizeof.longdouble
    original <- (sum(33:64) + 1) * per_column
    allocated <- (sum(33:64) - sum(selected) + 1) * per_column
    expect_equal(result$array_bytes, allocated, tolerance = 0)
    for (delta in c(-1, 0)) {
      budget <- original + delta
      fit <- .exact_linear_tail(1:64, z, diagnostics = TRUE,
                                max_array_bytes = budget)
      expected <- if (delta < 0) { "map" } else { "array" }
      expect_identical(fit$storage, expected)
      expect_equal(fit$array_bytes, if (delta < 0) { 0 } else { allocated },
                   tolerance = 0)
      expect_equal(fit$p.value, .exact_linear_tail(1:64, z), tolerance = 1e-12)
    }
  }
})

test_that("the byte limit includes both probability tables", {
  # With scores 1:4 and two treated, reserve rows for counts 0, 1, 2.
  # The range from the empty sum to 3 + 4 requires columns 0 through 7.
  # Compute the budget independently of the bytes fastRI reports.
  required <- 2 * 3 * 8 * .Machine$sizeof.longdouble
  z <- c(1, 0, 0, 1)
  for (lower in c(FALSE, TRUE)) {
    fits <- .exact_linear_tail(1:4, z, lower.tail = lower, diagnostics = TRUE,
                               max_array_bytes = required)
    short <- .exact_linear_tail(1:4, z, lower.tail = lower, diagnostics = TRUE,
                                max_array_bytes = required - 1)
    expect_identical(fits$storage, "array")
    # The observation is two from either extreme. Keep losses 0:2.
    expect_equal(fits$array_bytes, 2 * 3 * 3 * .Machine$sizeof.longdouble,
                 tolerance = 0)
    expect_identical(short$storage, "map")
    expect_equal(short$array_bytes, 0, tolerance = 0)
    # Sums are 3, 4, 5, 5, 6, 7. Both inclusive tails at 5 contain four.
    expect_equal(fits$p.value, 4/6, tolerance = 1e-12)
    expect_equal(short$p.value, 4/6, tolerance = 1e-12)
  }
})

test_that("both storage methods preserve ties across unequal strata", {
  # The 36 assignments from test-exact-storage.R. We treat units
  # 2, 4, 6 and 8, for an observed sum of 1 - 1 + 1 - 1 = 0.
  y <- c(-2, 1, 1, -1, 0, 1, 3, -1, 2)
  z <- as.integer(1:9 %in% c(2, 4, 6, 8))
  block <- rep(1:3, c(3, 4, 2))
  sums <- rowSums(expand.grid(a = y[1:3], b = combn(y[4:7], 2, sum),
                              c = y[8:9]))
  for (lower in c(FALSE, TRUE)) {
    p <- if (lower) { mean(sums <= 0) } else { mean(sums >= 0) }
    dense <- .exact_linear_tail(y, z, block, lower, diagnostics = TRUE)
    sparse <- .exact_linear_tail(y, z, block, lower, diagnostics = TRUE,
                                 max_array_bytes = 0)
    wide <- .exact_linear_tail(y * (2^32 + 1) + c(2^40, -2^39, 7)[block],
                               z, block, lower, diagnostics = TRUE)
    expect_identical(dense$storage, "array")
    expect_identical(sparse$storage, "map")
    expect_identical(wide$storage, "map")
    for (fit in list(dense, sparse, wide)) {
      expect_equal(fit$p.value, p, tolerance = 1e-12)
    }
  }
})

test_that("only unresolved combinations count towards max_states", {
  # In docs/interior-tails.md there are three undecided combinations
  # after scores 3, 2 and 1. Two have sum 3 but different treated counts.
  # Empty array cells must not count towards the limit.
  y <- c(3, 2, 1, 0, -2, -4)
  z <- c(1, 0, 0, 1, 1, 0)
  for (budget in c(0, 2^20)) {
    result <- .exact_linear_tail(y, z, max_states = 3, diagnostics = TRUE,
                                 max_array_bytes = budget)
    expect_identical(result$storage, if (budget == 0) { "map" } else { "array" })
    expect_equal(result$p.value, 9/20, tolerance = 1e-12)
    for (diagnose in c(FALSE, TRUE)) {
      expect_error(.exact_linear_tail(y, z, max_states = 2, diagnostics = diagnose,
                                      max_array_bytes = budget),
                   "exceed.*max_states|max_states.*exceed")
    }
  }
})

test_that("a wide range of unresolved sums requires no large array", {
  # Treat one unit in each pair. At the second gap either first choice still
  # needs later choices to settle the upper tail. The two partial sums
  # differ by more than a 32-bit index can represent.
  gap <- 2^32 + c(1, 2, 4)
  y <- as.vector(rbind(gap, 0))
  z <- c(0, 1, 1, 0, 0, 1)
  block <- rep(1:3, each = 2)
  sums <- rowSums(expand.grid(a = c(0, gap[1]), b = c(0, gap[2]),
                              c = c(0, gap[3])))
  result <- .exact_linear_tail(y, z, block, diagnostics = TRUE)
  expect_identical(result$storage, "map")
  expect_equal(result$array_bytes, 0)
  expect_equal(result$p.value, mean(sums >= gap[2]), tolerance = 1e-12)
})

test_that("one extra column crosses the default two MiB limit", {
  # Treat three of six. Both tables have four rows for counts 0:3.
  # The largest sum is 4 + 5 + high. Include the empty sum, so we
  # need high + 10 columns. Choose high to fit as many columns as possible.
  column_bytes <- 2 * 4 * .Machine$sizeof.longdouble
  columns <- floor(2^21 / column_bytes)
  z <- c(0, 1, 1, 0, 1, 0)
  for (extra in 0:1) {
    y <- c(1:5, columns - 10 + extra)
    result <- .exact_linear_tail(y, z, diagnostics = TRUE)
    expected <- if (extra == 0) { "array" } else { "map" }
    expect_identical(result$storage, expected)
    # The observed sum is 10. We can omit ten columns only after
    # deciding that the original arrays would have fit.
    bytes <- if (extra == 0) { (columns - 10) * column_bytes } else { 0 }
    expect_equal(result$array_bytes, bytes, tolerance = 0)
    expect_equal(result$p.value, mean(combn(y, 3, sum) >= 2 + 3 + 5),
                 tolerance = 1e-12)
  }
})
