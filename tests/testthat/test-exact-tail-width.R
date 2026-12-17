test_that("the requested tail determines how many columns we keep", {
  # One treated unit in each pair gives -9, -6, -5, -2. We observe
  # -5. We keep the largest allowed distance to include ties.
  y <- c(-5, -2, -4, 0)
  z <- c(1, 0, 0, 1)
  b <- c(1, 1, 2, 2)
  column <- 2 * 2 * .Machine$sizeof.longdouble
  for (lower in c(FALSE, TRUE)) {
    n <- if (lower) { 5 } else { 4 }
    p <- if (lower) { 3/4 } else { 2/4 }
    # The full tables cover -9 through 0 or 0 through 9. Even a
    # budget large enough for n columns must preserve map selection.
    for (capacity in c(0, n, 9, 10, 11)) {
      f <- .exact_linear_tail(y, z, b, lower, diagnostics = TRUE,
                              max_array_bytes = capacity * column)
      expect_equal(f$p.value, p)
      expect_identical(f$storage, if (capacity < 10) { "map" } else { "array" })
      expect_equal(f$array_bytes, if (capacity < 10) { 0 } else { n * column })
    }
  }
})

test_that("one column suffices at an extreme, including tied maxima", {
  # Six choices of two units. The three labelled pairs of top scores
  # all reach 8. The opposite tail is certain and needs no table.
  y <- c(4, 4, 1, 4)
  z <- c(1, 1, 0, 0)
  for (sign in c(1, -1)) {
    f <- .exact_linear_tail(sign * y, z, lower.tail = sign < 0, diagnostics = TRUE)
    expect_equal(f$p.value, 3/6)
    expect_identical(f$storage, "array")
    expect_equal(f$array_bytes, 2 * 3 * .Machine$sizeof.longdouble)
    certain <- .exact_linear_tail(sign * y, z, lower.tail = sign > 0, diagnostics = TRUE)
    expect_equal(certain$p.value, 1)
    expect_identical(certain$storage, "none")
    expect_equal(certain$array_bytes, 0)
  }
})

test_that("even one column cannot turn a previous map case into an array", {
  # The full layout exceeds the default limit and even a 32-bit
  # column count. Only the observed assignment attains the maximum.
  y <- c(0, 1, 2^40)
  for (sign in c(1, -1)) {
    f <- .exact_linear_tail(sign * y, c(0, 0, 1), lower.tail = sign < 0,
                            diagnostics = TRUE)
    expect_equal(f$p.value, 1/3)
    expect_identical(f$storage, "map")
    expect_equal(f$array_bytes, 0)
  }
})

test_that("rows restart at each site while distances include earlier sites", {
  # Choose one of three and two of four. The other three sites
  # always contribute the same score. They must not widen either
  # array, even when a fixed contribution is large.
  y <- c(-1, 2, 2, -3, 0, 1, 4, 2^45, -2^42, 7, 7, 7, 7)
  b <- rep(1:5, c(3, 4, 1, 1, 4))
  choices <- expand.grid(i = 1:3, j = 1:6)
  pairs <- combn(4:7, 2)
  assignments <- vapply(seq_len(nrow(choices)), function(k) {
    ids <- c(choices$i[k], pairs[, choices$j[k]], 8, 10:12)
    as.integer(seq_along(y) %in% ids)
  }, integer(length(y)))
  # The four ways to choose three 7s multiply numerator and
  # denominator by four. Enumerating one is enough.
  totals <- drop(crossprod(assignments, y))
  for (k in seq_along(totals)) {
    for (lower in c(FALSE, TRUE)) {
      z <- assignments[, k]
      signed <- if (lower) { -totals } else { totals }
      p <- mean(signed >= signed[k])
      cols <- if (p == 1) { 0 } else { max(signed) - signed[k] + 1 }
      f <- .exact_linear_tail(y, z, b, lower, diagnostics = TRUE)
      expect_equal(f$p.value, p, tolerance = 1e-12)
      expect_identical(f$storage, if (p == 1) { "none" } else { "array" })
      expect_equal(f$array_bytes, 2 * 3 * cols * .Machine$sizeof.longdouble)
    }
  }
})

test_that("both signs contribute to the original budget threshold", {
  # Three of four give sums -6, -3, 0, 3. A partial sum can fall
  # outside those extremes, so the full layout covers -7 through 5.
  y <- c(-5, -2, 1, 4)
  z <- c(1, 1, 0, 1)
  column <- 2 * 4 * .Machine$sizeof.longdouble
  for (lower in c(FALSE, TRUE)) {
    for (budget in c(13 * column - 1, 13 * column)) {
      f <- .exact_linear_tail(y, z, lower.tail = lower, diagnostics = TRUE,
                              max_array_bytes = budget)
      fits <- budget == 13 * column
      width <- if (lower) { 4 } else { 7 }
      expect_identical(f$storage, if (fits) { "array" } else { "map" })
      expect_equal(f$array_bytes, if (fits) { width * column } else { 0 })
      expect_equal(f$p.value, if (lower) { 2/4 } else { 3/4 })
    }
  }
})

test_that("a shift changes eligibility but leaves distances and ties intact", {
  z <- c(1, 0, 0, 1)
  column <- 2 * 3 * .Machine$sizeof.longdouble
  for (shift in c(0, 100)) {
    for (capacity in c(8, 208)) {
      f <- .exact_linear_tail(1:4 + shift, z, diagnostics = TRUE,
                              max_array_bytes = capacity * column)
      fits <- capacity >= 8 + 2 * shift
      expect_equal(f$p.value, 4/6)
      expect_identical(f$storage, if (fits) { "array" } else { "map" })
      expect_equal(f$array_bytes, if (fits) { 3 * column } else { 0 })
    }
  }
})
