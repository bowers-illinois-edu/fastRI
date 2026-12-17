library(testthat)
source("study.R")
source("layout.R")
ds <- read_cases("scores.csv")
unit <- 2 * .Machine$sizeof.longdouble

# Independently compute both array widths, including fixed counts in
# each site. For the 55 fixtures all scores are nonnegative. A full
# table starts at zero, even if the smallest final sum is positive.
required <- function(d, reduced) {
  gcd <- function(a, b) {
    while (b > 0) {
      tmp <- a %% b
      a <- b
      b <- tmp
    }
    a
  }
  y <- d$y
  groups <- split(seq_along(d$b), d$b)
  if (reduced) {
    steps <- unlist(lapply(groups, function(i) { diff(sort(y[i])) }))
    g <- Reduce(gcd, steps, init = 0)
    if (g > 1) { y <- (y - ave(y, d$b, FUN = min)) / g }
  }
  counts <- sapply(groups, function(i) { sum(d$z[i]) })
  high <- sum(sapply(groups, function(i) {
    sum(head(sort(y[i], decreasing = TRUE), sum(d$z[i])))
  }))
  low <- sum(sapply(groups, function(i) { sum(head(sort(y[i]), sum(d$z[i]))) }))
  observed <- sum(y * d$z)
  stopifnot(observed > low, min(y) >= 0)
  unit * (max(counts) + 1) * c(full = high + 1, small = high - observed + 1)
}

test_that("we keep the same 55 upper tails and count every tie", {
  expect_equal(unname(tools::md5sum("scores.csv")), "6c8d63894479d533e611084c14dcbf1c")
  expect_length(ds, 55)
  expect_equal(ds$S5_gain_rip_rank$p, 8 / 5005)
  expect_equal(ds$S5_gain_ri_wilcox$p, 12 / 5005)
  expect_equal(ds$ri_regression$p, 65 / 1770)
  for (d in ds) {
    for (reduced in c(FALSE, TRUE)) {
      sizes <- required(d, reduced)
      for (budget in 2^c(21, 24)) {
        for (layout in names(sizes)) {
          f <- evaluate(d, layout, reduced, budget)
          expect_lt(abs(f$p.value / d$p - 1), 1e-11)
          fits <- sizes[[layout]] <= budget
          expect_identical(f$storage, if (fits) { "array" } else { "map" })
          expect_equal(f$array_bytes, if (fits) { sizes[[layout]] } else { 0 })
          if (layout == "full" && !reduced) {
            expect_identical(f, fastRI:::.exact_linear_tail(d$y, d$z, d$b,
              max_array_bytes = budget, diagnostics = TRUE))
          }
        }
      }
    }
  }
})

test_that("we include the last column, even for signed scores and the lower tail", {
  # One treated in each pair. Sums are -8, -5, -5, -2. Full arrays
  # include partial sum zero. Smaller arrays need distances 0 to 3.
  d <- list(y = c(-5, -2, -3, 0), z = c(1L, 0L, 0L, 1L), b = c(1, 1, 2, 2))
  for (lower in c(TRUE, FALSE)) {
    for (layout in c("full", "small")) {
      bytes <- unit * 2 * if (layout == "full") { 9 } else { 4 }
      for (limit in c(bytes - 1, bytes)) {
        f <- evaluate(d, layout, FALSE, limit, lower)
        expect_equal(f$p.value, 3 / 4)
        expect_identical(f$storage, if (limit == bytes) { "array" } else { "map" })
      }
    }
  }
})

test_that("tail direction changes the qualifying assignments and the width", {
  d <- list(y = c(-5, -2, -4, 0), z = c(1L, 0L, 0L, 1L), b = c(1, 1, 2, 2))
  # -9, -6, -5, -2 with -5 observed.
  for (lower in c(FALSE, TRUE)) {
    for (layout in c("full", "small")) {
      f <- evaluate(d, layout, FALSE, 2^21, lower)
      expect_equal(f$p.value, if (lower) { 3/4 } else { 2/4 })
      columns <- if (layout == "full") { 10 } else if (lower) { 5 } else { 4 }
      expect_equal(f$array_bytes, unit * 2 * columns)
    }
  }
  # Either unit scoring -2 gives a tie. Negating scores must keep both.
  d <- list(y = c(-3, -2, -2, 0, 1), z = c(0L, 1L, 0L, 0L, 0L), b = rep(1, 5))
  for (lower in c(FALSE, TRUE)) {
    f <- evaluate(d, "small", FALSE, 2^21, lower)
    expect_equal(f$p.value, if (lower) { 3/5 } else { 4/5 })
    expect_equal(f$array_bytes, unit * 2 * if (lower) { 2 } else { 4 })
  }
})
