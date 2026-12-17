library(testthat)
library(fastRI)
source("predict.R")
source("cases.R")
source("choose.R")

test_that("equal array sizes can conceal different gaps", {
  # Repeat the same list of pair differences twice. Treat the larger
  # score in the first half, the smaller score in the second. Match
  # both maxima and observations while changing the gap distribution.
  for (m in c(8, 10)) {
    a <- pairs_case(m, "powers")
    b <- pairs_case(m, "similar")
    inspect <- function(d) {
      predict_tail(d$y, d$z, d$b, rule = c(30, 0, 4))
    }
    x <- inspect(a)
    y <- inspect(b)
    expect_equal(c(x$full, x$small), c(y$full, y$small))
    # The powers give each half a uniform distribution on 0:(2^m-1).
    expect_equal(x$p, (1 + 1 / 2^m) / 2)
    expect_lt(x$gap, 30)
    expect_gte(y$gap, 30)
    expect_identical(x$method, "full")
    expect_identical(y$method, "map")
  }
})

test_that("the new designs have independent exact references", {
  d <- cases()
  expect_equal(length(d), 40)
  expect_equal(sum(vapply(d, function(x) { x$phase == "validation" }, logical(1))), 22)
  signatures <- vapply(d, function(x) {
    parts <- split(x$z, x$b)
    paste(vapply(parts, function(z) { paste(length(z), sum(z)) }, character(1)),
          collapse = "/")
  }, character(1))
  train <- vapply(d, function(x) { x$phase == "training" }, logical(1))
  expect_length(intersect(signatures[train], signatures[!train]), 0)
  old <- paste(rep("2 1/3 2/5 2/6 4", 2), collapse = "/")
  new <- paste(rep("2 1/3 1/4 3/7 3", 2), collapse = "/")
  paired <- function(m) { paste(rep("2 1", m), collapse = "/") }
  expect_equal(sort(unname(signatures[train])),
               sort(rep(c("64 32", "100 40", old, paired(16)), c(4, 4, 8, 2))))
  expect_equal(sort(unname(signatures[!train])),
               sort(rep(c("72 18", "88 44", "108 60", new, paired(20)), c(4, 4, 4, 8, 2))))
  expect_false(anyDuplicated(names(d)) > 0)
  for (x in d) {
    if (length(unique(x$b)) == 1L) {
      k <- sum(x$z)
      expect_true(length(unique(diff(x$y))) == 1 && x$y[2] > x$y[1])
      u <- sum(which(x$z == 1)) - sum(seq_len(k))
      expect_true((k * (length(x$z) - k) - u) %in% c(1, 32, 128) || x$target == "cutoff")
      p <- pwilcox(u - 1, k, length(x$z) - k, lower.tail = FALSE)
    } else {
      sums <- 0
      for (i in split(seq_along(x$z), x$b)) {
        sums <- as.vector(outer(sums, combn(x$y[i], sum(x$z[i]), sum), "+"))
      }
      p <- mean(sums >= sum(x$y * x$z))
    }
    if (x$target == "cutoff") { expect_lte(p, .05) }
    expect_gt(p, 0)
    expect_lt(p, 1)
    for (r in list("map", "full", "small", c(4, 4096, 4))) {
      f <- predict_tail(x$y, x$z, x$b, rule = r, budget = 2^24)
      if (identical(r, "map")) { reference <- f$p }
      expect_identical(f$p, reference)
      expect_lt(abs(f$p/p - 1), 1e-9)
      if (is.character(r)) { expect_identical(f$method, r) }
      check <- predict_tail(x$y, x$z, x$b, rule = r, budget = 2^21)
      expect_identical(check$p, reference)
      expect_lte(check$bytes, 2^21)
      if (is.character(r)) {
        want <- if (f$bytes <= 2^21) { r } else { "map" }
        expect_identical(check$method, want)
      }
    }
  }
})

test_that("training choices exclude validation and respect paired times", {
  # Same bytes, different gaps. Only the gap can separate cases a
  # and b. A misleading validation case favors the opposite rule.
  x <- data.frame(case = letters[1:3], phase = c("training", "training", "validation"),
                  gap = c(1, 80, 80), full = 10000, small = 4000,
                  t_map = c(8, 1, 1000), t_full = c(2, 9, .01), t_small = c(1, 6, .01))
  grid <- rbind(c(4, 1024, 2), c(Inf, 0, 2), c(0, 0, 2))
  expect_equal(unname(select_rule(x, grid)), grid[1, ])
  # Scaling a case by a common factor cannot alter its influence.
  x[2, 6:8] <- x[2, 6:8] * 1e5
  expect_equal(unname(select_rule(x, grid)), grid[1, ])
  expect_equal(unname(select_rule(x[x$phase == "training", ], grid)), grid[1, ])
})

test_that("the geometric mean can favor a rule that loses on total time", {
  x <- data.frame(case = c("a", "b"), phase = "training", gap = c(1, 1),
                  full = 8000, small = 4000, t_map = c(4, 4),
                  t_full = c(1, 9), t_small = c(8, 8))
  grid <- rbind(c(0, 0, 2), c(Inf, 0, 2), c(Inf, 0, 0))
  expect_equal(unname(select_rule(x, grid)), grid[2, ])
  x$t_full <- 4
  # Break exact training ties with the first rule in the fixed grid.
  expect_equal(unname(select_rule(x, grid)), grid[1, ])
})
