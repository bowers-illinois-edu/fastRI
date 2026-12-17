library(testthat)
source("predict.R")
source("study.R")
ds <- read_cases("scores.csv")

test_that("exact probabilities survive both storage choices and memory limits", {
  expect_length(ds, 55)
  expect_equal(ds$ri_regression$p, 65 / 1770)
  for (d in ds) {
    m <- predict_tail(d$y, d$z, d$b, rule = "map")
    expect_lt(abs(m$p / d$p - 1), 1e-11)
    for (budget in 2^c(21, 24)) {
      a <- predict_tail(d$y, d$z, d$b, rule = "small", budget = budget)
      want <- if (m$method == "none") { "none" } else if (m$small > budget) { "map" } else { "small" }
      expect_equal(a$method, want)
      expect_equal(a$bytes, if (want == "small") { m$small } else { 0 })
      expect_equal(a$peak, m$peak)
      expect_lt(abs(a$p / d$p - 1), 1e-11)
    }
  }
})

test_that("we do not call a fallback a head-to-head comparison", {
  d <- ds$ri_regression
  expect_equal(predict_tail(d$y, d$z, d$b, rule = "small", budget = 2^24)$method, "map")
  d <- ds$S5_gain_rip_rank
  x <- predict_tail(d$y, d$z, d$b)
  expect_equal(x$method, "small")
  expect_equal(predict_tail(d$y, d$z, d$b, budget = x$bytes - 1)$method, "map")
  expect_equal(predict_tail(d$y, d$z, d$b, budget = x$bytes)$method, "small")
})

test_that("the array budget covers both tables after removing common spacing", {
  gcd <- function(a, b) {
    while (b > 0) {
      r <- a %% b
      a <- b
      b <- r
    }
    a
  }
  for (d in ds) {
    groups <- split(seq_along(d$z), d$b)
    counts <- sapply(groups, function(i) { sum(d$z[i]) })
    high <- sum(sapply(groups, function(i) {
      sum(head(sort(d$y[i], decreasing = TRUE), sum(d$z[i])))
    }))
    low <- sum(sapply(groups, function(i) {
      sum(head(sort(d$y[i]), sum(d$z[i])))
    }))
    obs <- sum(d$y * d$z)
    gaps <- unlist(lapply(groups, function(i) { diff(sort(d$y[i])) }))
    step <- Reduce(gcd, gaps, init = 0)
    m <- predict_tail(d$y, d$z, d$b, rule = "map")
    if (obs == low) {
      expect_equal(m$method, "none")
      expect_equal(m$p, 1)
    } else {
      expect_equal(m$method, "map")
      cols <- (high - obs) / step + 1
      expect_equal(m$small, 2 * .Machine$sizeof.longdouble * (max(counts) + 1) * cols)
    }
  }
})
