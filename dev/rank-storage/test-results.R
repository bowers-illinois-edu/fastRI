library(testthat)
source("study.R")
source("predict.R")
host <- commandArgs(TRUE)[1]
ds <- read_cases("scores.csv")
x <- read.csv(paste0(host, ".csv"))
s <- summarize_times(x)

test_that("each eligible pair ran equally often in both orders", {
  expect_setequal(x$case, names(ds))
  expect_equal(unique(x$host), host)
  expect_equal(nrow(s), length(ds))
  expect_setequal(s$case, names(ds))
  expect_true(all(is.finite(x$seconds) & x$seconds > 0))
  for (key in names(ds)) {
    r <- x[x$case == key, ]
    z <- s[s$case == key, ]
    expect_true(all(abs(r$p / ds[[key]]$p - 1) < 1e-11))
    expect_true(all(r$bytes == ifelse(r$method == "small", r$small, 0)))
    d <- ds[[key]]
    info <- predict_tail(d$y, d$z, d$b, rule = "map")
    expect_true(all(r$small == info$small & r$peak == info$peak))
    expect_true(all(r$calls >= 1 & r$calls == trunc(r$calls)))
    expect_setequal(r$trial, 1:8)
    expect_true(all(r$budget == 2^24))
    expect_equal(r$rule, ifelse(r$method == "small", "small", "map"))
    if (info$method == "none") {
      expect_equal(unique(r$method), "none")
      expect_equal(nrow(r), 8)
      expect_false(z$fits2 || z$fits16)
      expect_true(is.na(z$ratio))
      next
    }
    expect_false(any(r$method == "none"))
    expect_equal(z$map, median(r$seconds[r$method == "map"]))
    expect_equal(z$fits2, r$small[1] <= 2^21)
    expect_equal(z$fits16, r$small[1] <= 2^24)
    if (z$fits16) {
      expect_setequal(r$method, c("map", "small"))
      expect_equal(nrow(r), 16)
      expect_setequal(r$position, 1:2)
      expect_true(all(table(r$trial, r$position) == 1))
      expect_true(all(table(r$trial, r$method) == 1))
      expect_true(all(table(r$position, r$method) == 4))
      expect_length(unique(r$calls), 1)
      expect_equal(z$array, median(r$seconds[r$method == "small"]))
      expect_equal(z$ratio, z$map / z$array)
    } else {
      expect_equal(unique(r$method), "map")
      expect_true(all(r$position == 1))
      expect_equal(nrow(r), 8)
      expect_true(is.na(z$ratio) && is.na(z$array))
    }
  }
})
