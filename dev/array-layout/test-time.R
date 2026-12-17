library(testthat)
source("study.R")
source("layout.R")
source("summary.R")
args <- commandArgs(TRUE)
host <- args[1]
x <- read.csv(args[2])
ds <- read_cases("scores.csv")
out <- compare_layouts(x)

test_that("each timing uses the storage and budget it reports", {
  expect_equal(unique(x$host), host)
  expect_setequal(x$case, names(ds))
  expect_setequal(x$budget, 2^c(21, 24))
  expect_setequal(x$layout, c("small", "full"))
  expect_setequal(x$reduced, c(FALSE, TRUE))
  expect_setequal(x$trial, 1:8)
  expect_setequal(x$position, 1:4)
  expect_true(all(is.finite(x$seconds) & x$seconds > 0))
  expect_true(all(x$calls >= 1 & x$calls == trunc(x$calls)))
  expect_true(all(with(x, table(case, budget, layout, reduced, trial)) == 1))
  expect_true(all(with(x, table(case, budget, position, trial)) == 1))
  expect_true(all(with(x, table(case, budget, position, layout, reduced)) == 2))
  for (key in names(ds)) {
    r <- x[x$case == key, ]
    d <- ds[[key]]
    expect_length(unique(r$calls), 1L)
    expect_true(all(abs(r$p / d$p - 1) < 1e-11))
    for (i in which(r$trial == 1)) {
      f <- evaluate(d, r$layout[i], r$reduced[i], r$budget[i])
      same <- r$layout == r$layout[i] & r$reduced == r$reduced[i] & r$budget == r$budget[i]
      expect_true(all(r$storage[same] == f$storage & r$bytes[same] == f$array_bytes))
    }
  }
})

test_that("map fallbacks never enter the direct array comparisons", {
  expect_equal(nrow(out), 55 * 2 * 2)
  expect_true(all(with(out, table(case, budget, reduced)) == 1))
  expect_setequal(out$case, names(ds))
  for (i in seq_len(nrow(out))) {
    a <- out[i, ]
    r <- x[x$case == a$case & x$budget == a$budget & x$reduced == a$reduced, ]
    full <- r[r$layout == "full", ]
    small <- r[r$layout == "small", ]
    ratio <- median(full$seconds) / median(small$seconds)
    expect_equal(a$ratio, ratio)
    both <- full$storage[1] == "array" && small$storage[1] == "array"
    expect_equal(a$direct, if (both) { ratio } else { NA_real_ })
    expect_equal(a$full_bytes, full$bytes[1])
    expect_equal(a$small_bytes, small$bytes[1])
    expect_true(a$full_bytes == 0 || a$small_bytes <= a$full_bytes)
  }
})

test_that("we alternate budgets after warmup and report seconds per call", {
  expect_equal(unique(x$session), as.integer(args[3]))
  expect_length(unique(x$pid), 1)
  expect_true(all(x$phase == "timed"))
  expect_equal(x$seconds, x$elapsed / x$calls, tolerance = 1e-12)
  first <- x$budget == 2^21
  expect_equal(x$order, ifelse(first == (x$trial %% 2 == 1), 1, 2))
  expect_true(all(diff(x$order[x$case == x$case[1] & x$trial == 1]) >= 0))
})
