# Hold both previously chosen thresholds fixed. Apply the package's
# current budget to the same validation designs without retuning.
library(fastRI)
library(testthat)
source("occupancy.R")
source("designs.R")
host <- commandArgs(TRUE)[1]
chosen <- read.csv(paste0(host, "-chosen.csv"))

test_that("the two MiB limit sends every oversized layout to the map", {
  outside <- c(full = 0L, small = 0L)
  for (d in designs()) {
    if (d$phase != "validation") { next }
    for (layout in names(outside)) {
      narrow <- layout == "small"
      full <- occupancy(d$y, d$z, d$b, narrow = narrow, budget = 2^24)
      fits <- full$bytes <= 2^21
      if (!fits) { outside[layout] <- outside[layout] + 1L }
      use <- chosen[chosen$host == host & chosen$layout == layout, ]
      expect_equal(nrow(use), 1)
      ppm <- as.numeric(sub("ppm", "", use$fraction))
      at <- as.numeric(sub("count", "", use$count))
      for (rule in c("fraction", "count", "array")) {
        p <- if (rule == "fraction") { ppm } else { 0 }
        k <- if (rule == "count") { at } else { 0 }
        f <- occupancy(d$y, d$z, d$b, narrow = narrow, ppm = p, at = k)
        expect_identical(f$p, full$p)
        expect_lt(abs(f$p / d$p - 1), 1e-9)
        move <- fits && rule != "array" && full$peak >= max(k, ceiling(p * full$cells / 1e6))
        expect_equal(f$moves, as.integer(move))
        expect_equal(f$bytes, if (fits && (move || rule == "array")) { full$bytes } else { 0 })
      }
    }
  }
  expect_equal(outside[["full"]], 8)
  expect_equal(outside[["small"]], as.numeric(.Machine$sizeof.longdouble == 16))
})

if (file.exists(paste0(host, "-budget.csv"))) {
  test_that("the budget run balances methods and alternates layouts", {
    x <- read.csv(paste0(host, "-budget.csv"))
    expect_equal(nrow(x), 18 * 2 * 4 * 8)
    expect_true(all(with(x, table(case, layout, trial, rule)) == 1))
    expect_true(all(with(x, table(case, layout, position, rule)) == 2))
    expect_true(all(with(x, table(case, layout, trial, position)) == 1))
    expect_true(all((x$first == 1) == ((x$trial %% 2 == 1) == (x$layout == "small"))))
    expect_true(all(x$bytes <= 2^21 & x$error < 1e-9))
  })
}
