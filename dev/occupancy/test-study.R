# Compare rules for switching once from the map. Use the number of
# unresolved (treated count, sum) entries after a complete group
# of ties divided by the capacity of ONE candidate array.
# Time from start through actual transfer, if any, to the final p-value.
# Choose thresholds only on training cases. Compare held-out times
# to both direct methods and to the best training count threshold.
library(fastRI)
library(testthat)
source("occupancy.R")
source("designs.R")
source("analysis.R")

test_that("threshold selection is paired, scale invariant and excludes validation", {
  # Occupancy 500 is faster on both training cases. Count 64 saves
  # a factor of 4 in the first but costs a factor of 2 in the second.
  # Give equal weight to each design on the log time scale.
  times <- expand.grid(case = c("a", "b", "c"),
                       rule = c("ppm500", "ppm2500", "count16", "count64"),
                       trial = 1:3, stringsAsFactors = FALSE)
  times$phase <- ifelse(times$case == "c", "validation", "training")
  times$seconds <- rep(c(1, 10, 10000, 2, 20, 1, 4, 10, 1, 1, 20, 10000), 3)
  times$seconds[1] <- 1e7
  expect_identical(choose_rules(times), c("ppm500", "count64"))
  times$seconds[times$case == "b"] <- times$seconds[times$case == "b"] * 1000
  expect_identical(choose_rules(times), c("ppm500", "count64"))
  expect_error(choose_rules(times[-1, ]))
  other <- times
  other$seconds <- 1 / times$seconds
  groups <- rbind(transform(times, host = "A", layout = "full"),
                  transform(other, host = "B", layout = "full"),
                  transform(other, host = "A", layout = "small"))
  picked <- selection(groups)
  expect_equal(nrow(picked), 3)
  other_group <- picked$host == "B" | picked$layout == "small"
  expect_equal(picked$fraction, ifelse(other_group, "ppm2500", "ppm500"))
  expect_equal(picked$count, ifelse(other_group, "count16", "count64"))
})

test_that("new trials differ from training designs and have independent references", {
  cases <- designs()
  expect_false(anyDuplicated(names(cases)) > 0)
  expect_true(all(c("training", "validation") %in% vapply(cases, function(d) {
    d$phase
  }, character(1))))
  signatures <- lapply(cases, function(d) {
    b <- split(seq_along(d$z), d$b)
    vapply(b, function(i) { paste(length(i), sum(d$z[i])) }, character(1))
  })
  training <- vapply(cases, function(d) { d$phase == "training" }, logical(1))
  expect_false(any(signatures[training] %in% signatures[!training]))
  label <- vapply(signatures, function(x) { paste(x, collapse = "/") }, character(1))
  old <- "2 1/3 2/5 2/6 4"
  new <- "2 1/4 1/4 3/7 2"
  expect_equal(sort(unname(label[training])),
               sort(rep(c("64 32", "128 64", paste(old, old, sep = "/")), c(4, 4, 6))))
  expect_equal(sort(unname(label[!training])),
               sort(rep(c("80 24", "96 48", "112 70", paste(new, new, sep = "/")),
                        c(4, 4, 4, 6))))
  for (d in cases) {
    expect_true(d$p > 0 && d$p < 1)
    if (length(unique(d$b)) == 1L) {
      n <- length(d$z)
      k <- sum(d$z)
      expect_true(all(diff(d$y) == d$y[2] - d$y[1]) && d$y[2] > d$y[1])
      u <- sum(which(d$z == 1)) - sum(seq_len(k))
      expect_lt(abs(d$p / pwilcox(u - 1, k, n - k, lower.tail = FALSE) - 1), 1e-9)
    } else {
      sums <- 0
      for (i in split(seq_along(d$z), d$b)) {
        sums <- as.vector(outer(sums, combn(d$y[i], sum(d$z[i]), sum), "+"))
      }
      expect_equal(d$p, mean(sums >= sum(d$z * d$y)), tolerance = 1e-12)
    }
    ref <- occupancy(d$y, d$z, d$b, budget = 0)
    expect_equal(c(ref$moves, ref$bytes), c(0, 0))
    expect_lt(abs(ref$p / d$p - 1), 1e-9)
    for (narrow in c(TRUE, FALSE)) {
      direct <- occupancy(d$y, d$z, d$b, at = 0, narrow = narrow, budget = 2^24)
      expect_equal(direct$moves, 0)
      expect_gt(direct$bytes, 0)
      expect_identical(direct$p, ref$p)
      cells <- direct$bytes / (2 * .Machine$sizeof.longdouble)
      for (rule in c(500, 2500, 10000, 40000, -16, -64, -256, -1024)) {
        f <- occupancy(d$y, d$z, d$b, ppm = max(0, rule), at = max(0, -rule),
                       narrow = narrow, budget = 2^24)
        trigger <- if (rule > 0) { ceiling(cells * rule / 1e6) } else { -rule }
        move <- ref$peak >= trigger
        expect_equal(c(f$cells, f$trigger, f$moves, f$peak),
                     c(cells, trigger, as.numeric(move), ref$peak))
        expect_equal(f$bytes, if (move) { direct$bytes } else { 0 })
        if (move) {
          expect_gte(f$transferred, trigger)
          expect_lte(f$transferred, ref$peak)
        } else {
          expect_equal(f$transferred, 0)
        }
        expect_identical(f$p, ref$p)
      }
    }
  }
})
