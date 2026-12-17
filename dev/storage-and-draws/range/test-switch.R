# Test a proposed switch in the private study without changing the
# package. The denominator is always the fastest of the three fastRI
# medians for the same design. Compare libcoin separately.
library(testthat)
source("switch.R")

test_that("we take the smaller arm and apply both endpoints inclusively", {
  d <- data.frame(treated = c(3000, 3200, 4300, 4500, 5500, 5700, 6800, 7000),
                  direct = 10, eighths = 5, fair = 8, libcoin = 1)
  a <- evaluate(d, 32, 43)
  expect_equal(a$chosen, c(10, 5, 5, 8, 8, 5, 5, 10))
  expect_equal(a$best, rep(5, 8))
  expect_equal(a$relative, a$chosen / 5)
  expect_false(any(a$chosen < d$libcoin))
  # If neither switch falls in the range we can use direct throughout.
  expect_equal(evaluate(d, 46, 45)$chosen, rep(10, 8))
  expect_equal(evaluate(d, 30, 29)$chosen, rep(8, 8))
})

test_that("we compare the largest proportional delay, never the raw seconds", {
  # Smaller shares of 31,32,43 and 44 percent. On the laptop a 3/8
  # start at 32% takes 10% longer than direct. On the server direct
  # takes twice as long. At 44%, the laptop loses 20% by using half.
  # The server loses 50% by using 3/8. Start at 3/8 from 32 to 43.
  d <- data.frame(treated = rep(c(3100, 3200, 4300, 4400), 2),
                  machine = rep(c("laptop", "server"), each = 4),
                  direct = c(1, 1, 2, 2, 10, 20, 20, 20),
                  eighths = c(1.6, 1.1, 1, 1, 16, 10, 10, 15),
                  fair = c(3, 3, 2, 1.2, 30, 30, 20, 10), libcoin = 2)
  d$B <- 10000
  candidates <- compare_rules(d)
  # A row for every partition of 16 ordered shares into consecutive
  # runs of direct, eighths and fair. A run may have length zero.
  shares <- 30:45
  both <- data.frame(treated = c(shares, 100 - shares) * 100,
                     direct = 1, eighths = 2, fair = 3)
  expect_equal(nrow(candidates), 153)
  correct <- logical()
  for (i in 0:16) {
    for (j in 0:(16 - i)) {
      lower <- 30 + i
      upper <- lower + j - 1
      present <- sum(candidates$lower == lower & candidates$upper == upper)
      wanted <- rep(rep(1:3, c(i, j, 16 - i - j)), 2)
      actual <- evaluate(both, lower, upper)$chosen
      correct <- c(correct, present == 1 && all(actual == wanted))
    }
  }
  expect_true(all(correct))
  best <- subset(candidates, worst == min(worst))
  expect_equal(nrow(best), 1)
  expect_equal(c(best$lower, best$upper), c(32, 43))
  expect_equal(best$worst, 1.2)
  # Make direct the clear winner for the shorter runs. The long-run
  # choice must stay fixed when we score it at 1,000 assignments.
  short <- d
  short$B <- 1000
  short$direct <- 0.1
  expect_equal(compare_rules(rbind(short, d)), candidates)
  expect_equal(max(evaluate(short, best$lower, best$upper)$relative), 100)
  # Multiplying all times in one study by 100 leaves all ratios intact.
  laptop <- d$machine == "laptop"
  d[laptop, 3:6] <- d[laptop, 3:6] * 100
  expect_equal(compare_rules(d), candidates)
})
