# Tests for explaining the 40% results and checking the timing summaries.
# No random draws. The expectation counts calls to R_unif_index, not time.
library(testthat)
source("analysis.R")

test_that("the expected corrections include attempts on ineligible units", {
  # With three units, target one, every starting set has probability 1/8
  # for fair bits. With 0,1,2,3 marks the expected numbers of proposals
  # are 1,0,3/2,1+3/2. Starting with two marks is three times as likely
  # as starting with three. Counting the switches alone gives 6/8.
  half <- cost(3, 1, "fair")
  expect_equal(half$initial, 1)
  expect_equal(half$switches, 6/8)
  expect_equal(half$attempts, (1 + 3 * 3/2 + 5/2) / 8)
  # Three bits yield 3 possible marks and 5 possible nonmarks.
  # Repeat the same calculation keeping multiplicities.
  biased <- cost(3, 1, "eighths")
  expect_equal(biased$initial, 3)
  expect_equal(biased$attempts,
               (5^3 + 3 * 3^2 * 5 * 3/2 + 3^3 * 5/2) / 8^3)
  expect_equal(biased$switches, (5^3 + 3 * 3^2 * 5 + 2 * 3^3) / 8^3)
  for (method in c("direct", "eighths", "fair")) {
    for (m in (30:45) * 100) {
      a <- cost(10000, m, method)
      b <- cost(10000, 10000 - m, method)
      expect_equal(a, b)
      expect_true(a$attempts >= a$switches)
      expect_equal(a$total, a$initial + a$attempts)
    }
  }
  expect_equal(cost(10000, 4000, "direct")$total, 4000)
  expect_equal(cost(10000, 4000, "eighths")$initial, 3 * 334)
  expect_equal(cost(10000, 4000, "fair")$initial, 334)
})

test_that("we compare seeds within design, using elapsed time for the full test", {
  # Artificial timings check the ordering of medians, including ties.
  # Shuffling rows must not accidentally pair two different seeds.
  d <- expand.grid(method = c("direct", "eighths", "fair", "libcoin"),
                   seed = 901:903, treated = c(4000, 6000), B = c(1000, 10000),
                   machine = c("laptop", "koelsch"), stringsAsFactors = FALSE)
  d$elapsed <- rep(c(8, 3, 9, 4, 8, 4, 9, 4, 8, 8, 9, 7), length.out = nrow(d))
  d$cpu <- 1 / d$elapsed
  d$elapsed[d$treated == 6000 & d$method == "fair"] <- 1
  d$elapsed[d$machine == "koelsch" & d$B == 1000 & d$method == "direct"] <- 2
  # Swap libcoin rows alone. Position-based pairing would now give
  # two faster times and no ties instead of one of each.
  swap <- which(d$method == "libcoin" & d$seed %in% c(902, 903) &
                d$treated == 4000 & d$B == 10000 & d$machine == "laptop")
  d[swap, ] <- d[rev(swap), ]
  a <- comparison(d)
  expect_equal(nrow(a), 8)
  low <- subset(a, treated == 4000 & B == 10000)
  expect_true(all(low$eighths == 4 & low$libcoin == 4))
  expect_true(all(low$eighths_faster == 1 & low$eighths_tied == 1))
  expect_true(all(a$fair[a$treated == 6000] == 1))
  expect_true(all(a$direct[a$machine == "koelsch" & a$B == 1000] == 2))
  expect_error(comparison(d[-1, ]))
  expect_error(comparison(rbind(d, d[1, ])))
  expect_error(comparison(rbind(d[-1, ], d[2, ])))
})
