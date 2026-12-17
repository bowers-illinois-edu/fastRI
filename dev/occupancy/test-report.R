library(testthat)
source("analysis.R")
source("validation.R")
test_that("validation uses the training choices and charges for switching", {
  # All three validation examples have equal weight regardless of cost.
  # The fraction rule wins twice against count, but takes longer
  # overall because the third ratio is eight and the first two are 1/2.
  x <- data.frame(host = "A", layout = "full", case = letters[1:3],
                  fraction = c(1, 10, 80), count = c(2, 20, 10),
                  map = c(2, 9, 5), array = c(1, 8, 10),
                  fraction_move = c(1, 1, 1), count_move = c(1, 1, 0))
  r <- compare_cases(x)
  expect_equal(r$ratio_count, 2^(1/3))
  expect_equal(r$wins_count, 2)
  # The fraction rule switches three times. Even if the direct
  # array wins twice, only one actual transfer improves on the map.
  expect_equal(r$moves, 3)
  expect_equal(r$useful_moves, 1)
  expect_equal(r$ratio_map, (1/2 * 10/9 * 80/5)^(1/3))
  expect_equal(r$ratio_array, (1 * 10/8 * 80/10)^(1/3))
  expect_equal(r$correct_fraction, 2)
  expect_equal(r$correct_count, 3)
  # A tie between immediate medians offers no prediction target.
  x$fraction_move <- 0
  x$array[2] <- x$map[2]
  tied <- compare_cases(x)
  expect_equal(c(tied$moves, tied$useful_moves, tied$decided), c(0, 0, 2))
  expect_equal(c(tied$correct_fraction, tied$correct_count), c(1, 2))
})

test_that("only validation cases enter the table, even if a losing rule was quicker", {
  cases <- expand.grid(case = c("train", "test"), trial = 1:3,
                       rule = rules, stringsAsFactors = FALSE)
  cases$host <- "A"
  cases$layout <- "small"
  cases$phase <- ifelse(cases$case == "train", "training", "validation")
  cases$seconds <- 1
  cases$seconds[cases$rule == "ppm2500"] <- 4
  cases$seconds[cases$rule == "count16"] <- 7
  cases$seconds[cases$case == "train" & cases$rule %in% c("count16", "ppm2500")] <- .1
  cases$seconds[cases$case == "test" & cases$trial == 1 & cases$rule == "ppm2500"] <- 1000
  cases$moved <- as.integer(cases$rule == "count16")
  chosen <- data.frame(host = "A", layout = "small", fraction = "ppm2500", count = "count16")
  v <- validation_cases(cases, chosen)
  expect_equal(nrow(v), 1)
  expect_equal(v$case, "test")
  expect_equal(c(v$fraction, v$count, v$fraction_move, v$count_move), c(4, 7, 0, 1))
})
