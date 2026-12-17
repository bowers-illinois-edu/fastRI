# Start with the previous fixed rule. Compare possible alternatives
# only on uniform strata and only after checking the measured results.
library(testthat)
source("analysis.R")

test_that("each stratum uses its actual count, even if percentages would round", {
  n <- c(60,60,60,60,100,100,500,500,1000,1000)
  k <- c(19,20,25,26,32,43,159,216,320,430)
  want <- c("direct","eighths","eighths","fair","eighths","eighths",
            "direct","fair","eighths","eighths")
  expect_identical(selected(n, k), want)
  expect_identical(selected(n, n - k), want)
  expect_identical(selected(n, k, current = TRUE), rep("direct", 10))
  expect_identical(selected(60, c(27,33), current = TRUE), c("fair","fair"))
})

test_that("the comparison preserves measured times and counts ties by seed", {
  d <- expand.grid(method = c("direct","fair","eighths","rule","current","libcoin"),
                   seed = 901:903, id = c("60-24","interior"), B = c(1000,10000),
                   machine = c("laptop","koelsch"), stringsAsFactors = FALSE)
  d$width <- ifelse(d$id == "interior", NA, 60)
  d$count <- ifelse(d$id == "interior", NA, 24)
  # Medians for rule and libcoin coincide. With the same seeds we
  # should see a win, a tie and a loss. Force a different time for
  # eighths to distinguish timing the rule from looking its time up.
  d$elapsed <- rep(c(8,9,2,3,8,4, 8,9,2,4,8,4, 8,9,2,8,8,7), length.out = nrow(d))
  d$elapsed[d$machine == "koelsch" & d$B == 1000 & d$id == "interior" &
              d$method == "rule"] <- 1
  swap <- which(d$machine == "laptop" & d$B == 10000 & d$id == "60-24" &
                  d$method == "libcoin" & d$seed != 901)
  d[swap, ] <- d[rev(swap), ]
  a <- compare(d)
  expect_equal(nrow(a), 8)
  row <- subset(a, machine == "laptop" & id == "60-24" & B == 10000)
  expect_equal(row$rule, 4)
  expect_equal(row$eighths, 2)
  expect_equal(row$libcoin, 4)
  expect_equal(row$faster, 1)
  expect_equal(row$tied, 1)
  expect_equal(sum(a$rule == 1), 1)
  expect_equal(sum(is.na(a$width)), 4)
  expect_error(compare(d[-1, ]))
  expect_error(compare(rbind(d[-1, ], d[2, ])))
})

test_that("we choose candidate cutoffs by stratum size, excluding mixed designs", {
  # Reuse the 153-rule calculation from the previous study. With 60
  # units 19/60 is just below 32% and 26/60 is just above 43%.
  d <- data.frame(width = c(60,60,60,60,100,NA), count = c(19,40,25,34,40,NA),
                  B = 10000, direct = c(1,2,2,2,1,100),
                  fair = c(2,2,2,1,3,100), eighths = c(2,1,1,2,4,1))
  short <- d
  short$B <- 1000
  short$fair <- 0.1
  rules <- by_width(rbind(d, short))
  expect_equal(nrow(rules), 2 * 153)
  expect_setequal(rules$width, c(60, 100))
  old <- subset(rules, lower == 32 & upper == 43)
  expect_equal(old$worst[old$width == 60], 1)
  expect_equal(old$worst[old$width == 100], 4)
  expect_equal(min(rules$worst[rules$width == 100]), 1)
  # All four comparisons select the same method at every attainable
  # count in 60 units. We cannot identify a unique percentage cutoff.
  same <- subset(rules, width == 60 & lower %in% 32:33 & upper %in% 42:43)
  expect_equal(nrow(same), 4)
  expect_equal(same$worst, rep(1, 4))
  expect_equal(same$average, rep(1, 4))
})
