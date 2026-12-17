# Before collecting any new times, check the design, retry model and scoring.
library(testthat)
source("distance.R")

test_that("the four fractions follow the previous design with halves rounded up", {
  d <- designs()
  expect_equal(nrow(d), 12)
  expect_equal(sort(d$m[d$n == 2304]), c(720, 743, 990, 1015))
  expect_equal(sort(d$m[d$n == 3072]), c(960, 990, 1320, 1353))
  expect_equal(sort(d$m[d$n == 3840]), c(1200, 1238, 1650, 1691))
  expect_equal(sort(d$base), rep(c(640, 660, 880, 902), each = 3))
  expect_true(all(abs(d$m - d$n * d$base / 2048) <= 0.5))
})

test_that("the set of possible rows shrinks only under direct selection", {
  # At 2304 with 743 treated, we cross 2048 after 256 selections.
  # A draw from exactly 2048 possible rows has no rejections.
  direct <- sum(4096 / (2049:2304) - 1) + sum(2048 / (1562:2048) - 1)
  expect_equal(retries(2304, 743, "direct"), direct)
  expect_equal(retries(2304, 1561, "direct"), direct)
  expect_equal(retries(2048, 660, "eighths"), 0)
  expect_equal(retries(4096, 1640, "fair"), 0)
  # Count visits to each possible mark count for the two starts.
  # Generating the initial 30-bit words never requires a retry.
  for (method in c("fair", "eighths")) {
    q <- if (method == "fair") { 1/2 } else { 3/8 }
    add <- 0:989
    remove <- 991:3072
    visits <- sum(pbinom(add, 3072, q) * 3072 / (3072 - add)) +
      sum(pbinom(remove - 1, 3072, q, lower.tail = FALSE) * 3072 / remove)
    expect_equal(retries(3072, 990, method), visits / 3)
  }
})

# Use artificial timings to isolate the contribution of each measurement.
# The original 2048 direct time already includes some rejected draws.
inputs <- function() {
  d <- expand.grid(machine = c("laptop", "koelsch"), task = c("labels", "one", "three"),
                   n = 2048, m = c(640, 660, 820, 880, 902), stringsAsFactors = FALSE)
  d$direct <- 3
  d$eighths <- 2
  d$fair <- 1
  d$eighths[d$machine == "koelsch" & d$task == "one" & d$m == 880] <- 0.5
  d$direct[d$machine == "koelsch" & d$task == "one" & d$m == 640] <- 0.5
  r <- subset(d, m == 820)
  r$n <- 2049
  r$fair[r$machine == "laptop" & r$task == "one"] <- 1.5
  old <- subset(d, m != 820, select = c(machine, task, m))
  old$m <- old$m / 2
  old$winner <- ifelse(old$m == 330, "direct", "fair")
  old$winner[old$machine == "laptop" & old$task == "one" & old$m == 330] <- "fair"
  old$winner[old$machine == "koelsch" & old$task == "one" & old$m == 320] <- "eighths"
  list(anchor = rbind(d, r), old = old)
}

test_that("we add only the change in expected retries for that machine and task", {
  x <- inputs()
  p <- forecast(x$anchor, x$old)
  expect_equal(nrow(p), 72)
  d <- subset(p, task == "one" & n == 3072 & m == 990)
  k <- subset(d, machine == "koelsch")
  expect_equal(c(k$direct, k$eighths, k$fair), c(4.5, 3, 1.5))
  expect_identical(k$pick, "fair")
  expect_identical(k$previous, "direct")
  expect_identical(k$fixed, "eighths")
  row <- subset(d, machine == "laptop")
  expect_identical(row$previous, "fair")
  # The same 990 treated units correspond to different 2048 baselines.
  smaller <- subset(p, machine == "koelsch" & task == "one" & n == 2304 & m == 990)
  expect_identical(smaller$pick, "eighths")
  expect_equal(smaller$eighths, 0.5 * 2304 / 2048)
  expect_identical(subset(p, machine == "koelsch" & task == "one" &
                            n == 2304 & m == 720)$pick, "direct")
  y <- x$anchor
  y$direct[y$machine == "laptop" & y$task == "one" & y$m == 660] <- 5
  changed <- forecast(y, x$old)
  select <- p$machine == "laptop" & p$task == "one"
  expected <- numeric(nrow(p))
  expected[select & p$m == 743] <- 2.25
  expected[select & p$n == 3072 & p$m == 990] <- 3
  expected[select & p$m == 1238] <- 3.75
  expect_equal(changed$direct - p$direct, expected)
  slope <- 0.5 / retries(2049, 820, "fair")
  expect_equal(row$direct, 4.5 + slope * (sum(4096 / (2083:3072) - 1) -
                                           1.5 * sum(2048 / (1389:2048) - 1)))
  expect_equal(row$eighths, 3 + slope * retries(3072, 990, "eighths"))
  expect_equal(row$fair, 1.5 + slope * retries(3072, 990, "fair"))
  expect_true(all(subset(p, task == "three")$fair == subset(p, task == "three")$n / 2048))
  expect_error(forecast(x$anchor[-1, ], x$old))
  expect_error(forecast(x$anchor, x$old[-1, ]))
  expect_error(forecast(rbind(x$anchor, x$anchor[1, ]), x$old))
})

test_that("only complete saved choices for both machines can be used", {
  a <- inputs()
  p <- forecast(a$anchor, a$old)
  expect_true(valid(p))
  expect_error(valid(p[-1, ]))
  expect_error(valid(rbind(p[-1, ], p[2, ])))
  expect_error(valid(subset(p, machine == "laptop")))
  p$pick[1] <- "invalid"
  expect_error(valid(p))
})

test_that("score all methods even when both predictions miss or tie", {
  a <- inputs()
  p <- forecast(a$anchor, a$old)
  p <- subset(p, machine == "koelsch")
  x <- merge(designs(), expand.grid(task = c("one", "three", "labels"),
              method = c("direct", "eighths", "fair"), seed = 901:903,
              stringsAsFactors = FALSE))
  x$B <- 10000
  x$elapsed <- ifelse(x$method == "direct", 4, ifelse(x$method == "fair", 3, 2))
  x$elapsed[x$task == "labels" & x$method == "fair"] <- 2
  x$elapsed[x$seed == 901] <- 1
  r <- score(p[nrow(p):1, ], x)
  expect_equal(nrow(r), 36)
  d <- subset(r, n == 3072 & m == 990 & task == "one")
  expect_equal(c(d$predicted_ratio, d$previous_ratio, d$fixed_ratio), c(1.5, 2, 1))
  ratios <- function(count) {
    z <- subset(r, n == 2304 & m == count & task == "one")
    c(z$predicted_ratio, z$previous_ratio, z$fixed_ratio)
  }
  expect_equal(ratios(990), c(1, 1.5, 1))
  expect_equal(ratios(720), c(2, 1, 2))
  expect_equal(ratios(1015), c(1.5, 1.5, 1.5))
  expect_true(all(r$predicted_ratio[r$task == "labels"] == 1))
  expect_error(score(p, x[-1, ]))
  expect_error(score(p, rbind(x, x[1, ])))
  expect_error(score(p, subset(x, n != 3840)))
  expect_error(score(p, transform(x, B = 1000)))
})
